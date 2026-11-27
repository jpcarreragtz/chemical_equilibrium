"""
resultados_db.py — Base de resultados del proyecto en SQLite.

La base es salidas/resultados.db (no se versiona) y sus tablas están en
sql/esquema.sql. Solo usa sqlite3, de la biblioteca estándar.

Un ejercicio guarda sus corridas al final, y solo cuando se corre como programa:

    if __name__ == "__main__":
        from core import resultados_db
        with resultados_db.reemplazar("s29_ej2_reformado_co2_gibbs") as db:
            db.guardar_gibbs("CO2=0.5 P=1", res, {"X_CH4": 0.915}, variante="phi_1")

`reemplazar` es UNA transacción: borra las corridas anteriores de ese ejercicio
y escribe las nuevas. Si algo falla a la mitad, la base queda como estaba, y
volver a correr el ejercicio no duplica filas.

Para leer:

    columnas, filas = resultados_db.consultar("SELECT * FROM corridas")
    filas[0]["ejercicio"]

Funciones:
    abrir               abre la base y crea las tablas si no existen
    reemplazar          transacción que reemplaza las corridas de un ejercicio;
                        da un Escritor con guardar_gibbs y guardar_corrida
    llenar_composicion  átomos por especie (core.reactions.parse_formula)
    consultar           una consulta -> (columnas, filas)
    correr_script       un .sql con varias sentencias -> una tabla por sentencia

Si sql/esquema.sql cambia, se borra salidas/resultados.db y se vuelven a correr
los ejercicios: CREATE TABLE IF NOT EXISTS no modifica una tabla que ya existe.
"""

from __future__ import annotations

import contextlib
import datetime
import re
import sqlite3
from pathlib import Path
from typing import Iterable, Iterator, List, Mapping, Optional, Sequence, Tuple, Union

from . import ROOT, SALIDAS
from .reactions import parse_formula
from .thermo import R_J

RUTA_DB = SALIDAS / "resultados.db"
RUTA_ESQUEMA = ROOT / "sql" / "esquema.sql"

# Sufijo de fase de una especie condensada, igual que en core.gibbs
_FASE = re.compile(r"\((?:s|l|cr|liq|ref)\)$")

Ruta = Union[str, Path]


def abrir(ruta: Optional[Ruta] = None, crear: bool = True) -> sqlite3.Connection:
    """Abre la base (por omisión salidas/resultados.db) con las claves foráneas
    activas. Con `crear`, crea el archivo y las tablas de sql/esquema.sql si no
    existen; sin `crear`, FileNotFoundError si el archivo no está.

    La conexión no abre transacciones por su cuenta (isolation_level=None):
    cada sentencia se guarda al terminar, salvo dentro de BEGIN ... COMMIT.
    """
    ruta = Path(ruta) if ruta is not None else RUTA_DB
    if not crear and not ruta.exists():
        raise FileNotFoundError(
            f"No existe {ruta}: corre primero un ejercicio que guarde resultados")
    if crear:
        ruta.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(str(ruta), isolation_level=None)
    con.row_factory = sqlite3.Row
    con.execute("PRAGMA foreign_keys = ON")
    if crear:
        con.executescript(RUTA_ESQUEMA.read_text(encoding="utf-8"))
    return con


def llenar_composicion(con: sqlite3.Connection, especies: Iterable[str]) -> None:
    """Escribe en `composicion` los átomos de cada especie, leídos de su fórmula
    con core.reactions.parse_formula. El sufijo de fase no cuenta:
    "Fe2O3(s)" -> Fe 2, O 3. Repetir una especie no duplica filas."""
    for especie in dict.fromkeys(especies):
        atomos = parse_formula(_FASE.sub("", especie))
        con.execute("DELETE FROM composicion WHERE especie = ?", (especie,))
        con.executemany(
            "INSERT INTO composicion (especie, elemento, atomos) VALUES (?, ?, ?)",
            [(especie, el, int(c)) for el, c in atomos.items()])


class Escritor:
    """Guarda las corridas de un ejercicio dentro de la transacción de
    `reemplazar`. No se crea a mano."""

    def __init__(self, con: sqlite3.Connection, ejercicio: str, solver: str,
                 fecha: str) -> None:
        self.con = con
        self.ejercicio = ejercicio
        self.solver = solver
        self.fecha = fecha

    def guardar_gibbs(self, caso: str, res,
                      indicadores: Optional[Mapping[str, float]] = None,
                      variante: str = "", factible: bool = True) -> int:
        """Guarda un ResultadoGibbs de core.gibbs. Devuelve su corrida_id.

        Gas: n, y y φ de todas las especies de `res`. Fases condensadas: todas
        las candidatas de `res.condensadas`, como fase "solido", con el n de
        `res.n_cond` o 0 si no se formaron. Alimentación: `res.n0` (solo n0 > 0).
        Multiplicadores: λ/RT de `res.lam_RT` y λ = (λ/RT)·R·T en J/mol, con
        R_J de core.thermo. `res.P` debe estar en bar.
        """
        return self.guardar_corrida(
            caso, T_K=res.T, P_bar=res.P, n_total_gas=res.n_total,
            alimentacion=res.n0, n_gas=res.n, y=res.y, phi=res.phi,
            n_solidos={k: res.n_cond.get(k, 0.0) for k in res.condensadas},
            lam_RT=res.lam_RT, indicadores=indicadores, variante=variante,
            factible=factible)

    def guardar_corrida(self, caso: str, *, T_K: float, P_bar: float,
                        n_total_gas: float,
                        alimentacion: Mapping[str, float],
                        n_gas: Mapping[str, float],
                        y: Mapping[str, float],
                        phi: Optional[Mapping[str, float]] = None,
                        n_solidos: Optional[Mapping[str, float]] = None,
                        lam_RT: Optional[Mapping[str, float]] = None,
                        lam_J_mol: Optional[Mapping[str, float]] = None,
                        indicadores: Optional[Mapping[str, float]] = None,
                        variante: str = "", factible: bool = True) -> int:
        """Guarda una corrida "a mano", para ejercicios que no usan
        ResultadoGibbs. Devuelve su corrida_id.

        alimentacion : {especie: mol}; solo se guardan las de n0 > 0.
        n_gas, y     : {especie gaseosa: mol} y {especie gaseosa: fracción mol},
                       con las mismas especies.
        phi          : {especie gaseosa: φ}; None si el ejercicio no usa φ.
        n_solidos    : {sólido: mol}, también los candidatos que quedan en 0.
        lam_RT o lam_J_mol : multiplicadores por elemento. Se da uno y el otro se
                       calcula con R·T (R_J de core.thermo); o los dos.
        indicadores  : {nombre: valor}.
        factible     : False para un supuesto que no cumple n ≥ 0.
        """
        if set(n_gas) != set(y):
            raise ValueError("n_gas y y deben tener las mismas especies")
        n_solidos = dict(n_solidos or {})
        repetidas = sorted(set(n_gas) & set(n_solidos))
        if repetidas:
            raise ValueError("Especies como gas y como sólido: " + ", ".join(repetidas))
        ajenas = sorted(set(phi or {}) - set(n_gas))
        if ajenas:
            raise ValueError("φ de especies que no están en el gas: " + ", ".join(ajenas))

        RT = R_J * T_K                                       # J/mol
        if lam_RT is None and lam_J_mol is None:
            lam = {}
        elif lam_J_mol is None:
            lam = {el: (float(v), float(v) * RT) for el, v in lam_RT.items()}
        elif lam_RT is None:
            lam = {el: (float(v) / RT, float(v)) for el, v in lam_J_mol.items()}
        else:
            if set(lam_RT) != set(lam_J_mol):
                raise ValueError("lam_RT y lam_J_mol deben tener los mismos elementos")
            lam = {el: (float(lam_RT[el]), float(lam_J_mol[el])) for el in lam_RT}

        con = self.con
        corrida_id = con.execute(
            "INSERT INTO corridas (ejercicio, caso, solver, variante, T_K, P_bar,"
            " n_total_gas, factible, fecha) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (self.ejercicio, str(caso), self.solver, str(variante), float(T_K),
             float(P_bar), float(n_total_gas), int(bool(factible)), self.fecha)
        ).lastrowid
        alim = {sp: float(v) for sp, v in alimentacion.items() if v > 0}
        con.executemany(
            "INSERT INTO alimentacion (corrida_id, especie, n0) VALUES (?, ?, ?)",
            [(corrida_id, sp, v) for sp, v in alim.items()])
        con.executemany(
            "INSERT INTO resultados (corrida_id, especie, fase, n, y, phi)"
            " VALUES (?, ?, 'gas', ?, ?, ?)",
            [(corrida_id, sp, float(n_gas[sp]), float(y[sp]),
              None if phi is None or sp not in phi else float(phi[sp]))
             for sp in n_gas])
        con.executemany(
            "INSERT INTO resultados (corrida_id, especie, fase, n, y, phi)"
            " VALUES (?, ?, 'solido', ?, NULL, NULL)",
            [(corrida_id, sp, float(v)) for sp, v in n_solidos.items()])
        con.executemany(
            "INSERT INTO multiplicadores (corrida_id, elemento, lambda_RT, lambda_J_mol)"
            " VALUES (?, ?, ?, ?)",
            [(corrida_id, el, rt, j_mol) for el, (rt, j_mol) in lam.items()])
        con.executemany(
            "INSERT INTO indicadores (corrida_id, nombre, valor) VALUES (?, ?, ?)",
            [(corrida_id, nombre, float(v)) for nombre, v in (indicadores or {}).items()])
        llenar_composicion(con, list(alim) + list(n_gas) + list(n_solidos))
        return corrida_id


@contextlib.contextmanager
def reemplazar(ejercicio: str, solver: str = "python",
               ruta: Optional[Ruta] = None) -> Iterator[Escritor]:
    """Transacción que reemplaza las corridas de un ejercicio:

        with reemplazar("mi_ejercicio") as db:
            db.guardar_gibbs(...)        # o db.guardar_corrida(...)

    Al entrar borra las corridas anteriores de (ejercicio, solver), con sus
    filas en las demás tablas (ON DELETE CASCADE). Al salir sin error hace
    COMMIT; con cualquier error hace ROLLBACK y la base queda como estaba.
    Las corridas de otros ejercicios y la tabla `composicion` no se borran.
    """
    con = abrir(ruta)
    try:
        con.execute("BEGIN IMMEDIATE")
        con.execute("DELETE FROM corridas WHERE ejercicio = ? AND solver = ?",
                    (ejercicio, solver))
        yield Escritor(con, ejercicio, solver,
                       datetime.datetime.now().isoformat(timespec="seconds"))
        con.execute("COMMIT")
    except BaseException:
        if con.in_transaction:
            con.execute("ROLLBACK")
        raise
    finally:
        con.close()


def consultar(sql: str, parametros: Sequence = (), ruta: Optional[Ruta] = None
              ) -> Tuple[List[str], List[sqlite3.Row]]:
    """Corre UNA consulta y devuelve (columnas, filas). Cada fila se lee por
    nombre de columna (fila["n"]) o por posición (fila[0]). No crea la base."""
    con = abrir(ruta, crear=False)
    try:
        cur = con.execute(sql, parametros)
        columnas = [d[0] for d in cur.description or []]
        return columnas, cur.fetchall()
    finally:
        con.close()


def separar_sentencias(sql: str) -> List[str]:
    """Parte un texto SQL en sentencias. Un ';' dentro de un texto entre
    comillas o de un comentario no corta."""
    partes, inicio = [], 0
    for i, c in enumerate(sql):
        if c == ";" and sqlite3.complete_statement(sql[inicio:i + 1]):
            partes.append(sql[inicio:i + 1].strip())
            inicio = i + 1
    resto = sql[inicio:].strip()
    if resto:
        partes.append(resto)
    return partes


def correr_script(sql: str, ruta: Optional[Ruta] = None
                  ) -> List[Tuple[List[str], List[sqlite3.Row]]]:
    """Corre todas las sentencias de un texto SQL, en orden, y devuelve
    (columnas, filas) de cada una que regresa una tabla (un SELECT). Las que no
    regresan tabla (CREATE VIEW, DROP VIEW) se ejecutan y no aparecen en la lista.
    No crea la base."""
    con = abrir(ruta, crear=False)
    try:
        tablas = []
        for sentencia in separar_sentencias(sql):
            cur = con.execute(sentencia)
            if cur.description is not None:
                tablas.append(([d[0] for d in cur.description], cur.fetchall()))
        return tablas
    finally:
        con.close()
