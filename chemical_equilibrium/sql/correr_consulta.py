"""correr_consulta.py — Corre un archivo .sql contra salidas/resultados.db e
imprime cada resultado como una tabla.

    python sql/correr_consulta.py                      lista las consultas de sql/consultas/
    python sql/correr_consulta.py 03                   corre sql/consultas/03_*.sql
    python sql/correr_consulta.py sql/consultas/03_indicadores_vs_co2.sql
    python sql/correr_consulta.py mi_consulta.sql      cualquier .sql tuyo
    python sql/correr_consulta.py -c "SELECT * FROM corridas"

Opciones:
    --decimales N   decimales máximos de los números reales (6 por omisión)
    --sql           muestra también el texto de la consulta
    --base RUTA     otra base en lugar de salidas/resultados.db

Un archivo puede traer varias sentencias separadas por ';': se corren en orden
y se imprime una tabla por cada SELECT.

Formato de los números: cada columna usa los decimales que necesita, hasta
--decimales (1000 y no 1000.000000; 0.5 y no 0.500000). Un valor distinto de
cero que así se vería como 0 sale en notación científica. NULL sale como NULL.
"""

import argparse
import pathlib
import sqlite3
import sys

RAIZ = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "core").is_dir())
sys.path.insert(0, str(RAIZ))  # raíz del proyecto
import core.entorno  # noqa: F401

from core import resultados_db

CONSULTAS = RAIZ / "sql" / "consultas"


def decimales_de_columna(valores, maximo: int) -> int:
    """Los decimales mínimos (hasta `maximo`) con los que todos los reales de
    la columna se escriben sin perder cifras."""
    reales = [v for v in valores if isinstance(v, float)]
    for d in range(maximo + 1):
        if all(round(v, d) == v for v in reales):
            return d
    return maximo


def texto_de_celda(v, decimales: int) -> str:
    if v is None:
        return "NULL"
    if isinstance(v, float):
        v = v + 0.0                                      # −0.0 -> 0.0
        if v != 0 and abs(v) < 0.5 * 10.0 ** (-decimales):
            return f"{v:.{max(decimales - 1, 0)}e}"      # traza: no se muestra como 0
        return f"{v:.{decimales}f}"
    return str(v)


def tabla(columnas, filas, decimales: int = 6) -> str:
    """Tabla de texto: números a la derecha, texto a la izquierda."""
    cols = list(zip(*filas)) if filas else [() for _ in columnas]
    celdas, derecha = [], []
    for valores in cols:
        d = decimales_de_columna(valores, decimales)
        celdas.append([texto_de_celda(v, d) for v in valores])
        derecha.append(any(v is not None for v in valores)
                       and all(isinstance(v, (int, float)) for v in valores if v is not None))
    anchos = [max([len(c)] + [len(x) for x in col]) for c, col in zip(columnas, celdas)]

    def renglon(textos):
        return "  ".join(t.rjust(a) if der else t.ljust(a)
                         for t, a, der in zip(textos, anchos, derecha)).rstrip()

    lineas = [renglon(columnas), "  ".join("-" * a for a in anchos)]
    lineas += [renglon(fila) for fila in zip(*celdas)]
    lineas.append(f"({len(filas)} fila{'' if len(filas) == 1 else 's'})")
    return "\n".join(lineas)


def descripcion(ruta: pathlib.Path) -> str:
    """Primera línea de comentario de un .sql."""
    for linea in ruta.read_text(encoding="utf-8").splitlines():
        if linea.startswith("--"):
            return linea.lstrip("- ").strip()
    return ""


def buscar_archivo(nombre: str) -> pathlib.Path:
    """Un .sql por ruta, o por número dentro de sql/consultas/ ("3" o "03")."""
    ruta = pathlib.Path(nombre)
    if ruta.is_file():
        return ruta
    if nombre.isdigit():
        halladas = sorted(CONSULTAS.glob(f"{int(nombre):02d}_*.sql"))
        if len(halladas) == 1:
            return halladas[0]
        raise SystemExit(f"Se esperaba una consulta {int(nombre):02d}_*.sql en "
                         f"{CONSULTAS.relative_to(RAIZ)}/ y hay {len(halladas)}")
    raise SystemExit(f"No existe el archivo {nombre}")


def main() -> int:
    p = argparse.ArgumentParser(description="Corre un .sql contra la base de resultados.")
    p.add_argument("archivo", nargs="?", help="archivo .sql, o número de sql/consultas/")
    p.add_argument("-c", dest="texto", metavar="SQL", help="consulta escrita en la línea de comandos")
    p.add_argument("--decimales", type=int, default=6, help="decimales máximos (6)")
    p.add_argument("--sql", action="store_true", help="muestra también el texto de la consulta")
    p.add_argument("--base", default=None, help="otra base en lugar de salidas/resultados.db")
    args = p.parse_args()

    if args.texto is None and args.archivo is None:
        print(f"Consultas en {CONSULTAS.relative_to(RAIZ)}/:")
        for ruta in sorted(CONSULTAS.glob("*.sql")):
            print(f"  {ruta.name:<40}{descripcion(ruta)}")
        print("\nCorre una con su número: python sql/correr_consulta.py 03")
        return 0

    if args.texto is not None:
        sql, origen = args.texto, None
    else:
        origen = buscar_archivo(args.archivo)
        sql = origen.read_text(encoding="utf-8")

    try:
        con = resultados_db.abrir(args.base, crear=False)
    except FileNotFoundError as e:
        print(f"ERROR: {e}")
        return 1
    if origen is not None:
        print(f"{origen.name}: {descripcion(origen)}")
    try:
        for sentencia in resultados_db.separar_sentencias(sql):
            cur = con.execute(sentencia)
            if cur.description is None:
                continue                                 # CREATE VIEW, DROP VIEW...
            if args.sql:
                print("\n" + sentencia)
            print("\n" + tabla([d[0] for d in cur.description], cur.fetchall(), args.decimales))
    except sqlite3.Error as e:
        print(f"\nERROR de SQL: {e}")
        return 1
    finally:
        con.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
