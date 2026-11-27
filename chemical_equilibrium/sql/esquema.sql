-- esquema.sql — Base de resultados del proyecto (SQLite): salidas/resultados.db
--
-- La base se crea sola con core/resultados_db.py la primera vez que un ejercicio
-- se corre como programa. No se versiona: se regenera volviendo a correr los
-- ejercicios. Este archivo sí se versiona.
--
-- Cada tabla es STRICT (SQLite 3.37 o más): una columna REAL solo acepta
-- números, así que un texto o un NaN (que SQLite guarda como NULL) no entran.
-- Los nombres de especie son los del proyecto, con la fase en el nombre cuando
-- es condensada: "H2O" es gas; "Fe2O3(s)" y "Si(s)" son sólidos.

-- SQLite no revisa las claves foráneas si no se le pide, y la instrucción vale
-- solo para la conexión que la ejecuta: core/resultados_db.py la repite cada
-- vez que abre la base.
PRAGMA foreign_keys = ON;

-- Una fila por equilibrio calculado.
CREATE TABLE IF NOT EXISTS corridas (
    corrida_id  INTEGER PRIMARY KEY,           -- sin unidades; SQLite lo asigna
    ejercicio   TEXT    NOT NULL,              -- nombre del script, sin .py
    caso        TEXT    NOT NULL,              -- etiqueta del caso dentro del ejercicio
    solver      TEXT    NOT NULL,              -- "python" (GAMS no se carga todavía)
    variante    TEXT    NOT NULL DEFAULT '',   -- escenario del mismo caso: "phi_pitzer", "phi_1"
    T_K         REAL    NOT NULL CHECK (T_K > 0),      -- K
    P_bar       REAL    NOT NULL CHECK (P_bar > 0),    -- bar
    n_total_gas REAL    NOT NULL,              -- mol de gas en el equilibrio
    factible    INTEGER NOT NULL DEFAULT 1 CHECK (factible IN (0, 1)),
                                               -- 1 = equilibrio real; 0 = supuesto que no
                                               -- cumple n >= 0 (se guarda para compararlo)
    fecha       TEXT    NOT NULL,              -- cuándo se guardó: AAAA-MM-DDTHH:MM:SS, hora local
    UNIQUE (ejercicio, caso, solver, variante)
) STRICT;

-- Lo que entra al reactor. Solo las especies con n0 > 0.
CREATE TABLE IF NOT EXISTS alimentacion (
    corrida_id  INTEGER NOT NULL REFERENCES corridas (corrida_id) ON DELETE CASCADE,
    especie     TEXT    NOT NULL,              -- fórmula, con la fase si es condensada
    n0          REAL    NOT NULL CHECK (n0 > 0),       -- mol alimentados
    PRIMARY KEY (corrida_id, especie)
) STRICT;

-- Composición de equilibrio: todas las especies del modelo, también las que
-- quedan en 0 (una fase candidata que no se forma tiene n = 0).
CREATE TABLE IF NOT EXISTS resultados (
    corrida_id  INTEGER NOT NULL REFERENCES corridas (corrida_id) ON DELETE CASCADE,
    especie     TEXT    NOT NULL,              -- fórmula, con la fase si es condensada
    fase        TEXT    NOT NULL CHECK (fase IN ('gas', 'solido')),
    n           REAL    NOT NULL,              -- mol en el equilibrio
    y           REAL,                          -- fracción mol en el gas; NULL en un sólido
    phi         REAL,                          -- coeficiente de fugacidad, sin unidades;
                                               -- NULL en un sólido o si el ejercicio no lo usa
    PRIMARY KEY (corrida_id, especie),
    CHECK ((fase = 'gas' AND y IS NOT NULL)
        OR (fase = 'solido' AND y IS NULL AND phi IS NULL))
) STRICT;

-- Multiplicadores de Lagrange de los balances de átomos, con la convención de
-- core/gibbs.py:  dGf_i/RT + ln(y_i phi_i P/P0) + SUM_e a_ei lambda_e/RT = 0.
CREATE TABLE IF NOT EXISTS multiplicadores (
    corrida_id   INTEGER NOT NULL REFERENCES corridas (corrida_id) ON DELETE CASCADE,
    elemento     TEXT    NOT NULL,             -- símbolo del elemento: "C", "H", "Fe"
    lambda_RT    REAL    NOT NULL,             -- lambda/RT, sin unidades
    lambda_J_mol REAL    NOT NULL,             -- lambda en J/mol = lambda_RT * R * T, R = 8.314 J/(mol K)
    PRIMARY KEY (corrida_id, elemento)
) STRICT;

-- Números derivados de cada corrida: X_CH4, H2_CH4, H2_CO, M, D_s...
-- Las unidades dependen del indicador; cada ejercicio las dice en su docstring.
CREATE TABLE IF NOT EXISTS indicadores (
    corrida_id  INTEGER NOT NULL REFERENCES corridas (corrida_id) ON DELETE CASCADE,
    nombre      TEXT    NOT NULL,              -- "X_CH4", "H2_CO", "M"...
    valor       REAL    NOT NULL,              -- en las unidades del indicador
    PRIMARY KEY (corrida_id, nombre)
) STRICT;

-- Átomos de cada elemento en cada especie. No depende de la corrida: es una
-- tabla de consulta que se llena con core.reactions.parse_formula.
CREATE TABLE IF NOT EXISTS composicion (
    especie     TEXT    NOT NULL,              -- fórmula, con la fase si es condensada
    elemento    TEXT    NOT NULL,              -- símbolo del elemento
    atomos      INTEGER NOT NULL CHECK (atomos > 0),   -- átomos del elemento por molécula
    PRIMARY KEY (especie, elemento)
) STRICT;
