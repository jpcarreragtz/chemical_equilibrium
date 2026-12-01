# chemical_equilibrium — mapa del proyecto

Solver de equilibrio químico del curso (Método A: avance de reacción ξ,
Smith–Van Ness; Método B: tabla estequiométrica de Fogler) con
autovalidación, más los ejercicios y exámenes resueltos con él.

## Árbol

```
chemical_equilibrium/
├── README.md                    # este mapa
├── core/                        # MOTOR — no se toca salvo para corregir bugs
│   ├── __init__.py              # rutas del proyecto: ROOT, DATA, SALIDAS
│   ├── entorno.py               # si a python3 le falta numpy/scipy/matplotlib, relanza el script con .venv/bin/python
│   ├── equilibrium.py           # solvers (Método A y Método B), K<->Kc, checks
│   ├── reactions.py             # parser: "C3H8 + 3 H2O = 3 CO + 7 H2" -> nu
│   ├── thermo.py                # Cp/R (C.1), ec. 13.18, Van't Hoff, carga del JSON
│   ├── nonideal.py              # phi de Pitzer (virial), gammas de Wilson y Margules, K_phi (Lewis-Randall)
│   ├── convenciones.py          # ÚNICO lugar que decide cómo entra K_phi: "maestra" (default) | "rigurosa"
│   ├── energia.py               # 2do parcial: balance de energía con reacción, HHV/LHV, T flama adiabática
│   ├── exercise.py              # motor de plantilla: run_exercise(...)
│   ├── independencia.py         # S23–S24: reacciones independientes por el método matricial, con aritmética exacta (fractions.Fraction)
│   ├── gibbs.py                 # S25–S29: minimización de G sin reacciones ni valor inicial (RAND), restricciones extra (ASF), fases condensadas con prueba de fase, datos y validación
│   ├── resultados_db.py         # base de resultados SQLite: guarda las corridas de un ejercicio y corre consultas
│   └── selfcheck.py             # 12 puntos de autovalidación (validate, sweep)
├── data/
│   ├── sva_tables.json          # Smith–Van Ness C.1/C.4, 42 especies verificadas
│   ├── criticas_b1.json         # Tc, Pc, ω (Tabla B.1) para phi de Pitzer
│   ├── janaf_dgf.json           # ΔG°f por T capturados de janaf.nist.gov, con su tabla (gases y fases de referencia)
│   ├── ft_s27_maestra.json      # S27 Fischer–Tropsch: ΔG a 500 K y φ de la maestra (Sesión 27, diapositiva Datos)
│   └── raw/                     # (fotos/pdf de tablas originales; fuera de git)
├── tests/
│   ├── tests.py                 # casos a–z con respuesta conocida (exit 0 = PASS)
│   └── main.py                  # suite original de 4 casos del curso
├── plantilla/
│   ├── plantilla_ejercicio.py   # copia esto para cada ejercicio nuevo (equilibrio; fugacidad="lewis" opcional)
│   ├── plantilla_presion_fugacidad.py  # 1 reacción gas: y a (T, P) o T para y objetivo, gi | Lewis-Randall
│   ├── plantilla_gibbs.gms      # GAMS: minimización de Gibbs (NLP + CNS, IPOPT) con salida limpia; base de todo .gms nuevo
│   └── plantilla_balance_energia.py  # Q / T flama adiabática / HHV-LHV (2do parcial)
├── ejercicios/                  # un folder por ejercicio, con su .py y su .gms juntos
│   ├── README.md                # ÍNDICE: folder, sesión, tema, método y resultado clave
│   ├── RESUMEN_s26_s28.md       # resultados, respuestas, supuestos e inconsistencias de S26–S28
│   ├── sNN_ejN_tema/            # 14 de los 15 folders, de s06_ej2_reformado_propano/ a s28_ej2_si_epitaxial/
│   └── Ej. Sesion 29/           # el folder 15 y la excepción: los tres ejercicios de S29 juntos (Ej1, Ej2 y Ej3)
│       └── RESUMEN_s29.md       # resultados y respuestas de S29, y la comparación del Si epitaxial de S28 con la diapositiva
├── notebooks/                   # estudio (00_teoria) y versión-reporte (ej2_reporte); NO canónicos
├── examenes/
│   ├── parcial1_otono2026/      # parcial1_p1/p2/p3.py (ejecutables)
│   │   ├── entrega_parcial1/    # CONGELADA: evidencia entregada el 15/09/2026
│   │   └── preliminares/        # versiones previas del mismo parcial (históricas)
│   ├── parcial2_otono2026/examen/    # 2do parcial práctico (22/10/2026): 3 problemas (etilbenceno→estireno, combustible CH4/H2, oxidación de H2S), correr_examen.py y RESUMEN_examen.md
│   ├── parcial2_otono2026/practica/  # 5 ejercicios adicionales del 2do parcial + GUIA_planteamientos.md
│   ├── parcial2_otono2026/simulacro/ # simulacro: 1 problema por tipo, copias de las plantillas (correr_simulacro.py)
│   ├── parcial3_otono2026/examen/    # 3er parcial práctico (01/12/2026), Problema 3: pentanos a
│   │                                 # 800 K, 1 y 5 bar, Lagrange en Python y GAMS
│   └── primavera2026/           # o-cresol, n-butano→anhídrido maleico, pirólisis
├── proyecto/                    # proyecto final (Otoño 2026): equilibrio de metanol y DME, gas ideal y Peng–Robinson; autocontenido, ver proyecto/README.md
├── sql/                         # base de resultados SQLite: esquema, consultas y práctica
│   ├── esquema.sql              # las 6 tablas, con las unidades de cada columna
│   ├── correr_consulta.py       # corre un .sql contra la base e imprime una tabla
│   ├── consultas/               # 11 consultas resueltas, numeradas, cada una con su concepto de SQL
│   ├── practica.md              # 8 preguntas para escribir la consulta
│   └── practica_soluciones.md   # sus respuestas, con la salida real
└── salidas/                     # CSV/PNG regenerables (default de run_exercise) y resultados.db; fuera de git
```

## Cómo hacer un ejercicio nuevo

```bash
mkdir ejercicios/sNN_ejN_tema
cp plantilla/plantilla_ejercicio.py ejercicios/sNN_ejN_tema/sNN_ejN_tema.py
cp plantilla/plantilla_gibbs.gms    ejercicios/sNN_ejN_tema/sNN_ejN_tema.gms   # si lleva GAMS
# edita SOLO el bloque INPUTS (reacciones como texto, alimentación, fase,
# P, T, K directas o especies_termo para calcular K(T) del JSON)
python3 ejercicios/sNN_ejN_tema/sNN_ejN_tema.py
```

Cada ejercicio vive en su propio folder y se agrega una fila al índice
[ejercicios/README.md](ejercicios/README.md).

Lee el reporte de AUTOVALIDACIÓN: `[FAIL]` = no confíes, `[WARN]` = revisa
a mano, `[info]` 4/5/12 = compara δ_j y n_T(ξ), la expresión simbólica de
cada K y el factor (P/P°)^δ contra tu derivación a mano. CSV y gráfica
quedan en `salidas/`.

## Ejecutar por celdas en VS Code (tablas y gráficas inline)

`plantilla/plantilla_ejercicio.py` y
`ejercicios/s06_ej2_reformado_propano/ej2_mio.py` están divididos
en celdas con marcadores `# %%` (comentarios: no cambian nada al correr
como script). Para verlos en el Interactive Window:

1. Selecciona el intérprete correcto: `Cmd+Shift+P` → "Python: Select
   Interpreter" (el que tenga numpy/scipy/matplotlib; para las tablas
   también `pandas`: `pip3 install pandas`).
2. Abre el `.py`, pon el cursor en una celda y `Shift+Enter` (o el botón
   "Run Cell" que aparece sobre `# %%`). "Run All" corre el archivo de
   arriba a abajo.
3. El Interactive Window muestra la salida de texto, los DataFrames
   (K(T), ξ/n_i/y_i, resumen de selfcheck) y la gráfica y_i vs T inline.
   Las celdas de tabla/gráfica solo tienen efecto en el kernel.

`python3 archivo.py` desde la carpeta del script sigue siendo la forma
canónica y la que valida selfcheck: su salida es exactamente la misma que
antes de dividir el archivo en celdas. Si al correr una celda falla el
`sys.path`, revisa que el directorio de trabajo del kernel sea la carpeta
del script (ajuste `jupyter.notebookFileRoot`, por omisión `${fileDirname}`).

## Notebooks (`notebooks/`)

Los `.py` de `ejercicios/` son la versión canónica y validada; los notebooks
son para estudiar y para versión-reporte. `00_teoria.ipynb` explica ec.
13.18, Cp(T), Van't Hoff y el sistema en ξ con ejemplos calculados por
`core.thermo` (K_WGS(1100 K) ≈ 1.006, K_NH3(298 K) ≈ 762, K_NH3(500 K) ≈
0.316); `ej2_reporte.ipynb` importa el solver desde `core`, agrega la
derivación, tablas y gráfica, y termina en selfcheck (mismos números que
`ejercicios/s06_ej2_reformado_propano/ej2_mio.py`). Se regeneran con
`cd notebooks && jupyter nbconvert --to notebook --execute --inplace *.ipynb`.

## Cómo correr un ejercicio

**Terminal.** Desde cualquier carpeta y con cualquier `python3`:

```bash
cd "/Users/jpcg/Library/Mobile Documents/com~apple~CloudDocs/IBERO/EQ. Químico/chemical_equilibrium"
python3 ejercicios/s27_fischer_tropsch/s27_fischer_tropsch.py
# o: cd ejercicios/s27_fischer_tropsch && python3 s27_fischer_tropsch.py
```

La ruta va **entre comillas** porque "Mobile Documents" y "EQ. Químico"
llevan espacio; sin comillas, `cd` falla con "too many arguments" o "no such
file or directory".

El índice de todos los ejercicios está en [ejercicios/README.md](ejercicios/README.md).

Cada script de `ejercicios/`, `plantilla/` y `examenes/` busca hacia arriba la
carpeta que contiene `core/`, la pone en `sys.path` e importa `core.entorno`
justo después; por eso corre igual a cualquier profundidad. Si el `python3`
de la terminal no tiene numpy, scipy o matplotlib (por ejemplo
`/usr/bin/python3`, el 3.9 de Apple, que no tiene scipy y daba
`ModuleNotFoundError: No module named 'scipy'`), el script se relanza solo
con `.venv/bin/python`. Si no existe el `.venv`, imprime los comandos para
crearlo. Para usar el entorno del proyecto de forma explícita:

```bash
.venv/bin/python ejercicios/s27_fischer_tropsch/s27_fischer_tropsch.py
```

**VS Code.** Abre la carpeta `chemical_equilibrium/` (no `EQ. Químico/`: el
`.venv` quedaría en una subcarpeta y VS Code puede no detectarlo).
`.vscode/settings.json` (local, fuera de git) fija
`python.defaultInterpreterPath` en `${workspaceFolder}/.venv/bin/python`, así
que "Run Python File" usa el `.venv`. Si la barra de estado muestra otro
intérprete: `Python: Select Interpreter` → `.venv`. Para correr por celdas
`# %%`, elige también el kernel `.venv`; un kernel no se puede relanzar solo
y `core.entorno` solo avisa qué falta.

**GAMS.** Dentro del folder del ejercicio, `gams s27_fischer_tropsch.gms` (o
"GAMS: Run this file" en VS Code); si `gams` no está en el PATH,
`/Library/Frameworks/GAMS.framework/Versions/Current/Resources/gams`.
Cada `.gms` imprime al final una tabla de resultados con los títulos del `.py`
y una línea de estado de los solves, y la guarda en `<nombre>_resultados.txt`
junto al `.gms`. El `.lst` solo trae los `display` finales e IPOPT no escribe
en la terminal. Con `lo=0` la terminal muestra solo la tabla.

## Cómo correr los tests

```bash
python3 tests/tests.py     # o: cd tests && python3 tests.py
```

Ambas formas funcionan (cada script ejecutable inserta la raíz del
proyecto en `sys.path`). Exit 0 =
todos los casos a–z PASS. `tests/main.py` corre la suite original (4/4).

Después de `caso_z` los casos siguen como `caso_aa`, `caso_ab`, …; se agregan al
final de la tupla de `tests/tests.py` y los existentes no se renombran.

## Base de resultados (SQLite)

Seis ejercicios guardan sus resultados en una base SQLite, `salidas/resultados.db`,
para compararlos con consultas SQL: por ejemplo, un indicador contra la composición
de la alimentación. La base no está en git; se crea sola y se regenera corriendo
los ejercicios.

| pieza | qué es |
|---|---|
| [sql/esquema.sql](sql/esquema.sql) | Las 6 tablas (`corridas`, `alimentacion`, `resultados`, `multiplicadores`, `indicadores`, `composicion`), con las unidades de cada columna |
| [core/resultados_db.py](core/resultados_db.py) | El helper: abre la base, guarda las corridas de un ejercicio en una sola transacción y corre consultas. Solo usa `sqlite3`, de la biblioteca estándar |
| [sql/correr_consulta.py](sql/correr_consulta.py) | Corre un `.sql` contra la base e imprime cada resultado como tabla |
| [sql/consultas/](sql/consultas/) | 11 consultas resueltas y numeradas; cada una dice arriba qué pregunta responde y qué concepto de SQL enseña |
| [sql/practica.md](sql/practica.md) | 8 preguntas para escribir la consulta, de fácil a difícil; las respuestas están en [sql/practica_soluciones.md](sql/practica_soluciones.md) |

**Llenar la base.** Un ejercicio escribe en ella solo cuando se corre como programa,
nunca al importarse desde los tests, y lo avisa en su última línea:

```bash
python3 "ejercicios/Ej. Sesion 29/s29_ej2_reformado_co2_gibbs.py"
# ...
# Base de resultados: 12 corridas de s29_ej2_reformado_co2_gibbs guardadas en salidas/resultados.db
```

Volver a correrlo reemplaza sus filas; no las duplica. Guardan resultados
`s26_ej1_reformado_gibbs_barrido`, `s26_ej3_h2s_o2_gibbs`, `s27_fischer_tropsch`,
`s28_si_epitaxial_lagrange`, `s29_ej2_reformado_co2_gibbs` y
`s29_ej3_hematita_lagrange`. Solo se cargan resultados de Python, no de GAMS.

**Correr una consulta.**

```bash
python3 sql/correr_consulta.py                       # lista las consultas de sql/consultas/
python3 sql/correr_consulta.py 03                    # corre sql/consultas/03_*.sql
python3 sql/correr_consulta.py sql/mias/p1.sql       # cualquier .sql tuyo
python3 sql/correr_consulta.py -c "SELECT * FROM corridas"
```

Opciones: `--sql` muestra también el texto de la consulta y `--decimales N` cambia
los decimales (6 por omisión). Un archivo puede traer varias sentencias separadas
por `;`.

**Desde Python.**

```python
from core import resultados_db

columnas, filas = resultados_db.consultar("SELECT caso, n_total_gas FROM corridas")
filas[0]["caso"]            # cada fila se lee por nombre de columna

# Al final de un ejercicio, para guardar sus corridas:
if __name__ == "__main__":
    with resultados_db.reemplazar(pathlib.Path(__file__).stem) as db:
        db.guardar_gibbs(caso, res, indicadores, variante="phi_1")   # un ResultadoGibbs
        # o db.guardar_corrida(caso, T_K=..., P_bar=..., ...)        # a mano
```

Si cambia `sql/esquema.sql`, borra `salidas/resultados.db` y vuelve a correr los
ejercicios.

## Convención de K_phi (fugacidad en fase gas)

`core/convenciones.py` es el ÚNICO lugar donde se decide de qué lado entra
K_phi = Π phi_i^ν (phi_i de especie pura a T, P; Lewis-Randall, Pitzer):

| `CONVENCION_KPHI` | fórmula | Problema 1 d) |
|---|---|---|
| `"maestra"` (**default**, la que pide la profesora) | K = K_y·(P/P°)^δ / K_phi  ⇔  K_y = K·(P/P°)^(−δ)·K_phi | 570.4 K |
| `"rigurosa"` (f̂_i = φ_i y_i P, SVA ec. 13.28) | K = K_phi·K_y·(P/P°)^δ  ⇔  K_y = K·(P/P°)^(−δ)/K_phi | 584.5 K |

Ambas se escriben K = F·K_y·(P/P°)^δ con F = `factor_Kphi(K_phi, convencion)`
y el solver ideal recibe `K_efectiva(K, K_phi, convencion)` = K/F.
`run_exercise(..., fugacidad="lewis", convencion_Kphi=None)` y
`plantilla_presion_fugacidad.py` la usan; cualquier script puede forzar la
otra con `convencion_Kphi="rigurosa"`. Para cambiar el default del proyecto
edita solo `CONVENCION_KPHI`.

## Convenciones

- Los scripts se corren `python3 archivo.py` DESDE la carpeta del script
  (o desde donde sea: no dependen del cwd).
- Imports del motor siempre como `from core.thermo import ...`; dentro de
  `core/` son relativos (`from .equilibrium import ...`).
- Datos: `core` expone `ROOT`, `DATA`, `SALIDAS`; el JSON se carga con
  `core.thermo.cargar_datos([...])` (ruta `DATA / "sva_tables.json"`).
- Salidas regenerables → `salidas/` (default de `run_exercise`) o junto al
  script del examen; NUNCA en la raíz.
- `examenes/.../entrega_parcial1/` está congelada como evidencia (ver su
  LEEME.txt): sus copias de scripts apuntan a la estructura vieja a
  propósito; las versiones ejecutables viven un nivel arriba.
