# Proyecto final — equilibrio de la síntesis de metanol y DME

Equilibrio Químico, Otoño 2026 (Dra. Hurtado). Enunciado: `Proyecto_2026_B.pdf`.

Modelo de equilibrio de tres reacciones simultáneas en una fase gas, con gas
ideal y con gas real (Peng–Robinson), y el estudio paramétrico de la Tabla 1
del enunciado.

    R1: CO  + 2 H2 = CH3OH
    R2: CO2 + 3 H2 = CH3OH + H2O
    R3: 2 CH3OH   = DME + H2O

La water-gas shift no se agrega: es R1 − R2.

## Cómo se corre

    python3 proyecto/proyecto_metanol_dme.py

o con el botón ▶ de VS Code. Tarda unos 2 s. Termina con código 0 si ninguna
validación falla.

Todas las entradas están en `datos_proyecto.json`, bloque `casos`: T, P y
alimentación de referencia, las listas de temperaturas, presiones y relaciones
H2/CO, y los barridos finos de las figuras. Se cambia ahí y se vuelve a correr;
todas las salidas se regeneran.

## Archivos

| archivo | contenido |
|---|---|
| `datos_proyecto.json` | Todos los datos, con la fuente de cada uno, y los casos |
| `modelo.py` | El modelo: datos, ΔG°f(T), ΔH°f(T), K(T), Peng–Robinson, solver, indicadores e indicador de condensación |
| `proyecto_metanol_dme.py` | Script principal: resuelve los casos, imprime las tablas, corre las validaciones y escribe las salidas |
| `salidas/RESULTADOS.md` | Lo mismo que sale en la terminal, en Markdown. De aquí sale el reporte |
| `salidas/tabla_K.csv` | Por T y reacción: ΔG°, ΔH°, K y ln K (400 K y de 450 a 600 K cada 10 K) |
| `salidas/resultados_casos.csv` | Una fila por caso de la Tabla 1 y modelo |
| `salidas/barridos.csv` | Los barridos finos de las figuras |
| `salidas/fig1…fig5_*.png` | Las cinco figuras, a 200 dpi y sin título dentro de la imagen |
| `matlab/proyecto_metanol_dme.m` | El mismo cálculo en MATLAB (entregable B): autocontenido y sin toolboxes. Se corre con Run y guarda sus figuras y un CSV en `matlab/salidas_matlab/`. Probado en GNU Octave: 9 PASS, 0 FAIL, y los avances coinciden con los de Python hasta la sexta decimal |
| `reporte/Reporte_metanol_DME.docx` | El reporte (entregable A). El PDF queda fuera del repositorio por la regla `*.pdf` |

`modelo.py` solo usa `numpy` y `scipy`, y no depende de `core/`: funciones
cortas, sin clases y con vectores en el orden `CO, CO2, H2, CH3OH, H2O, DME`,
para portarlo a MATLAB. El script principal usa `core` en tres lugares:
`core.entorno` al inicio, `core.nonideal.phi_pitzer` en la validación 7 y
`core.gibbs.minimizar_gibbs` en la validación 8.

## De dónde sale cada figura y tabla del reporte

Todas las figuras del reporte son los PNG que escribe `proyecto_metanol_dme.py`
en `salidas/`, sin editar. Para regenerarlas basta volver a correr el script.
El reporte no usa `fig1_lnK_vs_T.png`: esos valores van en su Tabla 2.

| en el reporte | archivo | función que la dibuja | datos que grafica |
|---|---|---|---|
| Figura 1. Efecto de la temperatura | `salidas/fig2_efecto_T.png` | `figura_efecto` | `barridos.csv`, estudio `T` (líneas) y `resultados_casos.csv` (marcadores) |
| Figura 2. Efecto de la presión | `salidas/fig3_efecto_P.png` | `figura_efecto` | `barridos.csv`, estudio `P`, y `resultados_casos.csv` |
| Figura 3. Efecto de H2/CO | `salidas/fig4_efecto_H2_CO.png` | `figura_efecto` | `barridos.csv`, estudio `H2/CO`, y `resultados_casos.csv` |
| Figura 4. Coeficientes de fugacidad contra P | `salidas/fig5_phi_vs_P.png` | `figura_phi` | columnas `phi_*` del estudio `P`, modelo PR |

En las figuras 1 a 3 el panel (a) grafica `X_CO` y `X_CO2`, y el panel (b)
`n_CH3OH_mol` y `n_DME_mol`. Línea continua y marcador lleno: Peng–Robinson;
línea punteada y marcador hueco: gas ideal. Los marcadores son los casos de la
Tabla 1 del enunciado. Las cuatro figuras se generan desde
`hacer_figuras`, que también escribe `fig1_lnK_vs_T.png`.

| en el reporte | de dónde sale |
|---|---|
| Tabla 1. Propiedades de formación y críticas | `datos_proyecto.json`; impresa en la sección 1 de `RESULTADOS.md` |
| Tabla 2. Constantes de equilibrio y ΔH° | `salidas/tabla_K.csv`; sección 3 de `RESULTADOS.md` |
| Tabla 3. Indicadores con Peng–Robinson | `salidas/resultados_casos.csv`, renglones con modelo `PR`; secciones 4 a 6 y 8 de `RESULTADOS.md` |
| Tabla 4. Efecto de la no idealidad | `salidas/resultados_casos.csv` (columnas `Z`, `phi_*` y `Kphi_*`); el cambio porcentual es PR contra gas ideal; secciones 4, 5 y 7 de `RESULTADOS.md` |

`matlab/proyecto_metanol_dme.m` dibuja las mismas curvas con los mismos números
(función `figuras`), pero con el estilo de MATLAB: no son las imágenes que están
en el reporte.

## Modelo

Balances con avances ξ1, ξ2, ξ3 (mol): n_i = n_i,0 + Σ_j ν_ij ξ_j. Un avance
puede ser negativo (ξ2 < 0: R2 va en reversa y se forma CO2); lo que se exige
es n_i > 0.

Ecuación de equilibrio en su forma rigurosa (SVA ec. 13.28), con el coeficiente
de fugacidad en la mezcla:

    K_j = Π_i ( y_i φ_i P / P° )^ν_ij = K_φ,j · K_y,j · (P/P°)^δ_j      δ = (−2, −2, 0)

No se usa `core/convenciones.py`: su default "maestra" no aplica a este
proyecto.

- Gas ideal: φ_i = 1.
- Gas real: φ_i de Peng–Robinson en la mezcla, con k_ij = 0, evaluado a la
  composición de equilibrio dentro del solver. Se toma la raíz mayor de la
  cúbica y se cuenta cuántas raíces reales mayores que B hay.

K_j = exp(−ΔG°_j/RT), con ΔG°_j = Σ_i ν_ij ΔG°f,i(T), R = 8.314 J/(mol K) y
P° = 1 bar.

Solución: `scipy.optimize.least_squares` sobre los residuales logarítmicos
r_j = Σ_i ν_ij ln(y_i φ_i P/P°) − ln K_j. El punto inicial del gas ideal es el
promedio de 200 puntos factibles al azar (la región factible es convexa, así
que el promedio también es factible); la solución ideal es el punto inicial de
Peng–Robinson. El jacobiano es analítico en la parte de gas ideal y por
diferencias centrales de ln φ en la de Peng–Robinson: con el jacobiano por
diferencias de r el solver se atora cuando una especie es traza (P = 0.01 bar).

## De dónde sale cada dato

| dato | fuente |
|---|---|
| ΔG°f(T), ΔH°f(T) y log Kf de CO, CO2 y H2O; H2 = 0 | NIST-JANAF, tablas C-093, C-095, H-064 y H-050. Tabulado en 400, 500 y 600 K; en cualquier otra T, interpolación lineal entre los dos puntos vecinos, con aviso |
| CH3OH: ΔH°f,298, ΔG°f,298 y Cp/R | Smith, Van Ness y Abbott, 7a ed., Tablas C.1 y C.4, integrados con la ec. 13.18. El metanol no está en JANAF |
| DME: ΔH°f,298 | NIST Chemistry WebBook (Pilcher, Pell, et al., 1964) |
| DME: S°298 y Cp(T) | Chao, Hall, Marsh y Wilhoit (1986), Tabla 12. Cp/R = A + B T + C T² ajustado a 6 puntos; el script rehace el ajuste y lo compara con el JSON |
| DME: ΔG°f,298 | ΔH°f − T0·ΔS°f, con las entropías de C(grafito), H2 y O2 de JANAF (C-002, H-050 y O-029). El DME no está en JANAF ni en SVA |
| Cp/R de C(grafito), H2 y O2 | SVA, Tablas C.1 y C.2 |
| Tc, Pc y ω | SVA Tabla B.1; DME de Wu, Zhou y Lemmon (2011) |
| Antoine de CH3OH y H2O | NIST Chemistry WebBook; solo para el indicador de condensación |
| H − H(Tr) y S de C, H2 y O2 a 400, 500 y 600 K | JANAF C-002, H-050 y O-029; solo para la validación 5 |

Las referencias completas, con DOI y URL, están en los campos `_fuente` de
`datos_proyecto.json` y salen impresas en la sección 1 de `RESULTADOS.md`.

Las claves de especie son `CO, CO2, H2, CH3OH, H2O, DME`. En
`data/sva_tables.json` la clave `C2H6O` es etanol, no DME.

## Validaciones

El script imprime PASS, FAIL o info en cada una:

1. Balance de C, H y O en todos los casos.
2. Factibilidad: n_i > 0 y Σy_i = 1.
3. Convergencia (máx |r_j| < 1e-8) y unicidad desde 8 arranques al azar.
4. K de la WGS (K1/K2) contra log Kf de JANAF a 400, 500 y 600 K.
5. ΔG°f(T) del DME: ec. 13.18 contra el cálculo directo con la tabla de Chao (informativa).
6. Límite de gas ideal: a 0.01 bar, Peng–Robinson da φ → 1 y los mismos ξ.
7. φ de especie pura: Peng–Robinson contra la virial de Pitzer (informativa).
8. El caso de referencia ideal contra `core.gibbs.minimizar_gibbs` con los mismos ΔG°f.
9. Tendencias: X_CO baja al subir T y sube al subir P.

Antes, en la sección 2, comprueba el ajuste de Cp del DME y su ΔG°f,298.

## Límites del modelo

- Una sola fase gas. El indicador D = Σ y_i·P/Psat_i sobre metanol y agua
  avisa cuándo esa suposición es dudosa (D ≥ 1); es un criterio aproximado
  (Raoult, líquido ideal), no un cálculo de dos fases.
- Peng–Robinson con k_ij = 0.
- Equilibrio termodinámico: no hay cinética ni catalizador.
- JANAF se interpola linealmente fuera de 400, 500 y 600 K.
