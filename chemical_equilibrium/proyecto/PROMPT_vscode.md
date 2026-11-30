# Proyecto final de Equilibrio Químico — metanol y DME (Otoño 2026)

Trabaja paso a paso y sin prisa. No adivines datos ni métodos: si algo no cuadra o falta, detente y dímelo antes de seguir.

## 0. Lee primero

1. `proyecto/Proyecto_2026_B.pdf` — enunciado de la Dra. Hurtado.
2. `proyecto/datos_proyecto.json` — todos los datos, ya leídos de su fuente y con la referencia de cada uno.
3. `CLAUDE.md` de este repo.

## 1. Qué se va a construir

Un modelo de equilibrio de tres reacciones simultáneas en fase gas, con gas ideal y con gas real (Peng–Robinson), y el estudio paramétrico de la Tabla 1 del enunciado.

- R1: CO + 2 H₂ ⇌ CH₃OH
- R2: CO₂ + 3 H₂ ⇌ CH₃OH + H₂O
- R3: 2 CH₃OH ⇌ CH₃OCH₃ + H₂O

La water-gas shift no se agrega como reacción: es R1 − R2.

**Reglas de este proyecto**

- Todo vive en `proyecto/`. Es una excepción pedida por mí a la regla de `ejercicios/sNN_ejN_tema/`.
- El entregable final para la maestra será un archivo de MATLAB, que haremos después a partir de este código. Por eso el código debe ser **autocontenido y fácil de portar**: solo `numpy`, `scipy` y `matplotlib`, funciones cortas con un propósito cada una, sin clases ni dependencias de `core/` (salvo `core.entorno` al inicio y las validaciones cruzadas del punto 8).
- La ecuación de equilibrio va en su **forma rigurosa** (SVA ec. 13.28, con φ̂ᵢ en la mezcla). **No uses `core/convenciones.py`**: su default "maestra" no aplica aquí. Ya lo decidí.
- No modifiques `core/` ni `data/sva_tables.json`. Lo único que se toca fuera de `proyecto/`: agregar a `data/janaf_dgf.json` los ΔG°f nuevos (paso 3 de "JANAF en cada ejercicio" de `CLAUDE.md`) y una línea en `README.md` y `CLAUDE.md` que diga que existe `proyecto/`.
- Las claves de especie son `CO, CO2, H2, CH3OH, H2O, DME`. Ojo: en `data/sva_tables.json` la clave `C2H6O` es etanol, no DME.
- Antes de programar, vuelve a leer en https://janaf.nist.gov/tables/ las tablas C-093, C-095 y H-064 (`.txt`) y confirma que los valores del JSON coinciden. Si alguno difiere, avísame.

## 2. Archivos

| archivo | contenido |
|---|---|
| `proyecto/modelo.py` | Funciones: carga de datos, ΔG°f(T), ΔH°f(T), K(T), Peng–Robinson, solver, indicadores, indicador de condensación |
| `proyecto/proyecto_metanol_dme.py` | Script principal. Corre con el botón ▶. Imprime tablas limpias, corre las validaciones y guarda las salidas |
| `proyecto/salidas/` | CSV, figuras PNG y `RESULTADOS.md` |
| `proyecto/README.md` | Qué es, cómo se corre, de dónde sale cada dato |

El script principal empieza con el bloque de `RAIZ` + `import core.entorno` que marca `CLAUDE.md`. Las entradas (T, P, alimentación, listas de casos) se leen del JSON, de modo que cambiar una entrada y volver a correr reproduce todo.

## 3. Balances molares

Con avances ξ₁, ξ₂, ξ₃ (mol) y alimentación n₀:

$$n_i = n_{i,0} + \sum_{j=1}^{3} \nu_{ij}\,\xi_j \qquad\qquad y_i = \frac{n_i}{\sum_k n_k}$$

- n_CO = n_CO,0 − ξ₁
- n_CO2 = n_CO2,0 − ξ₂
- n_H2 = n_H2,0 − 2ξ₁ − 3ξ₂
- n_CH3OH = ξ₁ + ξ₂ − 2ξ₃
- n_H2O = ξ₂ + ξ₃
- n_DME = ξ₃
- n_total = n₀,total − 2ξ₁ − 2ξ₂

Factibilidad física: **todas las nᵢ > 0**. Un avance sí puede ser negativo (ξ₂ < 0 significa que R2 va en reversa y se forma CO₂); eso no es un error.

## 4. Constantes de equilibrio

$$\Delta G^\circ_j(T) = \sum_i \nu_{ij}\,\Delta G^\circ_{f,i}(T) \qquad\qquad K_j = \exp\!\left(\frac{-\Delta G^\circ_j}{R\,T}\right)$$

con R = 8.314 J/(mol·K) y P° = 1 bar. ΔG°f,i(T) y ΔH°f,i(T) de cada especie:

- **CO, CO₂, H₂O, H₂:** JANAF (`janaf` en el JSON). En 400, 500 y 600 K, el valor tabulado. En cualquier otra T, interpolación lineal entre los dos puntos vecinos (450 y 550 K caen aquí). Imprime un aviso cuando se interpola.
- **CH₃OH:** no está en JANAF. Reacción de formación C(grafito) + 2 H₂ + ½ O₂ → CH₃OH con ΔH°f,298, ΔG°f,298 y Cp/R de SVA, integrada con la ec. 13.18 de SVA (misma fórmula que `core.thermo.reaction_thermo`, pero reescrita dentro de `modelo.py`).
- **DME:** no está en JANAF ni en SVA. Formación 2 C(grafito) + 3 H₂ + ½ O₂ → DME con los datos de `dme` en el JSON: ΔH°f,298 del NIST WebBook, ΔG°f,298 calculado con S° de Chao et al. (1986) y las entropías de los elementos de JANAF, y Cp/R ajustado a la tabla de Chao. Rehaz el ajuste con `numpy.polyfit` sobre los 6 puntos y comprueba que da los coeficientes del JSON. Los Cp de los elementos son los de SVA.

ΔH°ⱼ(T) = Σ νᵢⱼ ΔH°f,i(T) con las mismas fuentes; se necesita para la discusión.

## 5. Ecuación de equilibrio con fugacidades

Con f̂ᵢ = yᵢ φ̂ᵢ P:

$$K_j = \prod_i \left(\frac{y_i\,\hat{\phi}_i\,P}{P^\circ}\right)^{\nu_{ij}} = K_{\phi,j}\;K_{y,j}\left(\frac{P}{P^\circ}\right)^{\delta_j}$$

con δ₁ = −2, δ₂ = −2, δ₃ = 0.

- **Gas ideal:** φ̂ᵢ = 1.
- **Gas real:** φ̂ᵢ de Peng–Robinson **en la mezcla**, a la composición de equilibrio (depende de y, así que se evalúa dentro del solver).

## 6. Peng–Robinson (mezcla, kᵢⱼ = 0)

Con R = 83.14 cm³·bar/(mol·K), y Tc, Pc, ω de `criticas` en el JSON:

$$a_i = 0.45724\,\frac{R^2\,T_{c,i}^2}{P_{c,i}}\left[1+\kappa_i\left(1-\sqrt{\frac{T}{T_{c,i}}}\right)\right]^2 \qquad b_i = 0.07780\,\frac{R\,T_{c,i}}{P_{c,i}}$$

$$\kappa_i = 0.37464 + 1.54226\,\omega_i - 0.26992\,\omega_i^2$$

$$a = \sum_i\sum_j y_i\,y_j\sqrt{a_i\,a_j} \qquad b = \sum_i y_i\,b_i \qquad A = \frac{a\,P}{R^2\,T^2} \qquad B = \frac{b\,P}{R\,T}$$

$$Z^3-(1-B)\,Z^2+(A-3B^2-2B)\,Z-(A\,B-B^2-B^3)=0$$

Se toma la raíz real mayor (fase vapor). Guarda cuántas raíces reales mayores que B hay: si hay tres, repórtalo.

$$\ln\hat{\phi}_i = \frac{b_i}{b}\,(Z-1)-\ln(Z-B)-\frac{A}{2\sqrt{2}\,B}\left[\frac{2\sum_j y_j\sqrt{a_i\,a_j}}{a}-\frac{b_i}{b}\right]\ln\!\left[\frac{Z+(1+\sqrt{2})\,B}{Z+(1-\sqrt{2})\,B}\right]$$

## 7. Solución numérica

Incógnitas ξ₁, ξ₂, ξ₃. Residuales logarítmicos, uno por reacción:

$$r_j = \sum_i \nu_{ij}\,\ln\!\left(\frac{y_i\,\hat{\phi}_i\,P}{P^\circ}\right) - \ln K_j$$

- `scipy.optimize.least_squares`, con un punto inicial que cumpla nᵢ > 0 (con solo alimentación hay ln 0).
- Se resuelve primero el caso ideal y su solución es el punto inicial del caso PR.
- Criterio: máx |rⱼ| < 1e-8 y todas las nᵢ > 0.
- Unicidad: repite desde al menos 8 puntos iniciales aleatorios factibles y verifica que todos llegan a los mismos ξ.

## 8. Casos

Referencia: 500 K, 50 bar, CO 20 mol, CO₂ 5 mol, H₂ 50 mol. Se cambia **una variable a la vez**:

| estudio | valores | lo demás |
|---|---|---|
| Temperatura | 450, 500, 550, 600 K | 50 bar, alimentación de referencia |
| Presión | 10, 30, 50, 70 bar | 500 K, alimentación de referencia |
| H₂/CO | 1.5, 2.0, 3.0 (H₂ = 30, 40, 60 mol) | 500 K, 50 bar, CO = 20 y CO₂ = 5 mol fijos |

La referencia equivale a H₂/CO = 2.5; inclúyela en la tabla y la figura de H₂/CO. Cada caso se resuelve dos veces: ideal y PR.

Para las figuras calcula además barridos finos: T de 450 a 600 K cada 10 K, P de 10 a 70 bar cada 5 bar, y H₂/CO de 1.5 a 3.0 cada 0.25.

## 9. Indicadores (por caso y por modelo)

$$X_{CO} = \frac{n_{CO,0}-n_{CO}}{n_{CO,0}} \qquad X_{CO_2} = \frac{n_{CO_2,0}-n_{CO_2}}{n_{CO_2,0}}$$

$$Y_{MeOH} = \frac{n_{MeOH}}{n_{CO,0}+n_{CO_2,0}} \qquad Y_{DME} = \frac{2\,n_{DME}}{n_{CO,0}+n_{CO_2,0}}$$

$$S_i = \frac{n_i}{n_{MeOH}+n_{DME}+n_{H_2O}} \quad (i = \text{MeOH, DME, H}_2\text{O}) \qquad S^{C}_{DME} = \frac{2\,n_{DME}}{n_{MeOH}+2\,n_{DME}}$$

Además: moles de metanol y DME, ξⱼ, nᵢ, yᵢ, n_total; y en PR también Z, φ̂ᵢ y K_φ,j. X_CO₂ puede salir negativa: se reporta tal cual.

## 10. Validaciones (PASS / FAIL en la terminal y en `RESULTADOS.md`)

1. **Balance de elementos:** C, H y O de entrada = salida en todos los casos (|Δ| < 1e-9 mol).
2. **Factibilidad:** nᵢ > 0 y Σyᵢ = 1 en todos los casos.
3. **Convergencia y unicidad:** máx |rⱼ| < 1e-8 y misma solución desde 8 arranques.
4. **K contra JANAF:** K₁/K₂ es la K de la WGS (CO + H₂O ⇌ CO₂ + H₂). Compárala a 400, 500 y 600 K con 10^(log Kf,CO₂ − log Kf,CO − log Kf,H₂O) usando la columna `logKf`. Deben coincidir dentro de 0.1 %.
5. **ΔG°f del DME:** compara el ΔG°f(T) de la ec. 13.18 a 400, 500 y 600 K contra el calculado directamente con `tabla_Chao_para_validar` y los H−H(Tr) y S de los elementos de JANAF (tablas C-002, H-050 y O-029; léelos de la página). Reporta la diferencia en J/mol y su efecto en K₃.
6. **Límite de gas ideal:** con P = 0.01 bar, PR debe dar φ̂ᵢ → 1 y los mismos ξ que el ideal.
7. **PR contra la virial:** φ de especie pura con PR contra `core.nonideal.phi_pitzer` a 500 K y 10 bar para las 6 especies. Es informativa: reporta las diferencias.
8. **Minimización de Gibbs:** estas 3 reacciones son un conjunto completo para 6 especies y 3 elementos (rango 3), así que el caso de referencia ideal debe coincidir con `core.gibbs.minimizar_gibbs` usando los mismos ΔG°f. Si su interfaz no permite pasar ΔG°f propios sin modificar `core/`, omite esta validación y dilo.
9. **Tendencias:** X_CO baja al subir T y sube al subir P (reacciones exotérmicas con Δν < 0).

## 11. Indicador de condensación

El modelo supone una sola fase gas. Para avisar cuándo esa suposición es dudosa, calcula en cada caso, con los Antoine de `antoine_nist`:

$$D = \sum_{i\,\in\,\{MeOH,\;H_2O\}} \frac{y_i\,P}{P_i^{sat}(T)} \qquad \text{solo para las especies con } T < T_{c,i}$$

D ≥ 1 indica posible fase líquida. Es un criterio aproximado (Raoult, fase líquida ideal): repórtalo como indicador, no como cálculo de dos fases. Imprime las Psat usadas y avisa si T queda fuera del intervalo de validez del Antoine.

## 12. Figuras (PNG, 200 dpi, en `proyecto/salidas/`)

Etiquetas en español, con unidades, sin título dentro de la imagen (el pie va en el reporte). Línea continua = PR, punteada = gas ideal; marcadores en los puntos de la Tabla 1; un color por especie o indicador, el mismo en todas las figuras.

1. `fig1_lnK_vs_T.png` — ln K de R1, R2 y R3 contra 1000/T.
2. `fig2_efecto_T.png` — dos paneles: (a) X_CO y X_CO₂; (b) moles de metanol y DME.
3. `fig3_efecto_P.png` — mismos dos paneles contra P.
4. `fig4_efecto_H2_CO.png` — mismos dos paneles contra H₂/CO.
5. `fig5_phi_vs_P.png` — φ̂ᵢ de las 6 especies contra P a 500 K, en la composición de equilibrio de cada presión.

## 13. Salidas

- `salidas/tabla_K.csv` — por T y reacción: ΔG°, ΔH°, K, ln K.
- `salidas/resultados_casos.csv` — una fila por caso y modelo, con todo lo del punto 9 y el indicador D.
- `salidas/barridos.csv` — los barridos finos.
- `salidas/RESULTADOS.md` — todo junto y legible: datos usados con su fuente, tabla de K, tablas de casos (ideal y PR lado a lado, con la diferencia porcentual), φ̂ᵢ, Z y K_φ por caso, validaciones con PASS/FAIL, indicador de condensación y lista de figuras. De este archivo sale el reporte.

En la terminal, tablas limpias como en los demás ejercicios.

## 14. Valores de control

Calculados aparte con estos mismos datos. Si tu resultado difiere en más de 0.5 %, **no ajustes nada para que coincida**: detente y dime cuál es la diferencia.

| cantidad | valor |
|---|---|
| ΔG°f,298 del DME | −112 915.6 J/mol |
| K₁, K₂, K₃ a 500 K | 5.652e-3, 4.104e-5, 23.50 |
| K₁, K₂, K₃ a 450 K | 7.399e-2, 1.831e-4, 44.03 |
| K₁, K₂, K₃ a 600 K | 1.106e-4, 3.898e-6, 9.120 |
| Referencia, gas ideal: ξ₁, ξ₂, ξ₃ | 19.674, −3.505, 7.518 mol |
| Referencia, PR: ξ₁, ξ₂, ξ₃ | 19.705, −3.148, 7.655 mol |
| Referencia, PR: Z | 0.9736 |
| Referencia, PR: K_φ de R1, R2, R3 | 0.763, 0.681, 1.062 |

## 15. Al terminar

1. Corre `proyecto/proyecto_metanol_dme.py` y `tests/tests.py`; los tests existentes deben seguir en PASS.
2. Haz commit con un mensaje claro. **No hagas push** hasta que yo lo pida.
3. Dime: qué archivos creaste, el resultado de cada validación, la comparación contra los valores de control y cualquier cosa que te haya parecido rara (casos con D ≥ 1, tres raíces en PR, interpolaciones, datos que no coincidieron con la fuente).
