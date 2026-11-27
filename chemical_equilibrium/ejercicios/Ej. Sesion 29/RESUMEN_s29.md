# Resumen de la Sesión 29 y ejercicios adicionales del tercer parcial (O26)

Generado el 2026-11-23. Todas las tablas de este archivo están copiadas de la salida real de
los scripts de Python y de los `.gms` (corrida del 2026-11-23); el texto alrededor es el
único que se escribió a mano. Python es la versión canónica y GAMS la segunda vía.
R = 8.314 J/(mol·K).

Archivos, todos en `ejercicios/Ej. Sesion 29/` (excepción pedida a la regla de un folder por
ejercicio):

| archivo | qué resuelve |
|---|---|
| `s29_ej1_reacciones_independientes.py` | Ejercicio 1, solo Python |
| `s29_ej2_reformado_co2_gibbs.py` y `.gms` | Ejercicio 2 |
| `s29_ej3_hematita_lagrange.py` y `.gms` | Ejercicio 3 |

La Parte 0 quedó como sección 4 de `ejercicios/s28_ej2_si_epitaxial/` (`.py` y `.gms`).

Para correr, desde `chemical_equilibrium/`: `python "ejercicios/Ej. Sesion 29/<archivo>.py"`.
GAMS, dentro del folder: `gams <archivo>.gms` (con `lo=0` la terminal muestra solo la tabla).

## Carpeta `Ej. Sesion 29` (nombre con espacios y punto)

Se comprobó con un par de archivos de prueba, que ya se borraron, y después con los archivos
reales:

| qué | resultado |
|---|---|
| búsqueda de `RAIZ` (carpeta que contiene `core/`) | funciona corriendo desde `chemical_equilibrium/` y desde el folder |
| `cargar_ejercicio` de `tests/tests.py` | encuentra `ejercicios/*/<nombre>.py` dentro del folder |
| `.gitignore`: `ipopt.opt`, `*.lst`, `*_resultados.txt` | los tres quedan ignorados (`git check-ignore`) |
| `execute 'cat "..."'` de los `.gms` | imprime el reporte, corriendo GAMS desde el folder y desde otro directorio |

## Parte 0 — Si epitaxial (S28) con la diapositiva de S29

Sección nueva "4. S29: comparación con la maestra" en `s28_si_epitaxial_lagrange.py` y en
`s28_si_lagrange.gms`. Lo que ya existía no cambió: las 51 líneas anteriores de la salida de
Python son idénticas byte a byte, y en el reporte de GAMS solo hay líneas agregadas.
Datos: los mismos ΔfG°(1300 K) de JANAF de `s24_ej3`.

Python:

```text
4. S29: comparación con la maestra (diapositiva Resultados)
-----------------------------------------------------------
λ en J/mol: λ = (λ/RT)·R·T, con R = 8.314 J/(mol·K) y T = 1300 K (RT = 10808.2 J/mol).

a) SiCl4:H2 = 1:10 a 1300 K y 1 bar, con Si(s)
especie        n_i (mol)         y_i     % mol   maestra n_i      |Δn|
SiCl2           0.144599    0.012957    1.2957      0.144599   8.5E-10
SiCl4           0.506008    0.045341    4.5341      0.506008   4.8E-08
SiCl3H          0.307098    0.027518    2.7518      0.307098   4.5E-07
SiCl2H2         0.026287    0.002356    0.2356      0.026287   3.1E-07
SiClH3          0.000632    0.000057    0.0057      0.000632   4.7E-07
SiH4            0.000006    0.000001    0.0001      0.000006   3.2E-07
H2              9.463068    0.847948   84.7948      9.463068   4.3E-07
HCl             0.712267    0.063823    6.3823      0.712267   3.8E-07
gas total      11.159967    1.000000  100.0000     11.159967   4.1E-07
Si(s)           0.015368                            0.015368   4.1E-07
λ_Si (J/mol)          0.000000   (con sólido, λ_Si = −ΔfG_Si(s) = 0)
λ_Cl (J/mol)      1.314929E+05   maestra 1.314929E+05
λ_H  (J/mol)        891.332515   maestra 891.332515

a) SiCl3H:H2 = 1:10 a 1300 K y 1 bar, con Si(s)
especie        n_i (mol)         y_i     % mol   maestra n_i      |Δn|
SiCl2           0.119480    0.010475    1.0475      0.119480   4.3E-07
SiCl4           0.338005    0.029632    2.9632      0.338005   4.7E-07
SiCl3H          0.232301    0.020366    2.0366      0.232301   2.7E-07
SiCl2H2         0.022518    0.001974    0.1974      0.022518   4.7E-08
SiClH3          0.000614    0.000054    0.0054      0.000614   4.8E-07
SiH4            0.000007    0.000001    0.0001      0.000007   5.5E-08
H2             10.027162    0.879070   87.9070     10.027162   5.0E-07
HCl             0.666469    0.058429    5.8429      0.666469   4.8E-07
gas total      11.406556    1.000000  100.0000     11.406556   2.3E-07
Si(s)           0.287076                            0.287076   2.1E-07
λ_Si (J/mol)          0.000000   (con sólido, λ_Si = −ΔfG_Si(s) = 0)
λ_Cl (J/mol)      1.326422E+05   maestra 1.326422E+05
λ_H  (J/mol)        696.537679   maestra 696.537679

b) D_s = ΔfG_Si(s) + λ_Si = λ_Si del gas solo, SiCl4 + R H2 (J/mol)
    R    λ_Si/RT    D_s (J/mol)     maestra   decisión
    1     1.4424     1.5590E+04    1.56E+04   D_s > 0: Si(s) no se forma
   10    -0.1492    -1.6128E+03   -1.61E+03   D_s < 0: Si(s) sí se forma

c) Presiones parciales del gas solo, SiCl4:H2 = 1:1 (R = 1)
   p_i = P°·exp[−(ΔfG_i + Σ a_ij·λ_j)/RT], con los λ del gas solo:
   λ_Si = 15589.736, λ_Cl = 121696.252, λ_H = 4941.361 J/mol
especie          ΔfG_i    Σ a_ij·λ_j     ΔfG_i + Σ   p_i (bar)  y_i·P (bar)
SiCl2          -216012    258982.240     42970.240    0.018766     0.018766
SiCl4          -492536    502374.744      9838.744    0.402402     0.402402
SiCl3H         -356537    385619.853     29082.853    0.067826     0.067826
SiCl2H2        -199368    268864.962     69496.962    0.001612     0.001612
SiClH3          -28482    152110.072    123628.072    0.000011     0.000011
SiH4            151897     35355.181    187252.181    2.99E-08     2.99E-08
H2                   0      9882.723      9882.723    0.400768     0.400768
HCl            -102644    126637.613     23993.613    0.108615     0.108615
Σ p_i = 1.000000 bar
maestra: p_SiCl4 ≈ 0.40240 bar, con ΔfG + λ_Si + 4·λ_Cl = 9838.744 J/mol
aquí:    p_SiCl4 = 0.40240 bar, con ΔfG + λ_Si + 4·λ_Cl = 9838.744 J/mol
```

GAMS (`s28_si_lagrange.gms`, IPOPT): la sección 4 es igual a la de Python línea por línea,
salvo el último dígito de un renglón de la tabla c):

```text
Python: SiClH3          -28482    152110.072    123628.072    0.000011     0.000011
GAMS:   SiClH3          -28482    152110.071    123628.071    0.000011     0.000011
```

**Validación.** Coincide con la diapositiva en todas las cifras que da la maestra: los 8
moles de gas, n gas y n Si(s) a 6 decimales en los dos casos 1:10, λ_Cl a 7 cifras, λ_H a
6 decimales, D_s con R = 1 y R = 10 (signo y 3 cifras), p_SiCl4 = 0.40240 bar y
ΔfG + λ_Si + 4·λ_Cl = 9838.744 J/mol. Estos valores quedaron en el caso `y` de
`tests/tests.py`. Línea de estado de GAMS (la misma de antes; la sección nueva no agrega solves):

```text
Estado: 80 de 83 solves salieron bien.
  No salió bien: NLP, SiCl4, R = 125 (model status 5); el reintento desde el gas del R anterior sí salió bien.
  No salió bien: NLP, SiCl3H, R = 75 (model status 5); el reintento desde el gas del R anterior sí salió bien.
  No salió bien: NLP, SiCl3H, R = 125 (model status 7); el reintento desde el gas del R anterior sí salió bien.
```

## Ejercicio 1 — Reacciones independientes con dos conjuntos de componentes

Especies: CH4, CO, CO2, H2O, H2, NH3, N2, O2, NO, NO2, N2O, HCN; elementos C, H, O, N.
Solo estequiometría. La salida completa del script trae además Aᵀ, cada operación de
renglón hasta [I | Z] y [−I | −Z] de los dos incisos.

```text
2. Rango y reacciones independientes
------------------------------------
N = 12 especies, rango(A) = rango(Aᵀ) = 4
r = N − rango = 12 − 4 = 8
r no depende de las componentes: es el mismo en los incisos a) y b).
```

a) Componentes CO, H2, N2, O2. ν completa, ya en enteros mínimos, y reacciones:

```text
     Ra1 Ra2 Ra3 Ra4 Ra5 Ra6 Ra7 Ra8
CO    -2  -2   0   0   0   0   0  -2
H2    -4   0  -2  -3   0   0   0  -1
N2     0   0   0  -1  -1  -1  -2  -1
O2     1  -1  -1   0  -1  -2  -1   1
CH4    2   0   0   0   0   0   0   0
CO2    0   2   0   0   0   0   0   0
H2O    0   0   2   0   0   0   0   0
NH3    0   0   0   2   0   0   0   0
NO     0   0   0   0   2   0   0   0
NO2    0   0   0   0   0   2   0   0
N2O    0   0   0   0   0   0   2   0
HCN    0   0   0   0   0   0   0   2

Ra1: 2 CO + 4 H2 -> 2 CH4 + O2
Ra2: 2 CO + O2 -> 2 CO2
Ra3: 2 H2 + O2 -> 2 H2O
Ra4: 3 H2 + N2 -> 2 NH3
Ra5: N2 + O2 -> 2 NO
Ra6: N2 + 2 O2 -> 2 NO2
Ra7: 2 N2 + O2 -> 2 N2O
Ra8: 2 CO + H2 + N2 -> O2 + 2 HCN

Aᵀν = 0: SÍ — cada reacción conserva C, H, O y N
```

b) Componentes CH4, CO2, NH3, H2O. ν completa, ya en enteros mínimos, y reacciones:

```text
     Rb1 Rb2 Rb3 Rb4 Rb5 Rb6 Rb7 Rb8
CH4   -1  -1   3   1   5   7   1  -1
CO2   -3   1  -3  -1  -5  -7  -1  -3
NH3    0   0  -8   0  -8  -8  -2  -4
H2O    2  -2   6  -2   2  -2   1   6
CO     4   0   0   0   0   0   0   0
H2     0   4   0   0   0   0   0   0
N2     0   0   4   0   0   0   0   0
O2     0   0   0   2   0   0   0   0
NO     0   0   0   0   8   0   0   0
NO2    0   0   0   0   0   8   0   0
N2O    0   0   0   0   0   0   1   0
HCN    0   0   0   0   0   0   0   4

Rb1: CH4 + 3 CO2 -> 4 CO + 2 H2O
Rb2: CH4 + 2 H2O -> CO2 + 4 H2
Rb3: 3 CO2 + 8 NH3 -> 3 CH4 + 6 H2O + 4 N2
Rb4: CO2 + 2 H2O -> CH4 + 2 O2
Rb5: 5 CO2 + 8 NH3 -> 5 CH4 + 2 H2O + 8 NO
Rb6: 7 CO2 + 2 H2O + 8 NH3 -> 7 CH4 + 8 NO2
Rb7: CO2 + 2 NH3 -> CH4 + H2O + N2O
Rb8: CH4 + 3 CO2 + 4 NH3 -> 6 H2O + 4 HCN

Aᵀν = 0: SÍ — cada reacción conserva C, H, O y N
```

```text
8. Comparación de los dos conjuntos de reacciones
-------------------------------------------------
Número de reacciones: a) 8, b) 8, r = N − rango = 8  ->  el mismo
rango(a) = 8, rango(b) = 8, rango(a ∪ b) = 8
Generan el mismo espacio de reacciones (rango(a) = rango(b) = rango(a ∪ b)): SÍ
  (core.independencia.generan_mismo_espacio: SÍ)

Cada reacción de b) como combinación lineal de las de a)
(coeficiente de Ra_j = ν de la no componente j en la reacción de b), entre su ν en Ra_j;
 se comprobó especie por especie, con fracciones exactas):
Rb1: CH4 + 3 CO2 -> 4 CO + 2 H2O
     = −(1/2)·Ra1 − (3/2)·Ra2 + Ra3
Rb2: CH4 + 2 H2O -> CO2 + 4 H2
     = −(1/2)·Ra1 + (1/2)·Ra2 − Ra3
Rb3: 3 CO2 + 8 NH3 -> 3 CH4 + 6 H2O + 4 N2
     = (3/2)·Ra1 − (3/2)·Ra2 + 3·Ra3 − 4·Ra4
Rb4: CO2 + 2 H2O -> CH4 + 2 O2
     = (1/2)·Ra1 − (1/2)·Ra2 − Ra3
Rb5: 5 CO2 + 8 NH3 -> 5 CH4 + 2 H2O + 8 NO
     = (5/2)·Ra1 − (5/2)·Ra2 + Ra3 − 4·Ra4 + 4·Ra5
Rb6: 7 CO2 + 2 H2O + 8 NH3 -> 7 CH4 + 8 NO2
     = (7/2)·Ra1 − (7/2)·Ra2 − Ra3 − 4·Ra4 + 4·Ra6
Rb7: CO2 + 2 NH3 -> CH4 + H2O + N2O
     = (1/2)·Ra1 − (1/2)·Ra2 + (1/2)·Ra3 − Ra4 + (1/2)·Ra7
Rb8: CH4 + 3 CO2 + 4 NH3 -> 6 H2O + 4 HCN
     = −(1/2)·Ra1 − (3/2)·Ra2 + 3·Ra3 − 2·Ra4 + 2·Ra8

9. Diferencias entre los dos conjuntos
--------------------------------------
Lo que NO cambia:
  * El número de reacciones independientes: r = N − rango(A) = 12 − 4 = 8 en los dos
    incisos. Depende solo de las especies y de los elementos.
  * El espacio de reacciones: rango(a) = rango(b) = rango(a ∪ b) = 8, y cada reacción
    de b) es combinación lineal exacta de las de a). Son dos bases del mismo espacio.
  * Aᵀν = 0 en los dos: todas las reacciones conservan C, H, O y N.
Lo que SÍ cambia:
  * Las reacciones. Cada columna de ν forma UNA especie no componente a partir de las
    componentes elegidas, así que al cambiar las componentes cambian las 8 reacciones.
  * a) Con CO, H2, N2 y O2 las no componentes son CH4, CO2, H2O, NH3, NO, NO2, N2O, HCN:
    son reacciones de formación a partir de H2, N2 y O2, con CO como única fuente de C.
  * b) Con CH4, CO2, NH3 y H2O las no componentes son CO, H2, N2, O2, NO, NO2, N2O, HCN:
    aquí CO, H2, N2 y O2 son los productos, y los coeficientes son más grandes porque
    cada componente trae dos elementos y hay que combinarlas para aislar uno.
  * Las constantes de equilibrio de cada reacción también cambian, pero no son
    independientes de las otras: con Rb = Σ c_j·Ra_j, K_b = Π K_a,j^c_j.
Consecuencia: los dos conjuntos describen la misma estequiometría, y un cálculo de
equilibrio con cualquiera de los dos daría la misma composición. La elección de las
componentes solo cambia la forma de escribir las reacciones; el único requisito es que
las componentes sean linealmente independientes (rango 4), que es lo que permite llegar
a [I | Z].
```

**Validación.** Aᵀν = 0 en los dos incisos, con aritmética exacta (fracciones); las 8
combinaciones lineales se comprueban especie por especie dentro del script.

## Ejercicio 2 — Reformado de CH4 con H2O y CO2 por minimización de Gibbs

Una fase gaseosa con CH4, CO2, CO, H2O, H2 y N2 (inerte) a 1000 K. Alimentación: 1 CH4,
1 H2O, 0.50 N2 y CO2 = 0.5, 1 y 2 mol; P = 1 y 100 bar.

Python (`core.gibbs.minimizar_gibbs`):

```text
Datos: ΔG°f a 1000 K (J/mol)
----------------------------
CH4        19492   JANAF C-067
CO2      -395886   JANAF C-095
CO       -200275   JANAF C-093
H2O      -192590   JANAF H-064
H2             0   JANAF referencia
N2             0   JANAF N-023

1. Coeficientes de fugacidad φ_i de especie pura (Pitzer) a 1000 K
------------------------------------------------------------------
SUPUESTO (pendiente de confirmar con la maestra): solución ideal de gases (Lewis-Randall): φ_i de la especie pura a (T, P) por Pitzer, dentro de ln(y_i·φ_i·P/P°).
ln φ = (Pr/Tr)·(B0 + ω·B1), B0 = 0.083 − 0.422/Tr^1.6, B1 = 0.139 − 0.172/Tr^4.2;
Z = 1 + (B0 + ω·B1)·Pr/Tr, Vr = Z·Tr/Pr; la correlación es válida si Vr ≥ 2.

P = 1 bar
especie    Tc (K)  Pc (bar)       ω       Tr       Pr        B0        B1        Z        Vr  Vr ≥ 2       φ_i
CH4        190.60     45.99   0.012   5.2466   0.0217   0.05325   0.13884  1.00023   241.346      sí   1.00023
CO2        304.20     73.83   0.224   3.2873   0.0135   0.02014   0.13784  1.00021   242.753      sí   1.00021
CO         132.90     34.99   0.048   7.5245   0.0286   0.06629   0.13896  1.00028   263.354      sí   1.00028
H2O        647.10    220.55   0.345   1.5454   0.0045  -0.12731   0.11136  0.99974   340.739      sí   0.99974
H2          33.19     13.13  -0.216  30.1296   0.0762   0.08118   0.13900  1.00013   395.652      sí   1.00013
N2         126.20     34.00   0.038   7.9239   0.0294   0.06762   0.13897  1.00027   269.487      sí   1.00027

P = 100 bar
especie    Tc (K)  Pc (bar)       ω       Tr       Pr        B0        B1        Z        Vr  Vr ≥ 2       φ_i
CH4        190.60     45.99   0.012   5.2466   2.1744   0.05325   0.13884  1.02276     2.468      sí   1.02302
CO2        304.20     73.83   0.224   3.2873   1.3545   0.02014   0.13784  1.02102     2.478      sí   1.02124
CO         132.90     34.99   0.048   7.5245   2.8580   0.06629   0.13896  1.02771     2.706      sí   1.02810
H2O        647.10    220.55   0.345   1.5454   0.4534  -0.12731   0.11136  0.97392     3.319      sí   0.97425
H2          33.19     13.13  -0.216  30.1296   7.6161   0.08118   0.13900  1.01293     4.007      sí   1.01302
N2         126.20     34.00   0.038   7.9239   2.9412   0.06762   0.13897  1.02706     2.767      sí   1.02743

2. Equilibrio por caso: CH4 1, H2O 1, N2 0.50 y CO2 variable (mol), a 1000 K
----------------------------------------------------------------------------
Caso 1: CO2 = 0.5 mol, P = 1 bar
especie   n0 (mol)    n_i (mol)         y_i       φ_i   n_i (φ = 1)  y_i (φ = 1)
CH4           1.00     0.084683    0.017531   1.00023      0.084650     0.017523
CO2           0.50     0.237109    0.049084   1.00021      0.237135     0.049089
CO            0.00     1.178207    0.243903   1.00028      1.178215     0.243902
H2O           1.00     0.347574    0.071952   0.99974      0.347515     0.071939
H2            0.00     2.483059    0.514023   1.00013      2.483185     0.514043
N2            0.50     0.500000    0.103506   1.00027      0.500000     0.103505
total         3.00     4.830633    1.000000                4.830700     1.000000
conversión de CH4           = 0.915317   (φ = 1: 0.915350)
mol H2 / mol CH4 alimentado = 2.483059   (φ = 1: 2.483185)
H2/CO                       = 2.107489   (φ = 1: 2.107582)

Caso 2: CO2 = 1 mol, P = 1 bar
especie   n0 (mol)    n_i (mol)         y_i       φ_i   n_i (φ = 1)  y_i (φ = 1)
CH4           1.00     0.045112    0.008339   1.00023      0.045092     0.008335
CO2           1.00     0.492664    0.091069   1.00021      0.492720     0.091079
CO            0.00     1.462223    0.270293   1.00028      1.462188     0.270284
H2O           1.00     0.552448    0.102120   0.99974      0.552372     0.102106
H2            0.00     2.357328    0.435753   1.00013      2.357444     0.435772
N2            0.50     0.500000    0.092425   1.00027      0.500000     0.092425
total         3.50     5.409775    1.000000                5.409816     1.000000
conversión de CH4           = 0.954888   (φ = 1: 0.954908)
mol H2 / mol CH4 alimentado = 2.357328   (φ = 1: 2.357444)
H2/CO                       = 1.612153   (φ = 1: 1.612271)

Caso 3: CO2 = 2 mol, P = 1 bar
especie   n0 (mol)    n_i (mol)         y_i       φ_i   n_i (φ = 1)  y_i (φ = 1)
CH4           1.00     0.017153    0.002653   1.00023      0.017145     0.002652
CO2           2.00     1.132025    0.175082   1.00021      1.132126     0.175097
CO            0.00     1.850822    0.286253   1.00028      1.850729     0.286238
H2O           1.00     0.885129    0.136896   0.99974      0.885019     0.136879
H2            0.00     2.080565    0.321785   1.00013      2.080690     0.321804
N2            0.50     0.500000    0.077331   1.00027      0.500000     0.077331
total         4.50     6.465694    1.000000                6.465709     1.000000
conversión de CH4           = 0.982847   (φ = 1: 0.982855)
mol H2 / mol CH4 alimentado = 2.080565   (φ = 1: 2.080690)
H2/CO                       = 1.124130   (φ = 1: 1.124254)

Caso 4: CO2 = 0.5 mol, P = 100 bar
especie   n0 (mol)    n_i (mol)         y_i       φ_i   n_i (φ = 1)  y_i (φ = 1)
CH4           1.00     0.835586    0.251015   1.02302      0.833054     0.249874
CO2           0.50     0.476896    0.143262   1.02124      0.479409     0.143799
CO            0.00     0.187518    0.056331   1.02810      0.187538     0.056252
H2O           1.00     0.858690    0.257956   0.97425      0.853645     0.256050
H2            0.00     0.470137    0.141232   1.01302      0.480248     0.144050
N2            0.50     0.500000    0.150203   1.02743      0.500000     0.149975
total         3.00     3.328827    1.000000                3.333893     1.000000
conversión de CH4           = 0.164414   (φ = 1: 0.166946)
mol H2 / mol CH4 alimentado = 0.470137   (φ = 1: 0.480248)
H2/CO                       = 2.507160   (φ = 1: 2.560811)

Caso 5: CO2 = 1 mol, P = 100 bar
especie   n0 (mol)    n_i (mol)         y_i       φ_i   n_i (φ = 1)  y_i (φ = 1)
CH4           1.00     0.811108    0.209168   1.02302      0.808761     0.208310
CO2           1.00     0.882424    0.227559   1.02124      0.885282     0.228020
CO            0.00     0.306468    0.079032   1.02810      0.305957     0.078805
H2O           1.00     0.928683    0.239488   0.97425      0.923479     0.237858
H2            0.00     0.449101    0.115814   1.01302      0.459000     0.118223
N2            0.50     0.500000    0.128940   1.02743      0.500000     0.128784
total         3.50     3.877785    1.000000                3.882478     1.000000
conversión de CH4           = 0.188892   (φ = 1: 0.191239)
mol H2 / mol CH4 alimentado = 0.449101   (φ = 1: 0.459000)
H2/CO                       = 1.465410   (φ = 1: 1.500209)

Caso 6: CO2 = 2 mol, P = 100 bar
especie   n0 (mol)    n_i (mol)         y_i       φ_i   n_i (φ = 1)  y_i (φ = 1)
CH4           1.00     0.755130    0.151336   1.02302      0.753000     0.150781
CO2           2.00     1.714155    0.343536   1.02124      1.717740     0.343961
CO            0.00     0.530715    0.106361   1.02810      0.529261     0.105979
H2O           1.00     1.040974    0.208623   0.97425      1.035260     0.207301
H2            0.00     0.448766    0.089938   1.01302      0.458741     0.091858
N2            0.50     0.500000    0.100206   1.02743      0.500000     0.100120
total         4.50     4.989740    1.000000                4.994001     1.000000
conversión de CH4           = 0.244870   (φ = 1: 0.247000)
mol H2 / mol CH4 alimentado = 0.448766   (φ = 1: 0.458741)
H2/CO                       = 0.845588   (φ = 1: 0.866759)

3. Resumen de los 6 casos
-------------------------
CO2 (mol)  P (bar)        φ     X_CH4  H2/CH4 alim.     H2/CO    n total
      0.5        1   Pitzer   0.91532       2.48306   2.10749    4.83063
      0.5        1        1   0.91535       2.48319   2.10758    4.83070
        1        1   Pitzer   0.95489       2.35733   1.61215    5.40978
        1        1        1   0.95491       2.35744   1.61227    5.40982
        2        1   Pitzer   0.98285       2.08057   1.12413    6.46569
        2        1        1   0.98285       2.08069   1.12425    6.46571
      0.5      100   Pitzer   0.16441       0.47014   2.50716    3.32883
      0.5      100        1   0.16695       0.48025   2.56081    3.33389
        1      100   Pitzer   0.18889       0.44910   1.46541    3.87778
        1      100        1   0.19124       0.45900   1.50021    3.88248
        2      100   Pitzer   0.24487       0.44877   0.84559    4.98974
        2      100        1   0.24700       0.45874   0.86676    4.99400

4. Validación (validar_gibbs)
-----------------------------
El punto 7 (a_C) es n/a: el enunciado considera solo estas especies y una fase gaseosa.
  CO2 = 0.5 mol, P = 1 bar, φ Pitzer    6 PASS 0 WARN 0 FAIL
  CO2 = 0.5 mol, P = 1 bar, φ = 1       6 PASS 0 WARN 0 FAIL
  CO2 = 1 mol, P = 1 bar, φ Pitzer      6 PASS 0 WARN 0 FAIL
  CO2 = 1 mol, P = 1 bar, φ = 1         6 PASS 0 WARN 0 FAIL
  CO2 = 2 mol, P = 1 bar, φ Pitzer      6 PASS 0 WARN 0 FAIL
  CO2 = 2 mol, P = 1 bar, φ = 1         6 PASS 0 WARN 0 FAIL
  CO2 = 0.5 mol, P = 100 bar, φ Pitzer  6 PASS 0 WARN 0 FAIL
  CO2 = 0.5 mol, P = 100 bar, φ = 1     6 PASS 0 WARN 0 FAIL
  CO2 = 1 mol, P = 100 bar, φ Pitzer    6 PASS 0 WARN 0 FAIL
  CO2 = 1 mol, P = 100 bar, φ = 1       6 PASS 0 WARN 0 FAIL
  CO2 = 2 mol, P = 100 bar, φ Pitzer    6 PASS 0 WARN 0 FAIL
  CO2 = 2 mol, P = 100 bar, φ = 1       6 PASS 0 WARN 0 FAIL
```

GAMS (`s29_ej2_reformado_co2_gibbs.gms`, NLP y después CNS, IPOPT; φ calculado en el mismo
`.gms`). Las secciones 1, 2 y 3 de su reporte son iguales a las de Python en todas las
cifras impresas; aquí van su resumen y su cierre:

```text
3. Resumen de los 6 casos
-------------------------
CO2 (mol)  P (bar)        φ     X_CH4  H2/CH4 alim.     H2/CO    n total
      0.5        1   Pitzer   0.91532       2.48306   2.10749    4.83063
      0.5        1        1   0.91535       2.48319   2.10758    4.83070
        1        1   Pitzer   0.95489       2.35733   1.61215    5.40978
        1        1        1   0.95491       2.35744   1.61227    5.40982
        2        1   Pitzer   0.98285       2.08057   1.12413    6.46569
        2        1        1   0.98285       2.08069   1.12425    6.46571
      0.5      100   Pitzer   0.16441       0.47014   2.50716    3.32883
      0.5      100        1   0.16695       0.48025   2.56081    3.33389
        1      100   Pitzer   0.18889       0.44910   1.46541    3.87778
        1      100        1   0.19124       0.45900   1.50021    3.88248
        2      100   Pitzer   0.24487       0.44877   0.84559    4.98974
        2      100        1   0.24700       0.45874   0.86676    4.99400

4. Comprobación y estado de los solves
--------------------------------------
Balance de átomos, máx |entra − sale| en los 12 escenarios = 1.78E-15 mol
Condiciones de Lagrange, máx |residuo| en los 12 escenarios = 7.11E-15
Estado: 24 de 24 solves salieron bien.
```

**Validación.** `validar_gibbs`: 6 PASS, 0 WARN, 0 FAIL en las 12 corridas (balance de
átomos, n_i > 0, condiciones de Lagrange, K de las 2 reacciones independientes con φ,
20 arranques al azar y G que baja); el punto 7 queda n/a con la nota del enunciado.
GAMS: 24 de 24 solves bien.

## Ejercicio 3 — Hematita + H2: multiplicadores de Lagrange con sólidos puros

Gas ideal H2 + H2O y sólidos puros candidatos Fe, FeO, Fe3O4 y Fe2O3, a 1000 K y 1 bar.
Se resuelve dentro del ejercicio, sin tocar `core/`.

Python:

```text
Datos: ΔG°f a 1000 K (J/mol), P = 1 bar
---------------------------------------
H2                 0   JANAF referencia
H2O          -192590   JANAF H-064
Fe(s)              0   JANAF Fe-003
FeO(s)       -206955   JANAF Fe-018
Fe3O4(s)     -792602   JANAF Fe-032
Fe2O3(s)     -561866   JANAF Fe-030
R = 8.314 J/(mol·K), RT = 8314.0 J/mol. FeO(s) es FeO(cr), Fe-018; no la wustita Fe0.947O (Fe-001).
Casos: A) 1 Fe2O3 + 10 H2; B) 1 Fe2O3 + 12 H2 + 0.50 H2O; C) 1 Fe2O3 + 6 H2 + 0.50 H2O

1. Supuesto Fe + FeO: ecuaciones de Lagrange
--------------------------------------------
  H2 : ln y_H2 + 2·λ_H/RT = 0
  H2O: ΔG°_H2O/RT + ln y_H2O + 2·λ_H/RT + λ_O/RT = 0
  FeO: ΔG°_FeO + λ_Fe + λ_O = 0
  Fe : λ_Fe = 0
  y_H2 + y_H2O = 1
Con dos sólidos, λ y y_i no dependen de la alimentación: son los mismos en A, B y C.
                 J/mol        λ/RT
λ_Fe             0.000    0.000000
λ_O         206955.000   24.892350
λ_H            679.839    0.081770
y_H2O/y_H2 = exp[−(ΔG°_H2O + λ_O)/RT] = 0.177673
y_H2 = 0.849132, y_H2O = 0.150868

2. Supuesto Fe + FeO: moles con los balances de H, O y Fe, factibilidad y metalización
--------------------------------------------------------------------------------------
H: 2·n_H2 + 2·n_H2O = b_H;  O: n_H2O + n_FeO = b_O;  Fe: n_Fe + n_FeO = b_Fe
M = 100·n_Fe / b_Fe (b_Fe = mol de átomos de Fe alimentados)
caso     b_H   b_O  b_Fe       n_H2     n_H2O     n_FeO      n_Fe    M (%)   factibilidad (todo n ≥ 0)
A         20     3     2   8.491319  1.508681  1.491319  0.508681   25.434   factible
B         25   3.5     2  10.614149  1.885851  1.614149  0.385851   19.293   factible
C         13   3.5     2   5.519357  0.980643  2.519357 -0.519357        —   NO factible: n_Fe = -0.5194 < 0

3. D_s = ΔG°_s + Σ a_sj·λ_j con los λ del supuesto Fe + FeO (J/mol)
-------------------------------------------------------------------
Lectura de la diapositiva: D > 0 ausencia estable, D < 0 aparece, D = 0 coexistencia.
hematita  Fe2O3  D = -561866 + 2·λ_Fe + 3·λ_O = 58999.000   D > 0: ausencia estable
magnetita Fe3O4  D = -792602 + 3·λ_Fe + 4·λ_O = 35218.000   D > 0: ausencia estable
Son los mismos en A, B y C, porque solo dependen de los λ.

4. Conjunto real de sólidos: conjuntos de 1 y 2 sólidos con n ≥ 0 y D ≥ 0 en los ausentes
-----------------------------------------------------------------------------------------
Caso A: 1 Fe2O3 + 10 H2
El supuesto Fe + FeO es factible (todo n ≥ 0) y D ≥ 0 en hematita y magnetita: es el equilibrio.
conjunto             n_H2    n_H2O      n_Fe     n_FeO   n_Fe3O4   n_Fe2O3    mín D ausentes (J/mol)   cumple
Fe                 7.0000   3.0000    2.0000         —         —         —               -7321 (FeO)   NO: D_FeO = -7321 < 0
FeO                9.0000   1.0000         —    2.0000         —         —                -3903 (Fe)   NO: D_Fe = -3903 < 0
Fe3O4              9.6667   0.3333         —         —    0.6667         —               -29914 (Fe)   NO: D_Fe = -29914 < 0
Fe2O3             10.0000   0.0000         —         —         —    1.0000                         —   NO: n_H2O = 0.0000 ≤ 0
Fe + FeO           8.4913   1.5087    0.5087    1.4913         —         —             35218 (Fe3O4)   SÍ: n ≥ 0 y D ≥ 0
Fe + Fe3O4         6.6124   3.3876    2.2907         —   -0.0969         —               -8804 (FeO)   NO: n_Fe3O4 = -0.0969 < 0
Fe + Fe2O3         3.4578   6.5422    4.3615         —         —   -1.1807            -43447 (Fe3O4)   NO: n_Fe2O3 = -1.1807 < 0
FeO + Fe3O4        0.7529   9.2471         —   26.7414   -8.2471         —             23781 (Fe2O3)   NO: n_Fe3O4 = -8.2471 < 0
FeO + Fe2O3        0.0464   9.9536         —   19.9072         —   -8.9536            -23781 (Fe3O4)   NO: n_Fe2O3 = -8.9536 < 0
Fe3O4 + Fe2O3      0.0002   9.9998         —         —   19.9997  -28.9995               23781 (FeO)   NO: n_Fe2O3 = -28.9995 < 0
Conjunto real: Fe + FeO. Equilibrio completo:
  λ_Fe = 0.000 J/mol (λ/RT = 0.000000),  λ_O = 206955.000 J/mol (λ/RT = 24.892350),  λ_H = 679.839 J/mol (λ/RT = 0.081770)
  gas:     n_H2 = 8.491319 mol (y = 0.849132),  n_H2O = 1.508681 mol (y = 0.150868)
  sólidos: n_Fe = 0.508681,  n_FeO = 1.491319,  n_Fe3O4 = 0.000000,  n_Fe2O3 = 0.000000 mol
  metalización M = 100·0.508681/2 = 25.434 %
  D_s (J/mol): Fe 0.000 (presente);  FeO 0.000 (presente);  Fe3O4 35218.000 (D > 0: ausencia estable);  Fe2O3 58999.000 (D > 0: ausencia estable)

Caso B: 1 Fe2O3 + 12 H2 + 0.50 H2O
El supuesto Fe + FeO es factible (todo n ≥ 0) y D ≥ 0 en hematita y magnetita: es el equilibrio.
conjunto             n_H2    n_H2O      n_Fe     n_FeO   n_Fe3O4   n_Fe2O3    mín D ausentes (J/mol)   cumple
Fe                 9.0000   3.5000    2.0000         —         —         —               -6513 (FeO)   NO: D_FeO = -6513 < 0
FeO               11.0000   1.5000         —    2.0000         —         —                -2200 (Fe)   NO: D_Fe = -2200 < 0
Fe3O4             11.6667   0.8333         —         —    0.6667         —               -21841 (Fe)   NO: D_Fe = -21841 < 0
Fe2O3             12.0000   0.5000         —         —         —    1.0000            -59309 (Fe3O4)   NO: D_Fe3O4 = -59309 < 0
Fe + FeO          10.6141   1.8859    0.3859    1.6141         —         —             35218 (Fe3O4)   SÍ: n ≥ 0 y D ≥ 0
Fe + Fe3O4         8.2655   4.2345    2.5509         —   -0.1836         —               -8804 (FeO)   NO: n_Fe3O4 = -0.1836 < 0
Fe + Fe2O3         4.3223   8.1777    5.1185         —         —   -1.5592            -43447 (Fe3O4)   NO: n_Fe2O3 = -1.5592 < 0
FeO + Fe3O4        0.9411  11.5589         —   32.1767  -10.0589         —             23781 (Fe2O3)   NO: n_Fe3O4 = -10.0589 < 0
FeO + Fe2O3        0.0580  12.4420         —   23.8840         —  -10.9420            -23781 (Fe3O4)   NO: n_Fe2O3 = -10.9420 < 0
Fe3O4 + Fe2O3      0.0002  12.4998         —         —   23.9996  -34.9994               23781 (FeO)   NO: n_Fe2O3 = -34.9994 < 0
Conjunto real: Fe + FeO. Equilibrio completo:
  λ_Fe = 0.000 J/mol (λ/RT = 0.000000),  λ_O = 206955.000 J/mol (λ/RT = 24.892350),  λ_H = 679.839 J/mol (λ/RT = 0.081770)
  gas:     n_H2 = 10.614149 mol (y = 0.849132),  n_H2O = 1.885851 mol (y = 0.150868)
  sólidos: n_Fe = 0.385851,  n_FeO = 1.614149,  n_Fe3O4 = 0.000000,  n_Fe2O3 = 0.000000 mol
  metalización M = 100·0.385851/2 = 19.293 %
  D_s (J/mol): Fe 0.000 (presente);  FeO 0.000 (presente);  Fe3O4 35218.000 (D > 0: ausencia estable);  Fe2O3 58999.000 (D > 0: ausencia estable)

Caso C: 1 Fe2O3 + 6 H2 + 0.50 H2O
El supuesto Fe + FeO NO es factible: n_Fe = -0.5194 < 0. Se busca el conjunto real.
conjunto             n_H2    n_H2O      n_Fe     n_FeO   n_Fe3O4   n_Fe2O3    mín D ausentes (J/mol)   cumple
Fe                 3.0000   3.5000    2.0000         —         —         —            -27368 (Fe3O4)   NO: D_Fe3O4 = -27368 < 0
FeO                5.0000   1.5000         —    2.0000         —         —                 4355 (Fe)   SÍ: n ≥ 0 y D ≥ 0
Fe3O4              5.6667   0.8333         —         —    0.6667         —               -13836 (Fe)   NO: D_Fe = -13836 < 0
Fe2O3              6.0000   0.5000         —         —         —    1.0000            -56428 (Fe3O4)   NO: D_Fe3O4 = -56428 < 0
Fe + FeO           5.5194   0.9806   -0.5194    2.5194         —         —             35218 (Fe3O4)   NO: n_Fe = -0.5194 < 0
Fe + Fe3O4         4.2980   2.2020    1.0265         —    0.3245         —               -8804 (FeO)   NO: D_FeO = -8804 < 0
Fe + Fe2O3         2.2476   4.2524    2.5016         —         —   -0.2508            -43447 (Fe3O4)   NO: n_Fe2O3 = -0.2508 < 0
FeO + Fe3O4        0.4894   6.0106         —   15.5319   -4.5106         —             23781 (Fe2O3)   NO: n_Fe3O4 = -4.5106 < 0
FeO + Fe2O3        0.0302   6.4698         —   11.9397         —   -4.9698            -23781 (Fe3O4)   NO: n_Fe2O3 = -4.9698 < 0
Fe3O4 + Fe2O3      0.0001   6.4999         —         —   11.9998  -16.9997               23781 (FeO)   NO: n_Fe2O3 = -16.9997 < 0
Conjunto real: FeO. Equilibrio completo:
  λ_Fe = 4355.170 J/mol (λ/RT = 0.523836),  λ_O = 202599.830 J/mol (λ/RT = 24.368515),  λ_H = 1090.648 J/mol (λ/RT = 0.131182)
  gas:     n_H2 = 5.000000 mol (y = 0.769231),  n_H2O = 1.500000 mol (y = 0.230769)
  sólidos: n_Fe = 0.000000,  n_FeO = 2.000000,  n_Fe3O4 = 0.000000,  n_Fe2O3 = 0.000000 mol
  metalización M = 100·0.000000/2 = 0.000 %
  D_s (J/mol): Fe 4355.170 (D > 0: ausencia estable);  FeO 0.000 (presente);  Fe3O4 30862.830 (D > 0: ausencia estable);  Fe2O3 54643.830 (D > 0: ausencia estable)

5. Verificación independiente: minimización directa de G (SLSQP), 4 sólidos como variables ≥ 0
----------------------------------------------------------------------------------------------
Caso A: 1 Fe2O3 + 10 H2
especie     Lagrange (mol)   min G (mol)       |Δn|
H2                8.491319      8.491319    8.7E-08
H2O               1.508681      1.508681    8.7E-08
Fe(s)             0.508681      0.508681    8.7E-08
FeO(s)            1.491319      1.491319    8.7E-08
Fe3O4(s)          0.000000      0.000000    4.8E-15
Fe2O3(s)          0.000000      0.000000    1.0E-15
G/RT: Lagrange = -76.312458322, min G = -76.312458322; 10 de 10 arranques llegan a ese mínimo
sólidos presentes en min G: Fe + FeO (el mismo conjunto)
balance de átomos (min G): máx |entra − sale| = 2.9E-14 mol
ecuaciones de Lagrange: máx |residuo| = 0.0E+00 (paso 4) y 1.7E-08 (composición de min G, λ por mínimos cuadrados)
λ de min G contra el paso 4 (J/mol): máx |Δλ| = 2.8E-04
D_s de los ausentes con los λ de min G (J/mol): Fe3O4 35218.001;  Fe2O3 58999.001

Caso B: 1 Fe2O3 + 12 H2 + 0.50 H2O
especie     Lagrange (mol)   min G (mol)       |Δn|
H2               10.614149     10.614149    5.6E-11
H2O               1.885851      1.885851    5.6E-11
Fe(s)             0.385851      0.385851    5.6E-11
FeO(s)            1.614149      1.614149    5.6E-11
Fe3O4(s)          0.000000      0.000000    5.8E-15
Fe2O3(s)          0.000000      0.000000    0.0E+00
G/RT: Lagrange = -89.167485340, min G = -89.167485340; 10 de 10 arranques llegan a ese mínimo
sólidos presentes en min G: Fe + FeO (el mismo conjunto)
balance de átomos (min G): máx |entra − sale| = 3.4E-14 mol
ecuaciones de Lagrange: máx |residuo| = 0.0E+00 (paso 4) y 8.7E-12 (composición de min G, λ por mínimos cuadrados)
λ de min G contra el paso 4 (J/mol): máx |Δλ| = 1.4E-07
D_s de los ausentes con los λ de min G (J/mol): Fe3O4 35218.000;  Fe2O3 58999.000

Caso C: 1 Fe2O3 + 6 H2 + 0.50 H2O
especie     Lagrange (mol)   min G (mol)       |Δn|
H2                5.000000      5.000000    9.8E-15
H2O               1.500000      1.500000    1.0E-14
Fe(s)             0.000000      0.000000    7.8E-15
FeO(s)            2.000000      2.000000    3.0E-14
Fe3O4(s)          0.000000      0.000000    1.1E-15
Fe2O3(s)          0.000000      0.000000    2.7E-14
G/RT: Lagrange = -88.042840036, min G = -88.042840036; 10 de 10 arranques llegan a ese mínimo
sólidos presentes en min G: FeO (el mismo conjunto)
balance de átomos (min G): máx |entra − sale| = 4.7E-14 mol
ecuaciones de Lagrange: máx |residuo| = 3.6E-15 (paso 4) y 1.8E-14 (composición de min G, λ por mínimos cuadrados)
λ de min G contra el paso 4 (J/mol): máx |Δλ| = 2.0E-10
D_s de los ausentes con los λ de min G (J/mol): Fe 4355.170;  Fe3O4 30862.830;  Fe2O3 54643.830

6. Resumen
----------
caso  alimentación                sólidos           y_H2     y_H2O      n_Fe     n_FeO   n_Fe3O4   n_Fe2O3    M (%)
A     1 Fe2O3 + 10 H2             Fe + FeO      0.849132  0.150868  0.508681  1.491319  0.000000  0.000000   25.434
B     1 Fe2O3 + 12 H2 + 0.50 H2O  Fe + FeO      0.849132  0.150868  0.385851  1.614149  0.000000  0.000000   19.293
C     1 Fe2O3 + 6 H2 + 0.50 H2O   FeO           0.769231  0.230769  0.000000  2.000000  0.000000  0.000000    0.000
```

GAMS (`s29_ej3_hematita_lagrange.gms`, IPOPT): (i) CNS con las ecuaciones de Lagrange y los
balances para Fe + FeO, con n_Fe y n_FeO libres; (ii) NLP que minimiza G con los 4 sólidos
como variables positivas y el gas en ln n, y después CNS de Lagrange con el conjunto que
encuentra. Sus secciones 2, 3 y 6 son iguales a las de Python en todas las cifras impresas.

```text
2. Supuesto Fe + FeO: moles con los balances de H, O y Fe, factibilidad y metalización
--------------------------------------------------------------------------------------
H: 2·n_H2 + 2·n_H2O = b_H;  O: n_H2O + n_FeO = b_O;  Fe: n_Fe + n_FeO = b_Fe
M = 100·n_Fe / b_Fe (b_Fe = mol de átomos de Fe alimentados)
caso     b_H   b_O  b_Fe       n_H2     n_H2O     n_FeO      n_Fe    M (%)   factibilidad (todo n ≥ 0)
A         20     3     2   8.491319  1.508681  1.491319  0.508681   25.434   factible
B         25   3.5     2  10.614149  1.885851  1.614149  0.385851   19.293   factible
C         13   3.5     2   5.519357  0.980643  2.519357 -0.519357        —   NO factible: n_Fe = -0.5194 < 0

4. Conjunto real de sólidos: NLP que minimiza G con los 4 sólidos ≥ 0, y CNS de Lagrange con ese conjunto
----------------------------------------------------------------------------------------------------
Caso A: 1 Fe2O3 + 10 H2
El supuesto Fe + FeO es factible (todo n ≥ 0) y D ≥ 0 en hematita y magnetita: es el equilibrio.
NLP (mol): n_H2 = 8.491319, n_H2O = 1.508681, n_Fe = 0.508681, n_FeO = 1.491319, n_Fe3O4 = -9.7E-11, n_Fe2O3 = -9.8E-11
Conjunto real: Fe + FeO. Equilibrio completo:
  λ_Fe = 0.000 J/mol (λ/RT = 0.000000),  λ_O = 206955.000 J/mol (λ/RT = 24.892350),  λ_H = 679.839 J/mol (λ/RT = 0.081770)
  gas:     n_H2 = 8.491319 mol (y = 0.849132),  n_H2O = 1.508681 mol (y = 0.150868)
  sólidos: n_Fe = 0.508681,  n_FeO = 1.491319,  n_Fe3O4 = 0.000000,  n_Fe2O3 = 0.000000 mol
  metalización M = 100·0.508681/2 = 25.434 %
  D_s (J/mol): Fe 0.000 (presente);  FeO 0.000 (presente);  Fe3O4 35218.000 (D > 0: ausencia estable);  Fe2O3 58999.000 (D > 0: ausencia estable)

Caso B: 1 Fe2O3 + 12 H2 + 0.50 H2O
El supuesto Fe + FeO es factible (todo n ≥ 0) y D ≥ 0 en hematita y magnetita: es el equilibrio.
NLP (mol): n_H2 = 10.614149, n_H2O = 1.885851, n_Fe = 0.385851, n_FeO = 1.614149, n_Fe3O4 = -9.7E-11, n_Fe2O3 = -9.8E-11
Conjunto real: Fe + FeO. Equilibrio completo:
  λ_Fe = 0.000 J/mol (λ/RT = 0.000000),  λ_O = 206955.000 J/mol (λ/RT = 24.892350),  λ_H = 679.839 J/mol (λ/RT = 0.081770)
  gas:     n_H2 = 10.614149 mol (y = 0.849132),  n_H2O = 1.885851 mol (y = 0.150868)
  sólidos: n_Fe = 0.385851,  n_FeO = 1.614149,  n_Fe3O4 = 0.000000,  n_Fe2O3 = 0.000000 mol
  metalización M = 100·0.385851/2 = 19.293 %
  D_s (J/mol): Fe 0.000 (presente);  FeO 0.000 (presente);  Fe3O4 35218.000 (D > 0: ausencia estable);  Fe2O3 58999.000 (D > 0: ausencia estable)

Caso C: 1 Fe2O3 + 6 H2 + 0.50 H2O
El supuesto Fe + FeO NO es factible: n_Fe = -0.5194 < 0. Se busca el conjunto real.
NLP (mol): n_H2 = 5.000000, n_H2O = 1.500000, n_Fe = -7.9E-11, n_FeO = 2.000000, n_Fe3O4 = -9.7E-11, n_Fe2O3 = -9.8E-11
Conjunto real: FeO. Equilibrio completo:
  λ_Fe = 4355.170 J/mol (λ/RT = 0.523836),  λ_O = 202599.830 J/mol (λ/RT = 24.368515),  λ_H = 1090.648 J/mol (λ/RT = 0.131182)
  gas:     n_H2 = 5.000000 mol (y = 0.769231),  n_H2O = 1.500000 mol (y = 0.230769)
  sólidos: n_Fe = 0.000000,  n_FeO = 2.000000,  n_Fe3O4 = 0.000000,  n_Fe2O3 = 0.000000 mol
  metalización M = 100·0.000000/2 = 0.000 %
  D_s (J/mol): Fe 4355.170 (D > 0: ausencia estable);  FeO 0.000 (presente);  Fe3O4 30862.830 (D > 0: ausencia estable);  Fe2O3 54643.830 (D > 0: ausencia estable)

5. Comprobación: NLP contra CNS, balance de átomos y residuos de Lagrange
-------------------------------------------------------------------------
caso    G/RT (NLP)      G/RT (CNS)   máx |Δn| NLP−CNS   balance máx |entra − sale|   Lagrange máx |residuo|   mín D ausentes (J/mol)
A    -76.312458323   -76.312458322            6.7E-10                      7.1E-15                  3.6E-16                35218.000
B    -89.167485341   -89.167485340            6.4E-10                      3.6E-15                  8.3E-17                35218.000
C    -88.042840037   -88.042840036            5.7E-10                      1.8E-15                  1.1E-16                 4355.170
```

```text
Estado: 9 de 9 solves salieron bien.
```

**Validación.** Caso A contra las notas de clase: λ_Fe = 0, λ_O = 206 955 y λ_H = 679.8 J/mol
(≈ 680); y_H2O = 0.1509 y y_H2 = 0.8491 (≈ 0.15 y 0.85); n_FeO = 1.4913 y n_Fe = 0.5087 mol
(≈ 1.5 y 0.5); M = 25.43 % (≈ 25 %); D_s de hematita = 58 999 y de magnetita = 35 218 J/mol.
Quedó en el caso `y` de `tests/tests.py`. Casos B y C: la minimización directa de G (SLSQP,
10 arranques) y el NLP de GAMS encuentran el mismo conjunto de sólidos y los mismos moles
que las ecuaciones de Lagrange.

## `tests/tests.py`

```text
RESULTADO: TODOS los tests PASS
```

515 comprobaciones en PASS y 0 en FAIL. El caso nuevo `y` tiene 47: los valores
de la diapositiva de la Parte 0 y el caso A del Ejercicio 3. La salida de los casos `a` a `x`
es idéntica a la de antes de estos cambios.

## Datos agregados a `data/janaf_dgf.json`

Leídos de https://janaf.nist.gov/ el 2026-11-23 (índices `N-index.html` y `Fe-index.html`,
y el `.txt` de cada tabla), a 1000 K, y cotejados contra −R·T·ln(10)·log Kf de la misma tabla:

| especie | tabla | fase | ΔfG° (J/mol) | log Kf | diferencia con log Kf (kJ/mol) |
|---|---|---|---|---|---|
| N2 | N-023 | ref | 0 | 0 | 0.000 |
| Fe(s) | Fe-003 | ref | 0 | 0 | 0.000 |
| FeO(s) | Fe-018 | cr | −206 955 | 10.810 | 0.000 |
| Fe2O3(s) | Fe-030 | cr | −561 866 | 29.349 | 0.013 |
| Fe3O4(s) | Fe-032 | cr | −792 602 | 41.401 | 0.010 |
| H2O | H-064 | g | −192 590 (ya estaba) | 10.060 | 0.006 |

Son los mismos valores que tú consultaste.

## Supuestos

1. **Ejercicio 2, coeficientes de fugacidad (pendiente de confirmar con la maestra).**
   Solución ideal de gases (Lewis-Randall): φ_i de la especie pura a (T, P) con
   `core.nonideal.phi_pitzer` y `data/criticas_b1.json`, dentro de ln(y_i·φ_i·P/P°), como en
   S27. Está en la variable `SUPUESTO_PHI` del `.py`, en el encabezado del `.gms` y en la
   salida de los dos. El H2 usa las constantes críticas de la Tabla B.1 tal cual. A 1 bar el
   efecto de φ es de la quinta cifra; a 100 bar baja la conversión de CH4 entre 0.002 y 0.003.
2. **Ejercicio 2, carbono.** No se evalúa C(s): el enunciado considera solo las 6 especies y
   una fase gaseosa (punto 7 de `validar_gibbs` como n/a).
3. **Ejercicio 3, FeO.** Se usa FeO(cr), tabla Fe-018, como en clase; no la wustita
   Fe0.947O (Fe-001).
4. **Ejercicio 3, GAMS.** Después del NLP se agregó un CNS con las ecuaciones de Lagrange del
   conjunto que encuentra el NLP. No lo pediste; sigue la regla de CLAUDE.md (NLP y después
   CNS), porque IPOPT deja los sólidos ausentes en unos −1e-10 mol en vez de 0.
5. **Ejercicio 3, búsqueda.** La tabla de los 10 conjuntos de 1 y 2 sólidos se imprime en los
   tres casos, también en A y B, donde el supuesto sí es factible: ahí confirma que Fe + FeO
   es el único conjunto que cumple.
6. **Parte 0, GAMS.** La sección nueva va antes de la línea de estado, para que esa línea
   siga siendo la última del reporte.

## Lo que no se pudo verificar

- **El enunciado y las diapositivas de S29.** No están en la carpeta del curso; trabajé con
  lo que escribiste en la tarea. La explicación final del Ejercicio 1 (sección 9) responde a
  "diferencias entre ambos conjuntos" tal como lo describiste; conviene cotejarla con la
  redacción exacta del enunciado.
- **Ejercicios 1 y 2, y casos B y C del Ejercicio 3: no hay respuesta de referencia.** Se
  comprobaron por consistencia interna: Aᵀν = 0 y rangos exactos (Ej. 1); `validar_gibbs` y
  la coincidencia Python–GAMS (Ej. 2); minimización directa de G y GAMS (Ej. 3).
- **El supuesto de φ del Ejercicio 2**, hasta que la maestra lo confirme.
- **La corrida desde la extensión de GAMS de VS Code.** Los `.gms` se corrieron desde la
  terminal, con `lo=0` y con `lo=3`; no desde el botón de la extensión.
- **Precisión de la verificación del Ejercicio 3.** SLSQP llega a |Δn| ≤ 9e-8 mol respecto
  a Lagrange; no más.
