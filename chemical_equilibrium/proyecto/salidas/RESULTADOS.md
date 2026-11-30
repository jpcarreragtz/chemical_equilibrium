# Resultados — equilibrio de la síntesis de metanol y DME

Archivo generado por `proyecto_metanol_dme.py`. No se edita a mano: se cambia `datos_proyecto.json` y se vuelve a correr.

## 1. SISTEMA, DATOS Y FUENTES

R1: CO + 2 H2 = CH3OH  
R2: CO2 + 3 H2 = CH3OH + H2O  
R3: 2 CH3OH = DME + H2O  
La water-gas shift no es una reacción aparte: es R1 − R2.  
Referencia: 500 K, 50 bar; alimentación (mol): CO 20, CO2 5, H2 50  
Estado estándar: gas ideal puro a P° = 1 bar. R = 8.314 J/(mol K) en K y 83.14 cm³ bar/(mol K) en Peng–Robinson.  

**Propiedades de formación y críticas**

| especie | ΔH°f,298 (kJ/mol) | ΔG°f,298 (kJ/mol) | Tc (K) | Pc (bar) | ω | origen de ΔG°f(T) y ΔH°f(T) |
|:--|--:|--:|--:|--:|--:|--:|
| CO | -110.527 | -137.163 | 132.90 | 34.99 | 0.048 | JANAF C-093 |
| CO2 | -393.522 | -394.389 | 304.20 | 73.83 | 0.224 | JANAF C-095 |
| H2 | 0.000 | 0.000 | 33.19 | 13.13 | -0.216 | JANAF H-050 (estado de referencia) |
| CH3OH | -200.660 | -161.960 | 512.60 | 80.97 | 0.564 | SVA C.1 y C.4, ec. 13.18 |
| H2O | -241.826 | -228.582 | 647.10 | 220.55 | 0.345 | JANAF H-064 |
| DME | -184.100 | -112.916 | 400.38 | 53.37 | 0.196 | NIST y Chao (1986), ec. 13.18 |

**Cp/R = A + B T + C T² + D T⁻² de las reacciones de formación (ec. 13.18)**

| especie | A | B·10³ | C·10⁶ | D·10⁻⁵ |
|:--|--:|--:|--:|--:|
| CH3OH | 2.211 | 12.216 | -3.450 | 0.000 |
| DME | 2.471 | 19.782 | -5.531 | 0.000 |
| C(grafito) | 1.771 | 0.771 | 0.000 | -0.867 |
| H2 | 3.249 | 0.422 | 0.000 | 0.083 |
| O2 | 3.639 | 0.506 | 0.000 | -0.227 |


Fuentes:  
- JANAF: NIST-JANAF Thermochemical Tables, NIST Standard Reference Database 13, https://janaf.nist.gov/ (doi:10.18434/T42S31). Columnas delta-f H, delta-f G y log Kf de https://janaf.nist.gov/tables/<tabla>.txt  
- SVA: Smith, Van Ness y Abbott, Introducción a la Termodinámica en Ingeniería Química, 7a ed. Tablas C.1 (Cp de gases), C.2 (Cp de sólidos) y C.4 (formación). Valores ya verificados en data/sva_tables.json y core/gibbs.py (_GRAFITO).  
- DME, Hf298: NIST Chemistry WebBook, SRD 69, dimethyl ether (CAS 115-10-6), gas phase thermochemistry: ΔfH°gas = -184.1 ± 0.50 kJ/mol (Pilcher, Pell, et al., 1964). https://webbook.nist.gov/cgi/cbook.cgi?ID=C115106&Mask=1  
- DME, S298 y Cp(T): Chao, Hall, Marsh y Wilhoit (1986), J. Phys. Chem. Ref. Data 15(4), 1369, Tabla 12 (gas ideal, 1 bar). doi:10.1063/1.555769. Los mismos Cp aparecen en el NIST WebBook.  
- DME, criticas: Wu, Zhou y Lemmon (2011), J. Phys. Chem. Ref. Data 40(2), 023104, Tabla 1. doi:10.1063/1.3582533  
- Críticas: Tabla B.1 de Smith-Van Ness-Abbott 7a ed. (data/criticas_b1.json) para CO, CO2, H2, CH3OH y H2O; DME de Wu, Zhou y Lemmon (2011).  
- Antoine: NIST Chemistry WebBook, phase change data. log10(Psat/bar) = A - B/(T/K + C). Solo para el indicador aproximado de condensación.  

## 2. COMPROBACIÓN DE LOS DATOS DEL DME

[PASS] Ajuste de Cp/R con numpy.polyfit sobre los 6 puntos de Chao:  
recalculado: A = 2.47094, B = 1.97822e-02, C = -5.53126e-06  
JSON:        A = 2.47094, B = 1.97822e-02, C = -5.53126e-06  
diferencia relativa máxima 1.7e-06 (< 1e-5); error máximo del ajuste 0.29 J/(mol K)  

[PASS] ΔG°f,298 del DME = ΔH°f − T0·ΔS°f = -112915.6 J/mol (JSON: -112915.6 J/mol)  

## 3. ΔG°f(T), ΔH°f(T) Y CONSTANTES DE EQUILIBRIO

AVISO: 450 K y 550 K no están en la malla de JANAF (cada 100 K). ΔG°f y ΔH°f de CO, CO2 y H2O se interpolan linealmente entre los dos puntos vecinos. En 400, 500 y 600 K se usa el valor tabulado.  

**ΔG°f(T), kJ/mol**

| T (K) | CO | CO2 | H2 | CH3OH | H2O | DME |
|:--|--:|--:|--:|--:|--:|--:|
| 400 | -146.338 | -394.675 | 0.000 | -148.207 | -223.901 | -87.785 |
| 450 | -150.876 | -394.807 | 0.000 | -141.135 | -221.476 | -74.953 |
| 500 | -155.414 | -394.939 | 0.000 | -133.899 | -219.051 | -61.869 |
| 550 | -159.950 | -395.061 | 0.000 | -126.528 | -216.529 | -48.576 |
| 600 | -164.486 | -395.182 | 0.000 | -119.045 | -214.007 | -35.109 |

**ΔH°f(T), kJ/mol**

| T (K) | CO | CO2 | H2 | CH3OH | H2O | DME |
|:--|--:|--:|--:|--:|--:|--:|
| 400 | -110.102 | -393.583 | 0.000 | -204.052 | -242.846 | -189.298 |
| 450 | -110.053 | -393.625 | 0.000 | -205.570 | -243.336 | -191.644 |
| 500 | -110.003 | -393.666 | 0.000 | -206.974 | -243.826 | -193.820 |
| 550 | -110.077 | -393.735 | 0.000 | -208.263 | -244.292 | -195.817 |
| 600 | -110.150 | -393.803 | 0.000 | -209.436 | -244.758 | -197.633 |

**Constantes de equilibrio, K = exp(−ΔG°/RT)**

| T (K) | reacción | ΔG° (kJ/mol) | ΔH° (kJ/mol) | K | ln K |
|:--|--:|--:|--:|--:|--:|
| 400 | R1 | -1.869 | -93.950 | 1.754e+00 | 0.5621 |
|  | R2 | 22.567 | -53.315 | 1.130e-03 | -6.7857 |
|  | R3 | -15.271 | -24.041 | 9.869e+01 | 4.5920 |
| 450 | R1 | 9.741 | -95.517 | 7.399e-02 | -2.6038 |
|  | R2 | 32.196 | -55.281 | 1.831e-04 | -8.6057 |
|  | R3 | -14.160 | -23.841 | 4.403e+01 | 3.7848 |
| 500 | R1 | 21.515 | -96.971 | 5.652e-03 | -5.1757 |
|  | R2 | 41.989 | -57.134 | 4.104e-05 | -10.1009 |
|  | R3 | -13.123 | -23.697 | 2.350e+01 | 3.1568 |
| 550 | R1 | 33.422 | -98.187 | 6.694e-04 | -7.3091 |
|  | R2 | 52.004 | -58.821 | 1.151e-05 | -11.3727 |
|  | R3 | -12.050 | -23.582 | 1.394e+01 | 2.6351 |
| 600 | R1 | 45.441 | -99.286 | 1.106e-04 | -9.1094 |
|  | R2 | 62.130 | -60.391 | 3.898e-06 | -12.4550 |
|  | R3 | -11.027 | -23.518 | 9.120e+00 | 2.2105 |

## 4. EFECTO DE LA TEMPERATURA (50 bar, alimentación de referencia)

dif. % = 100·(PR − gas ideal)/|gas ideal|. Un avance negativo es una reacción en reversa; X_CO2 < 0 significa que se forma CO2.  

**Avances, conversiones y producción**

| caso | modelo | ξ1 (mol) | ξ2 (mol) | ξ3 (mol) | X_CO | X_CO2 | n_MeOH (mol) | n_DME (mol) | n_total (mol) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 450 K | gas ideal | 19.9614 | -1.7908 | 8.5151 | 0.9981 | -0.3582 | 1.1404 | 8.5151 | 38.659 |
|  | PR | 19.9673 | -1.1394 | 8.7577 | 0.9984 | -0.2279 | 1.3126 | 8.7577 | 37.344 |
|  | dif. % | +0.03 | +36.37 | +2.85 | +0.03 | +36.37 | +15.10 | +2.85 | -3.40 |
| 500 K | gas ideal | 19.6742 | -3.5051 | 7.5180 | 0.9837 | -0.7010 | 1.1332 | 7.5180 | 42.662 |
|  | PR | 19.7053 | -3.1476 | 7.6546 | 0.9853 | -0.6295 | 1.2485 | 7.6546 | 41.885 |
|  | dif. % | +0.16 | +10.20 | +1.82 | +0.16 | +10.20 | +10.18 | +1.82 | -1.82 |
| 550 K | gas ideal | 18.0870 | -4.2282 | 6.4262 | 0.9044 | -0.8456 | 1.0064 | 6.4262 | 47.282 |
|  | PR | 18.2053 | -4.0955 | 6.5160 | 0.9103 | -0.8191 | 1.0777 | 6.5160 | 46.780 |
|  | dif. % | +0.65 | +3.14 | +1.40 | +0.65 | +3.14 | +7.08 | +1.40 | -1.06 |
| 600 K | gas ideal | 12.4246 | -3.0298 | 4.3088 | 0.6212 | -0.6060 | 0.7773 | 4.3088 | 56.210 |
|  | PR | 12.6787 | -3.0442 | 4.4095 | 0.6339 | -0.6088 | 0.8155 | 4.4095 | 55.731 |
|  | dif. % | +2.04 | -0.48 | +2.34 | +2.04 | -0.48 | +4.91 | +2.34 | -0.85 |

**Rendimientos (por mol de CO + CO2 alimentado) y selectividades (sobre MeOH + DME + H2O)**

| caso | modelo | Y_MeOH | Y_DME | S_MeOH | S_DME | S_H2O | S_DME (base C) |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 450 K | gas ideal | 0.0456 | 0.6812 | 0.0696 | 0.5199 | 0.4105 | 0.9372 |
|  | PR | 0.0525 | 0.7006 | 0.0742 | 0.4951 | 0.4307 | 0.9303 |
|  | dif. % | +15.10 | +2.85 | +6.58 | -4.76 | +4.91 | -0.74 |
| 500 K | gas ideal | 0.0453 | 0.6014 | 0.0895 | 0.5936 | 0.3169 | 0.9299 |
|  | PR | 0.0499 | 0.6124 | 0.0931 | 0.5708 | 0.3361 | 0.9246 |
|  | dif. % | +10.18 | +1.82 | +4.05 | -3.85 | +6.06 | -0.57 |
| 550 K | gas ideal | 0.0403 | 0.5141 | 0.1045 | 0.6673 | 0.2282 | 0.9274 |
|  | PR | 0.0431 | 0.5213 | 0.1076 | 0.6507 | 0.2417 | 0.9236 |
|  | dif. % | +7.08 | +1.40 | +2.98 | -2.49 | +5.90 | -0.41 |
| 600 K | gas ideal | 0.0311 | 0.3447 | 0.1221 | 0.6769 | 0.2009 | 0.9173 |
|  | PR | 0.0326 | 0.3528 | 0.1237 | 0.6691 | 0.2072 | 0.9154 |
|  | dif. % | +4.91 | +2.34 | +1.33 | -1.16 | +3.10 | -0.21 |

**Moles en el equilibrio, n_i (mol)**

| caso | modelo | n_CO | n_CO2 | n_H2 | n_CH3OH | n_H2O | n_DME |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 450 K | gas ideal | 0.0386 | 6.7908 | 15.4495 | 1.1404 | 6.7243 | 8.5151 |
|  | PR | 0.0327 | 6.1394 | 13.4836 | 1.3126 | 7.6183 | 8.7577 |
|  | dif. % | -15.28 | -9.59 | -12.72 | +15.10 | +13.29 | +2.85 |
| 500 K | gas ideal | 0.3258 | 8.5051 | 21.1667 | 1.1332 | 4.0129 | 7.5180 |
|  | PR | 0.2947 | 8.1476 | 20.0322 | 1.2485 | 4.5070 | 7.6546 |
|  | dif. % | -9.52 | -4.20 | -5.36 | +10.18 | +12.31 | +1.82 |
| 550 K | gas ideal | 1.9130 | 9.2282 | 26.5104 | 1.0064 | 2.1980 | 6.4262 |
|  | PR | 1.7947 | 9.0955 | 25.8759 | 1.0777 | 2.4205 | 6.5160 |
|  | dif. % | -6.18 | -1.44 | -2.39 | +7.08 | +10.12 | +1.40 |
| 600 K | gas ideal | 7.5754 | 8.0298 | 34.2400 | 0.7773 | 1.2790 | 4.3088 |
|  | PR | 7.3213 | 8.0442 | 33.7751 | 0.8155 | 1.3654 | 4.4095 |
|  | dif. % | -3.35 | +0.18 | -1.36 | +4.91 | +6.75 | +2.34 |

**Fracciones mol, y_i**

| caso | modelo | y_CO | y_CO2 | y_H2 | y_CH3OH | y_H2O | y_DME |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 450 K | gas ideal | 0.00100 | 0.17566 | 0.39964 | 0.02950 | 0.17394 | 0.22026 |
|  | PR | 0.00088 | 0.16440 | 0.36106 | 0.03515 | 0.20400 | 0.23451 |
|  | dif. % | -12.30 | -6.41 | -9.65 | +19.15 | +17.28 | +6.47 |
| 500 K | gas ideal | 0.00764 | 0.19936 | 0.49615 | 0.02656 | 0.09406 | 0.17622 |
|  | PR | 0.00704 | 0.19452 | 0.47827 | 0.02981 | 0.10761 | 0.18275 |
|  | dif. % | -7.84 | -2.43 | -3.60 | +12.23 | +14.40 | +3.71 |
| 550 K | gas ideal | 0.04046 | 0.19517 | 0.56068 | 0.02129 | 0.04649 | 0.13591 |
|  | PR | 0.03836 | 0.19443 | 0.55314 | 0.02304 | 0.05174 | 0.13929 |
|  | dif. % | -5.18 | -0.38 | -1.35 | +8.23 | +11.30 | +2.49 |
| 600 K | gas ideal | 0.13477 | 0.14285 | 0.60914 | 0.01383 | 0.02275 | 0.07665 |
|  | PR | 0.13137 | 0.14434 | 0.60604 | 0.01463 | 0.02450 | 0.07912 |
|  | dif. % | -2.52 | +1.04 | -0.51 | +5.81 | +7.67 | +3.22 |

## 5. EFECTO DE LA PRESIÓN (500 K, alimentación de referencia)

dif. % = 100·(PR − gas ideal)/|gas ideal|. Un avance negativo es una reacción en reversa; X_CO2 < 0 significa que se forma CO2.  

**Avances, conversiones y producción**

| caso | modelo | ξ1 (mol) | ξ2 (mol) | ξ3 (mol) | X_CO | X_CO2 | n_MeOH (mol) | n_DME (mol) | n_total (mol) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 bar | gas ideal | 17.6194 | -5.0942 | 6.0192 | 0.8810 | -1.0188 | 0.4868 | 6.0192 | 49.950 |
|  | PR | 17.6536 | -5.0854 | 6.0360 | 0.8827 | -1.0171 | 0.4962 | 6.0360 | 49.864 |
|  | dif. % | +0.19 | +0.17 | +0.28 | +0.19 | +0.17 | +1.93 | +0.28 | -0.17 |
| 30 bar | gas ideal | 19.3921 | -4.3544 | 7.0672 | 0.9696 | -0.8709 | 0.9033 | 7.0672 | 44.925 |
|  | PR | 19.4238 | -4.2029 | 7.1316 | 0.9712 | -0.8406 | 0.9577 | 7.1316 | 44.558 |
|  | dif. % | +0.16 | +3.48 | +0.91 | +0.16 | +3.48 | +6.02 | +0.91 | -0.82 |
| 50 bar | gas ideal | 19.6742 | -3.5051 | 7.5180 | 0.9837 | -0.7010 | 1.1332 | 7.5180 | 42.662 |
|  | PR | 19.7053 | -3.1476 | 7.6546 | 0.9853 | -0.6295 | 1.2485 | 7.6546 | 41.885 |
|  | dif. % | +0.16 | +10.20 | +1.82 | +0.16 | +10.20 | +10.18 | +1.82 | -1.82 |
| 70 bar | gas ideal | 19.7821 | -2.8522 | 7.8218 | 0.9891 | -0.5704 | 1.2862 | 7.8218 | 41.140 |
|  | PR | 19.8132 | -2.2618 | 8.0392 | 0.9907 | -0.4524 | 1.4731 | 8.0392 | 39.897 |
|  | dif. % | +0.16 | +20.70 | +2.78 | +0.16 | +20.70 | +14.52 | +2.78 | -3.02 |

**Rendimientos (por mol de CO + CO2 alimentado) y selectividades (sobre MeOH + DME + H2O)**

| caso | modelo | Y_MeOH | Y_DME | S_MeOH | S_DME | S_H2O | S_DME (base C) |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 10 bar | gas ideal | 0.0195 | 0.4815 | 0.0655 | 0.8100 | 0.1245 | 0.9611 |
|  | PR | 0.0198 | 0.4829 | 0.0663 | 0.8067 | 0.1270 | 0.9605 |
|  | dif. % | +1.93 | +0.28 | +1.22 | -0.41 | +2.05 | -0.06 |
| 30 bar | gas ideal | 0.0361 | 0.5654 | 0.0846 | 0.6615 | 0.2539 | 0.9399 |
|  | PR | 0.0383 | 0.5705 | 0.0869 | 0.6473 | 0.2658 | 0.9371 |
|  | dif. % | +6.02 | +0.91 | +2.80 | -2.15 | +4.68 | -0.30 |
| 50 bar | gas ideal | 0.0453 | 0.6014 | 0.0895 | 0.5936 | 0.3169 | 0.9299 |
|  | PR | 0.0499 | 0.6124 | 0.0931 | 0.5708 | 0.3361 | 0.9246 |
|  | dif. % | +10.18 | +1.82 | +4.05 | -3.85 | +6.06 | -0.57 |
| 70 bar | gas ideal | 0.0514 | 0.6257 | 0.0914 | 0.5556 | 0.3530 | 0.9240 |
|  | PR | 0.0589 | 0.6431 | 0.0963 | 0.5258 | 0.3779 | 0.9161 |
|  | dif. % | +14.52 | +2.78 | +5.45 | -5.37 | +7.04 | -0.86 |

**Moles en el equilibrio, n_i (mol)**

| caso | modelo | n_CO | n_CO2 | n_H2 | n_CH3OH | n_H2O | n_DME |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 10 bar | gas ideal | 2.3806 | 10.0942 | 30.0437 | 0.4868 | 0.9250 | 6.0192 |
|  | PR | 2.3464 | 10.0854 | 29.9492 | 0.4962 | 0.9505 | 6.0360 |
|  | dif. % | -1.43 | -0.09 | -0.31 | +1.93 | +2.76 | +0.28 |
| 30 bar | gas ideal | 0.6079 | 9.3544 | 24.2792 | 0.9033 | 2.7127 | 7.0672 |
|  | PR | 0.5762 | 9.2029 | 23.7610 | 0.9577 | 2.9287 | 7.1316 |
|  | dif. % | -5.23 | -1.62 | -2.13 | +6.02 | +7.96 | +0.91 |
| 50 bar | gas ideal | 0.3258 | 8.5051 | 21.1667 | 1.1332 | 4.0129 | 7.5180 |
|  | PR | 0.2947 | 8.1476 | 20.0322 | 1.2485 | 4.5070 | 7.6546 |
|  | dif. % | -9.52 | -4.20 | -5.36 | +10.18 | +12.31 | +1.82 |
| 70 bar | gas ideal | 0.2179 | 7.8522 | 18.9924 | 1.2862 | 4.9696 | 7.8218 |
|  | PR | 0.1868 | 7.2618 | 17.1589 | 1.4731 | 5.7774 | 8.0392 |
|  | dif. % | -14.29 | -7.52 | -9.65 | +14.52 | +16.25 | +2.78 |

**Fracciones mol, y_i**

| caso | modelo | y_CO | y_CO2 | y_H2 | y_CH3OH | y_H2O | y_DME |
|:--|--:|--:|--:|--:|--:|--:|--:|
| 10 bar | gas ideal | 0.04766 | 0.20209 | 0.60148 | 0.00975 | 0.01852 | 0.12051 |
|  | PR | 0.04706 | 0.20226 | 0.60062 | 0.00995 | 0.01906 | 0.12105 |
|  | dif. % | -1.26 | +0.09 | -0.14 | +2.10 | +2.93 | +0.45 |
| 30 bar | gas ideal | 0.01353 | 0.20822 | 0.54044 | 0.02011 | 0.06038 | 0.15731 |
|  | PR | 0.01293 | 0.20654 | 0.53326 | 0.02149 | 0.06573 | 0.16005 |
|  | dif. % | -4.45 | -0.81 | -1.33 | +6.90 | +8.85 | +1.74 |
| 50 bar | gas ideal | 0.00764 | 0.19936 | 0.49615 | 0.02656 | 0.09406 | 0.17622 |
|  | PR | 0.00704 | 0.19452 | 0.47827 | 0.02981 | 0.10761 | 0.18275 |
|  | dif. % | -7.84 | -2.43 | -3.60 | +12.23 | +14.40 | +3.71 |
| 70 bar | gas ideal | 0.00530 | 0.19086 | 0.46165 | 0.03126 | 0.12080 | 0.19013 |
|  | PR | 0.00468 | 0.18201 | 0.43008 | 0.03692 | 0.14481 | 0.20150 |
|  | dif. % | -11.62 | -4.64 | -6.84 | +18.09 | +19.88 | +5.98 |

## 6. EFECTO DE LA RELACIÓN H2/CO (500 K, 50 bar; CO y CO2 fijos)

dif. % = 100·(PR − gas ideal)/|gas ideal|. Un avance negativo es una reacción en reversa; X_CO2 < 0 significa que se forma CO2.  

**Avances, conversiones y producción**

| caso | modelo | ξ1 (mol) | ξ2 (mol) | ξ3 (mol) | X_CO | X_CO2 | n_MeOH (mol) | n_DME (mol) | n_total (mol) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| H2/CO = 1.5 | gas ideal | 19.4909 | -5.5406 | 6.6892 | 0.9745 | -1.1081 | 0.5718 | 6.6892 | 27.100 |
|  | PR | 19.5425 | -5.4022 | 6.7477 | 0.9771 | -1.0804 | 0.6448 | 6.7477 | 26.719 |
|  | dif. % | +0.27 | +2.50 | +0.87 | +0.27 | +2.50 | +12.77 | +0.87 | -1.40 |
| H2/CO = 2 | gas ideal | 19.6249 | -4.4984 | 7.1179 | 0.9812 | -0.8997 | 0.8908 | 7.1179 | 34.747 |
|  | PR | 19.6612 | -4.2297 | 7.2204 | 0.9831 | -0.8459 | 0.9907 | 7.2204 | 34.137 |
|  | dif. % | +0.18 | +5.97 | +1.44 | +0.18 | +5.97 | +11.21 | +1.44 | -1.75 |
| H2/CO = 2.5 | gas ideal | 19.6742 | -3.5051 | 7.5180 | 0.9837 | -0.7010 | 1.1332 | 7.5180 | 42.662 |
|  | PR | 19.7053 | -3.1476 | 7.6546 | 0.9853 | -0.6295 | 1.2485 | 7.6546 | 41.885 |
|  | dif. % | +0.16 | +10.20 | +1.82 | +0.16 | +10.20 | +10.18 | +1.82 | -1.82 |
| H2/CO = 3 | gas ideal | 19.7003 | -2.6208 | 7.8761 | 0.9850 | -0.5242 | 1.3273 | 7.8761 | 50.841 |
|  | PR | 19.7287 | -2.2072 | 8.0352 | 0.9864 | -0.4414 | 1.4510 | 8.0352 | 49.957 |
|  | dif. % | +0.14 | +15.78 | +2.02 | +0.14 | +15.78 | +9.32 | +2.02 | -1.74 |

**Rendimientos (por mol de CO + CO2 alimentado) y selectividades (sobre MeOH + DME + H2O)**

| caso | modelo | Y_MeOH | Y_DME | S_MeOH | S_DME | S_H2O | S_DME (base C) |
|:--|--:|--:|--:|--:|--:|--:|--:|
| H2/CO = 1.5 | gas ideal | 0.0229 | 0.5351 | 0.0680 | 0.7954 | 0.1366 | 0.9590 |
|  | PR | 0.0258 | 0.5398 | 0.0738 | 0.7722 | 0.1540 | 0.9544 |
|  | dif. % | +12.77 | +0.87 | +8.53 | -2.92 | +12.74 | -0.48 |
| H2/CO = 2 | gas ideal | 0.0356 | 0.5694 | 0.0838 | 0.6697 | 0.2465 | 0.9411 |
|  | PR | 0.0396 | 0.5776 | 0.0884 | 0.6446 | 0.2670 | 0.9358 |
|  | dif. % | +11.21 | +1.44 | +5.52 | -3.75 | +8.32 | -0.56 |
| H2/CO = 2.5 | gas ideal | 0.0453 | 0.6014 | 0.0895 | 0.5936 | 0.3169 | 0.9299 |
|  | PR | 0.0499 | 0.6124 | 0.0931 | 0.5708 | 0.3361 | 0.9246 |
|  | dif. % | +10.18 | +1.82 | +4.05 | -3.85 | +6.06 | -0.57 |
| H2/CO = 3 | gas ideal | 0.0531 | 0.6301 | 0.0918 | 0.5447 | 0.3635 | 0.9223 |
|  | PR | 0.0580 | 0.6428 | 0.0948 | 0.5247 | 0.3806 | 0.9172 |
|  | dif. % | +9.32 | +2.02 | +3.22 | -3.68 | +4.70 | -0.55 |

**Moles en el equilibrio, n_i (mol)**

| caso | modelo | n_CO | n_CO2 | n_H2 | n_CH3OH | n_H2O | n_DME |
|:--|--:|--:|--:|--:|--:|--:|--:|
| H2/CO = 1.5 | gas ideal | 0.5091 | 10.5406 | 7.6401 | 0.5718 | 1.1486 | 6.6892 |
|  | PR | 0.4575 | 10.4022 | 7.1216 | 0.6448 | 1.3455 | 6.7477 |
|  | dif. % | -10.15 | -1.31 | -6.79 | +12.77 | +17.15 | +0.87 |
| H2/CO = 2 | gas ideal | 0.3751 | 9.4984 | 14.2452 | 0.8908 | 2.6195 | 7.1179 |
|  | PR | 0.3388 | 9.2297 | 13.3668 | 0.9907 | 2.9906 | 7.2204 |
|  | dif. % | -9.67 | -2.83 | -6.17 | +11.21 | +14.17 | +1.44 |
| H2/CO = 2.5 | gas ideal | 0.3258 | 8.5051 | 21.1667 | 1.1332 | 4.0129 | 7.5180 |
|  | PR | 0.2947 | 8.1476 | 20.0322 | 1.2485 | 4.5070 | 7.6546 |
|  | dif. % | -9.52 | -4.20 | -5.36 | +10.18 | +12.31 | +1.82 |
| H2/CO = 3 | gas ideal | 0.2997 | 7.6208 | 28.4619 | 1.3273 | 5.2553 | 7.8761 |
|  | PR | 0.2713 | 7.2072 | 27.1643 | 1.4510 | 5.8280 | 8.0352 |
|  | dif. % | -9.47 | -5.43 | -4.56 | +9.32 | +10.90 | +2.02 |

**Fracciones mol, y_i**

| caso | modelo | y_CO | y_CO2 | y_H2 | y_CH3OH | y_H2O | y_DME |
|:--|--:|--:|--:|--:|--:|--:|--:|
| H2/CO = 1.5 | gas ideal | 0.01879 | 0.38896 | 0.28193 | 0.02110 | 0.04238 | 0.24684 |
|  | PR | 0.01712 | 0.38931 | 0.26653 | 0.02413 | 0.05036 | 0.25254 |
|  | dif. % | -8.87 | +0.09 | -5.46 | +14.37 | +18.81 | +2.31 |
| H2/CO = 2 | gas ideal | 0.01079 | 0.27336 | 0.40997 | 0.02564 | 0.07539 | 0.20485 |
|  | PR | 0.00992 | 0.27037 | 0.39156 | 0.02902 | 0.08761 | 0.21151 |
|  | dif. % | -8.06 | -1.09 | -4.49 | +13.20 | +16.21 | +3.25 |
| H2/CO = 2.5 | gas ideal | 0.00764 | 0.19936 | 0.49615 | 0.02656 | 0.09406 | 0.17622 |
|  | PR | 0.00704 | 0.19452 | 0.47827 | 0.02981 | 0.10761 | 0.18275 |
|  | dif. % | -7.84 | -2.43 | -3.60 | +12.23 | +14.40 | +3.71 |
| H2/CO = 3 | gas ideal | 0.00589 | 0.14990 | 0.55982 | 0.02611 | 0.10337 | 0.15492 |
|  | PR | 0.00543 | 0.14427 | 0.54375 | 0.02905 | 0.11666 | 0.16084 |
|  | dif. % | -7.86 | -3.75 | -2.87 | +11.26 | +12.86 | +3.83 |

## 7. PENG–ROBINSON: Z, φ EN LA MEZCLA Y K_φ POR CASO

φ_i es el coeficiente de fugacidad de la especie i en la mezcla, a la composición de equilibrio. K_φ,j = Π φ_i^ν_ij; K_j = K_φ,j · K_y,j · (P/P°)^δ_j.  

| caso | Z | raíces | φ_CO | φ_CO2 | φ_H2 | φ_CH3OH | φ_H2O | φ_DME | K_φ1 | K_φ2 | K_φ3 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 450 K, 50 bar, H2/CO = 2.5 | 0.9192 | 1 | 1.0590 | 0.9393 | 1.0903 | 0.7564 | 0.7950 | 0.8182 | 0.6008 | 0.4939 | 1.1370 |
| 500 K, 50 bar, H2/CO = 2.5 | 0.9736 | 1 | 1.0310 | 0.9620 | 1.0420 | 0.8541 | 0.8675 | 0.8928 | 0.7630 | 0.6808 | 1.0617 |
| 550 K, 50 bar, H2/CO = 2.5 | 0.9959 | 1 | 1.0224 | 0.9797 | 1.0243 | 0.9147 | 0.9139 | 0.9401 | 0.8527 | 0.7940 | 1.0270 |
| 600 K, 50 bar, H2/CO = 2.5 | 1.0074 | 1 | 1.0186 | 0.9932 | 1.0156 | 0.9580 | 0.9485 | 0.9748 | 0.9119 | 0.8734 | 1.0075 |
| 500 K, 10 bar, H2/CO = 2.5 | 0.9990 | 1 | 1.0035 | 0.9934 | 1.0047 | 0.9768 | 0.9781 | 0.9835 | 0.9643 | 0.9482 | 1.0082 |
| 500 K, 30 bar, H2/CO = 2.5 | 0.9898 | 1 | 1.0144 | 0.9778 | 1.0198 | 0.9182 | 0.9249 | 0.9405 | 0.8703 | 0.8189 | 1.0318 |
| 500 K, 70 bar, H2/CO = 2.5 | 0.9507 | 1 | 1.0546 | 0.9476 | 1.0725 | 0.7879 | 0.8080 | 0.8433 | 0.6496 | 0.5447 | 1.0977 |
| 500 K, 50 bar, H2/CO = 1.5 | 0.9577 | 1 | 1.0440 | 0.9617 | 1.0587 | 0.8334 | 0.8523 | 0.8769 | 0.7122 | 0.6224 | 1.0761 |
| 500 K, 50 bar, H2/CO = 2 | 0.9668 | 1 | 1.0362 | 0.9615 | 1.0489 | 0.8446 | 0.8605 | 0.8854 | 0.7409 | 0.6551 | 1.0680 |
| 500 K, 50 bar, H2/CO = 3 | 0.9790 | 1 | 1.0272 | 0.9630 | 1.0368 | 0.8626 | 0.8739 | 0.8996 | 0.7813 | 0.7024 | 1.0564 |


La cúbica de PR tiene una sola raíz real mayor que B en los 34 casos resueltos (Tabla 1 y barridos): no hay raíz de líquido.  

## 8. INDICADOR DE CONDENSACIÓN

D = Σ y_i·P/Psat_i(T) sobre metanol y agua, solo si T < Tc,i. D ≥ 1 indica posible fase líquida.  
Es un criterio aproximado (Raoult, líquido ideal), no un cálculo de dos fases. Psat con Antoine del NIST WebBook.  

**Presiones de saturación usadas**

| T (K) | Psat CH3OH (bar) | Psat H2O (bar) |
|:--|--:|--:|
| 450 | 23.86 | 10.11 |
| 500 | 60.83 | 26.77 |
| 550 | supercrítico | 53.77 |
| 600 | supercrítico | 90.79 * |

AVISO: * Antoine de H2O extrapolado a 600 K (válido de 379 a 573 K).  

**Indicador D por caso**

| caso | modelo | y·P/Psat CH3OH | y·P/Psat H2O | D | aviso |
|:--|--:|--:|--:|--:|--:|
| 450 K, 50 bar, H2/CO = 2.5 | gas ideal | 0.0618 | 0.8605 | 0.9224 |  |
|  | Peng–Robinson | 0.0736 | 1.0093 | 1.0829 | posible líquido |
| 500 K, 50 bar, H2/CO = 2.5 | gas ideal | 0.0218 | 0.1757 | 0.1975 |  |
|  | Peng–Robinson | 0.0245 | 0.2010 | 0.2255 |  |
| 550 K, 50 bar, H2/CO = 2.5 | gas ideal | — | 0.0432 | 0.0432 |  |
|  | Peng–Robinson | — | 0.0481 | 0.0481 |  |
| 600 K, 50 bar, H2/CO = 2.5 | gas ideal | — | 0.0125 | 0.0125 |  |
|  | Peng–Robinson | — | 0.0135 | 0.0135 |  |
| 500 K, 10 bar, H2/CO = 2.5 | gas ideal | 0.0016 | 0.0069 | 0.0085 |  |
|  | Peng–Robinson | 0.0016 | 0.0071 | 0.0088 |  |
| 500 K, 30 bar, H2/CO = 2.5 | gas ideal | 0.0099 | 0.0677 | 0.0776 |  |
|  | Peng–Robinson | 0.0106 | 0.0737 | 0.0843 |  |
| 500 K, 70 bar, H2/CO = 2.5 | gas ideal | 0.0360 | 0.3159 | 0.3518 |  |
|  | Peng–Robinson | 0.0425 | 0.3786 | 0.4211 |  |
| 500 K, 50 bar, H2/CO = 1.5 | gas ideal | 0.0173 | 0.0792 | 0.0965 |  |
|  | Peng–Robinson | 0.0198 | 0.0941 | 0.1139 |  |
| 500 K, 50 bar, H2/CO = 2 | gas ideal | 0.0211 | 0.1408 | 0.1619 |  |
|  | Peng–Robinson | 0.0239 | 0.1636 | 0.1875 |  |
| 500 K, 50 bar, H2/CO = 3 | gas ideal | 0.0215 | 0.1931 | 0.2145 |  |
|  | Peng–Robinson | 0.0239 | 0.2179 | 0.2418 |  |


D máximo en todos los casos (Tabla 1 y barridos): 1.0829 (450 K, 50 bar, H2/CO = 2.5, Peng–Robinson).  

AVISO: D ≥ 1 en: 450 K, 50 bar, H2/CO = 2.5 (Peng–Robinson)  

## 9. VALIDACIONES


[PASS] 1. Balance de elementos  
máx |entrada − salida| de C, H y O = 1.4e-14 mol (< 1e-9) en 34 casos × 2 modelos  


[PASS] 2. Factibilidad física  
mínima n_i = 3.2700e-02 mol (> 0); máx |Σy_i − 1| = 2.2e-16  


[PASS] 3. Convergencia y unicidad  
máx |r_j| = 2.7e-14 (< 1e-8) en 34 casos × 2 modelos  
8 arranques al azar por caso de la Tabla 1 (10 casos × 2 modelos): máx |r_j| = 2.8e-14,  
diferencia máxima de ξ contra la solución reportada = 1.2e-14 mol (< 1e-6)  


[PASS] 4. K de la WGS (K1/K2) contra log Kf de JANAF  
400 K: K1/K2 = 1552.850; JANAF (log Kf) = 1552.387; dif. = +0.030 %  
500 K: K1/K2 = 137.715; JANAF (log Kf) = 137.721; dif. = -0.004 %  
600 K: K1/K2 = 28.377; JANAF (log Kf) = 28.379; dif. = -0.009 %  
diferencia máxima 0.030 % (< 0.5 %; log Kf viene con 3 decimales)  


[info] 5. ΔG°f(T) del DME: ec. 13.18 contra el cálculo directo  
400 K: ec. 13.18 = -87785.0; directo (Chao + JANAF) = -87792.7; dif. = +7.7 J/mol; efecto en K3 = -0.23 %  
500 K: ec. 13.18 = -61869.3; directo (Chao + JANAF) = -61908.2; dif. = +39.0 J/mol; efecto en K3 = -0.93 %  
600 K: ec. 13.18 = -35109.0; directo (Chao + JANAF) = -35186.5; dif. = +77.5 J/mol; efecto en K3 = -1.54 %  
dif. = ec. 13.18 − directo. Efecto en K3 = cuánto cambia la K3 del modelo (ec. 13.18) respecto de la que daría el cálculo directo.  
El cálculo directo usa H°(T) − H°(0) y S° de Chao y H − H(Tr) y S de C-002, H-050 y O-029, sin el ajuste de Cp.  


[PASS] 6. Límite de gas ideal (P = 0.01 bar, referencia)  
máx |φ_i − 1| = 1.3e-05 (< 1e-4); máx |ξ_PR − ξ_ideal| = 8.4e-07 mol (< 1e-5)  
ξ ideal = -8.860300e-02, 8.860804e-02, 6.705492e-09 mol  


[info] 7. φ de especie pura: PR contra la virial de Pitzer (500 K, 10 bar)  
CO     PR = 1.0029; virial = 1.0030; dif. = -0.01 %  
CO2    PR = 0.9918; virial = 0.9933; dif. = -0.15 %  
H2     PR = 1.0027; virial = 1.0024; dif. = +0.03 %  
CH3OH  PR = 0.9494; virial = 0.9524; dif. = -0.31 %  
H2O    PR = 0.9623; virial = 0.9608; dif. = +0.16 %  
DME    PR = 0.9656; virial = 0.9706; dif. = -0.52 %  


[PASS] 8. Minimización de Gibbs (core.gibbs.minimizar_gibbs), referencia ideal  
n por avances = 0.325751, 8.505068, 21.166707, 1.133151, 4.012947, 7.518015 mol  
n por Gibbs   = 0.325751, 8.505068, 21.166707, 1.133151, 4.012947, 7.518015 mol  
máx |Δn_i| = 5.8e-12 mol (< 1e-6). Rango de la matriz atómica = 3: 6 − 3 = 3 reacciones independientes.  


[PASS] 9. Tendencias (reacciones exotérmicas con Δν < 0)  
X_CO baja al subir T, gas ideal, Tabla 1: 0.9981 → 0.6212 (monótona)  
X_CO baja al subir T, gas ideal, barrido: 0.9981 → 0.6212 (monótona)  
X_CO baja al subir T, Peng–Robinson, Tabla 1: 0.9984 → 0.6339 (monótona)  
X_CO baja al subir T, Peng–Robinson, barrido: 0.9984 → 0.6339 (monótona)  
X_CO sube al subir P, gas ideal, Tabla 1: 0.8810 → 0.9891 (monótona)  
X_CO sube al subir P, gas ideal, barrido: 0.8810 → 0.9891 (monótona)  
X_CO sube al subir P, Peng–Robinson, Tabla 1: 0.8827 → 0.9907 (monótona)  
X_CO sube al subir P, Peng–Robinson, barrido: 0.8827 → 0.9907 (monótona)  


RESULTADO: 7 PASS, 0 FAIL, 2 informativas (5 y 7 no tienen criterio de aprobación).  

## 10. FIGURAS Y ARCHIVOS

Línea continua = Peng–Robinson; punteada = gas ideal; marcadores en los puntos de la Tabla 1 (llenos = PR, huecos = gas ideal).  
- fig1_lnK_vs_T.png — ln K de R1, R2 y R3 contra 1000/T.  
- fig2_efecto_T.png — (a) X_CO y X_CO2, (b) moles de metanol y DME contra T, a 50 bar.  
- fig3_efecto_P.png — los mismos dos paneles contra P, a 500 K.  
- fig4_efecto_H2_CO.png — los mismos dos paneles contra H2/CO, a 500 K y 50 bar.  
- fig5_phi_vs_P.png — φ en la mezcla de las 6 especies contra P a 500 K, en la composición de equilibrio de cada presión.  
- tabla_K.csv — por T y reacción: ΔG°, ΔH°, K y ln K.  
- resultados_casos.csv — una fila por caso de la Tabla 1 y modelo.  
- barridos.csv — los barridos finos de las figuras.  
- RESULTADOS.md — este reporte.  
