"""
modelo.py — Equilibrio de la síntesis de metanol y DME (proyecto final, Otoño 2026).

Tres reacciones simultáneas en una fase gas:

    R1: CO  + 2 H2 = CH3OH
    R2: CO2 + 3 H2 = CH3OH + H2O
    R3: 2 CH3OH   = DME + H2O

Incógnitas: los avances ξ1, ξ2, ξ3 (mol). Ecuación de equilibrio en su forma
rigurosa (SVA ec. 13.28), con el coeficiente de fugacidad EN LA MEZCLA:

    K_j = Π_i ( y_i φ̂_i P / P° )^ν_ij

Gas ideal: φ̂_i = 1. Gas real: φ̂_i de Peng–Robinson con k_ij = 0.

El archivo es autocontenido (numpy y scipy) y está escrito para portarse a
MATLAB: funciones cortas, sin clases, y vectores en el orden de la lista
`especies` del JSON (CO, CO2, H2, CH3OH, H2O, DME). Todos los datos salen de
`datos_proyecto.json`; aquí no hay ningún dato termodinámico escrito a mano.

Unidades: T en K, P en bar, moles en mol, energías en J/mol.
"""

import json

import numpy as np
from scipy.optimize import least_squares

R_J = 8.314          # J/(mol K), para ΔG° y K
R_CM3 = 83.14        # cm³ bar/(mol K), para Peng–Robinson
T0 = 298.15          # K, temperatura de referencia de SVA

ELEMENTOS = ("C", "H", "O")
# Átomos de C, H y O por molécula (solo fórmulas; no son datos termodinámicos)
ATOMOS = {"CO": (1, 0, 1), "CO2": (1, 0, 2), "H2": (0, 2, 0),
          "CH3OH": (1, 4, 1), "H2O": (0, 2, 1), "DME": (2, 6, 1)}
# Reacción de formación de las dos especies que no están en JANAF:
# especie = nC C(grafito) + nH2 H2 + nO2 O2
FORMACION = {"CH3OH": {"C(grafito)": 1.0, "H2": 2.0, "O2": 0.5},
             "DME":   {"C(grafito)": 2.0, "H2": 3.0, "O2": 0.5}}
ESPECIES_JANAF = ("CO", "CO2", "H2", "H2O")
CONDENSABLES = ("CH3OH", "H2O")


# ════════════════════════════════════════════════════════════════════════════
# 1. Datos
# ════════════════════════════════════════════════════════════════════════════

def cargar_datos(ruta):
    """Lee datos_proyecto.json y lo devuelve como diccionario."""
    with open(ruta, encoding="utf-8") as f:
        return json.load(f)


def matriz_nu(datos):
    """ν[i, j]: coeficiente de la especie i en la reacción j (6 × 3)."""
    especies = datos["especies"]
    reacciones = list(datos["reacciones"])
    nu = np.zeros((len(especies), len(reacciones)))
    for j, nombre in enumerate(reacciones):
        for especie, coef in datos["reacciones"][nombre]["nu"].items():
            nu[especies.index(especie), j] = coef
    return nu


def matriz_atomos(datos):
    """A[e, i]: átomos del elemento e (C, H, O) en la especie i (3 × 6)."""
    return np.array([ATOMOS[sp] for sp in datos["especies"]], dtype=float).T


def vector_n0(datos, n0_dict):
    """Alimentación {especie: mol} como vector en el orden de `especies`."""
    return np.array([float(n0_dict.get(sp, 0.0)) for sp in datos["especies"]])


def criticas(datos):
    """(Tc [K], Pc [bar], ω) como vectores en el orden de `especies`."""
    tabla = datos["criticas"]
    especies = datos["especies"]
    Tc = np.array([tabla[sp]["Tc"] for sp in especies])
    Pc = np.array([tabla[sp]["Pc"] for sp in especies])
    omega = np.array([tabla[sp]["omega"] for sp in especies])
    return Tc, Pc, omega


# ════════════════════════════════════════════════════════════════════════════
# 2. ΔG°f(T) y ΔH°f(T) de cada especie
# ════════════════════════════════════════════════════════════════════════════

def interpolar_tabla(tabla, T):
    """Valor de una tabla JANAF {"T": valor} a la temperatura T.

    En un punto tabulado devuelve el valor tal cual. En cualquier otra T
    interpola linealmente entre los dos puntos vecinos.
    Devuelve (valor, interpolado)."""
    Ts = np.array(sorted(float(t) for t in tabla))
    valores = np.array([tabla[t] for t in sorted(tabla, key=float)], dtype=float)
    exacto = np.isclose(Ts, T, rtol=0.0, atol=1e-9)
    if exacto.any():
        return float(valores[exacto][0]), False
    if T < Ts[0] or T > Ts[-1]:
        raise ValueError(f"T = {T:g} K queda fuera de la tabla JANAF del JSON "
                         f"({Ts[0]:g} a {Ts[-1]:g} K): no se extrapola")
    k = int(np.searchsorted(Ts, T))                 # Ts[k-1] < T < Ts[k]
    peso = (T - Ts[k - 1]) / (Ts[k] - Ts[k - 1])
    return float(valores[k - 1] + peso * (valores[k] - valores[k - 1])), True


def icph(T, A, B, C, D):
    """ICPH = ∫ de T0 a T de (Cp/R) dT, con Cp/R = A + B T + C T² + D T⁻²  [K]."""
    return (A * (T - T0) + B / 2.0 * (T ** 2 - T0 ** 2)
            + C / 3.0 * (T ** 3 - T0 ** 3) - D * (1.0 / T - 1.0 / T0))


def icps(T, A, B, C, D):
    """ICPS = ∫ de T0 a T de (Cp/R) dT/T  [adimensional]."""
    return (A * np.log(T / T0) + B * (T - T0)
            + C / 2.0 * (T ** 2 - T0 ** 2)
            - D / 2.0 * (1.0 / T ** 2 - 1.0 / T0 ** 2))


def delta_cp_formacion(datos, especie):
    """(ΔA, ΔB, ΔC, ΔD) de la reacción de formación de CH3OH o DME:
    Cp/R de la especie menos el de sus elementos (Cp de los elementos: SVA)."""
    propia = datos["dme"]["Cp_R_ajuste"] if especie == "DME" else datos["sva"][especie]["Cp_R"]
    delta = np.array([propia[c] for c in "ABCD"], dtype=float)
    for elemento, coef in FORMACION[especie].items():
        cp = datos["sva"][elemento]["Cp_R"]
        delta -= coef * np.array([cp[c] for c in "ABCD"], dtype=float)
    return delta


def formacion_ec_13_18(T, Hf298, Gf298, dA, dB, dC, dD):
    """ΔG°f(T) y ΔH°f(T) [J/mol] con la ec. 13.18 de SVA:

        ΔG°/RT = (ΔG°298 − ΔH°298)/(R T0) + ΔH°298/(R T) + ICPH/T − ICPS
        ΔH°(T) = ΔH°298 + R · ICPH
    """
    idh = icph(T, dA, dB, dC, dD)
    ids = icps(T, dA, dB, dC, dD)
    dG_RT = (Gf298 - Hf298) / (R_J * T0) + Hf298 / (R_J * T) + idh / T - ids
    return dG_RT * R_J * T, Hf298 + R_J * idh


def formacion_298(datos, especie):
    """(ΔH°f,298, ΔG°f,298) [J/mol] de CH3OH (SVA) o DME (NIST y Chao)."""
    fuente = datos["dme"] if especie == "DME" else datos["sva"][especie]
    return float(fuente["Hf298"]), float(fuente["Gf298"])


def propiedades_formacion(datos, T):
    """ΔG°f(T) y ΔH°f(T) [J/mol] de las 6 especies, en el orden de `especies`.

    CO, CO2, H2O, H2: JANAF (tabulado o interpolado).
    CH3OH, DME: reacción de formación integrada con la ec. 13.18.
    Devuelve (dGf, dHf, interpolado); `interpolado` es True si T no es un
    punto de la malla de JANAF."""
    especies = datos["especies"]
    dGf = np.zeros(len(especies))
    dHf = np.zeros(len(especies))
    interpolado = False
    for i, sp in enumerate(especies):
        if sp in ESPECIES_JANAF:
            g, interp_g = interpolar_tabla(datos["janaf"][sp]["dGf_kJ"], T)
            h, interp_h = interpolar_tabla(datos["janaf"][sp]["dHf_kJ"], T)
            dGf[i], dHf[i] = 1000.0 * g, 1000.0 * h
            interpolado = interpolado or interp_g or interp_h
        else:
            Hf298, Gf298 = formacion_298(datos, sp)
            dGf[i], dHf[i] = formacion_ec_13_18(T, Hf298, Gf298,
                                                *delta_cp_formacion(datos, sp))
    return dGf, dHf, interpolado


# ---- comprobaciones de los datos del DME (el JSON pide rehacerlas) ----------

def ajuste_cp_dme(datos):
    """Rehace el ajuste Cp/R = A + B T + C T² a la tabla de Chao (6 puntos).
    Devuelve (A, B, C) y el error máximo del ajuste en J/(mol K)."""
    T = np.array(datos["dme"]["Cp_tabla"]["T_K"], dtype=float)
    cp = np.array(datos["dme"]["Cp_tabla"]["Cp_J_molK"], dtype=float)
    C, B, A = np.polyfit(T, cp / R_J, 2)
    error = np.abs(R_J * (A + B * T + C * T ** 2) - cp).max()
    return (A, B, C), float(error)


def gf298_dme(datos):
    """ΔG°f,298 del DME = ΔH°f − T0 ΔS°f, con S° de Chao y de JANAF  [J/mol]."""
    S_elementos = datos["janaf"]["entropias_elementos_298"]
    dS = datos["dme"]["S298"] - sum(coef * S_elementos[el]["S"]
                                    for el, coef in FORMACION["DME"].items())
    return datos["dme"]["Hf298"] - T0 * dS


def dgf_dme_directo(datos, T):
    """ΔG°f(T) del DME sin el ajuste de Cp: con H°(T) − H°(0) y S° de la tabla
    de Chao y con H − H(Tr) y S de los elementos de JANAF  [J/mol].
    Solo para validar; T debe estar en `tabla_Chao_para_validar`."""
    chao = datos["dme"]["tabla_Chao_para_validar"]
    elementos = datos["janaf"]["elementos_para_validar"]
    k = chao["T_K"].index(T)
    k_el = elementos["T_K"].index(T)
    dH = datos["dme"]["Hf298"] + chao["H_menos_H0"][k] - chao["H_menos_H0"][0]
    dS = chao["S"][k]
    for el, coef in FORMACION["DME"].items():
        dH -= coef * 1000.0 * elementos[el]["H_menos_H298_kJ"][k_el]
        dS -= coef * elementos[el]["S"][k_el]
    return dH - T * dS


# ════════════════════════════════════════════════════════════════════════════
# 3. Constantes de equilibrio
# ════════════════════════════════════════════════════════════════════════════

def constantes_equilibrio(datos, T):
    """ΔG°_j, ΔH°_j [J/mol], ln K_j y K_j de las tres reacciones a T.

    ΔG°_j = Σ_i ν_ij ΔG°f,i(T)      K_j = exp(−ΔG°_j / (R T))
    Devuelve un diccionario con dGf, dHf (por especie), dG, dH, lnK, K (por
    reacción) e `interpolado`."""
    nu = matriz_nu(datos)
    dGf, dHf, interpolado = propiedades_formacion(datos, T)
    dG = nu.T @ dGf
    dH = nu.T @ dHf
    lnK = -dG / (R_J * T)
    return {"T": T, "dGf": dGf, "dHf": dHf, "dG": dG, "dH": dH,
            "lnK": lnK, "K": np.exp(lnK), "interpolado": interpolado}


# ════════════════════════════════════════════════════════════════════════════
# 4. Peng–Robinson: coeficientes de fugacidad en la mezcla (k_ij = 0)
# ════════════════════════════════════════════════════════════════════════════

def pr_puros(T, Tc, Pc, omega):
    """a_i(T) [cm⁶ bar/mol²] y b_i [cm³/mol] de cada especie pura."""
    kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega ** 2
    alfa = (1.0 + kappa * (1.0 - np.sqrt(T / Tc))) ** 2
    a = 0.45724 * R_CM3 ** 2 * Tc ** 2 / Pc * alfa
    b = 0.07780 * R_CM3 * Tc / Pc
    return a, b


def pr_raices(A, B):
    """Raíces reales mayores que B de
    Z³ − (1 − B) Z² + (A − 3B² − 2B) Z − (A B − B² − B³) = 0, de menor a mayor."""
    raices = np.roots([1.0, -(1.0 - B), A - 3.0 * B ** 2 - 2.0 * B,
                       -(A * B - B ** 2 - B ** 3)])
    reales = raices.real[np.abs(raices.imag) < 1e-9]
    return np.sort(reales[reales > B])


def pr_phi(y, T, P, Tc, Pc, omega):
    """Coeficientes de fugacidad φ̂_i de Peng–Robinson en la mezcla de
    composición y, a T y P. Se toma la raíz mayor (vapor).
    Devuelve (phi, Z, n_raices); n_raices = raíces reales mayores que B."""
    a_i, b_i = pr_puros(T, Tc, Pc, omega)
    raiz_a = np.sqrt(a_i)
    suma = y @ raiz_a                       # Σ_j y_j √a_j
    a = suma ** 2                           # Σ_i Σ_j y_i y_j √(a_i a_j)
    b = y @ b_i
    A = a * P / (R_CM3 * T) ** 2
    B = b * P / (R_CM3 * T)
    raices = pr_raices(A, B)
    Z = raices[-1]
    r2 = np.sqrt(2.0)
    ln_phi = (b_i / b * (Z - 1.0) - np.log(Z - B)
              - A / (2.0 * r2 * B) * (2.0 * raiz_a * suma / a - b_i / b)
              * np.log((Z + (1.0 + r2) * B) / (Z + (1.0 - r2) * B)))
    return np.exp(ln_phi), float(Z), len(raices)


def coeficientes_fugacidad(y, T, P, crit, modelo):
    """(phi, Z, n_raices) según el modelo: "ideal" (φ̂ = 1, Z = 1) o "PR"."""
    if modelo == "ideal":
        return np.ones(len(y)), 1.0, 1
    if modelo == "PR":
        return pr_phi(y, T, P, *crit)
    raise ValueError(f"modelo desconocido: {modelo!r} (usa 'ideal' o 'PR')")


# ════════════════════════════════════════════════════════════════════════════
# 5. Balances molares y solución numérica
# ════════════════════════════════════════════════════════════════════════════

def moles(xi, n0, nu):
    """n_i = n_i,0 + Σ_j ν_ij ξ_j."""
    return n0 + nu @ xi


def residuales(xi, n0, nu, lnK, T, P, P0, crit, modelo):
    """r_j = Σ_i ν_ij ln( y_i φ̂_i P / P° ) − ln K_j, uno por reacción.

    Fuera de la región física (alguna n_i ≤ 0) no hay logaritmo: se devuelve
    un valor grande para que el solver rechace ese paso."""
    n = moles(xi, n0, nu)
    if n.min() <= 0.0:
        return np.full(nu.shape[1], 1e6 * (1.0 - n.min()))
    y = n / n.sum()
    phi, _, _ = coeficientes_fugacidad(y, T, P, crit, modelo)
    return nu.T @ np.log(y * phi * P / P0) - lnK


def jacobiano(xi, n0, nu, lnK, T, P, P0, crit, modelo):
    """∂r_j/∂ξ_k = Σ_i ν_ij ν_ik / n_i − δ_j δ_k / n_total + Σ_i ν_ij ∂ln φ̂_i/∂ξ_k.

    La parte de gas ideal es exacta. La de φ̂ (solo PR) se obtiene por
    diferencias centrales de ln φ̂, que es suave aunque alguna n_i sea traza.
    Con el jacobiano por diferencias de r el solver se atora cuando una
    especie es traza (P baja): el paso de la diferencia se sale de n_i > 0."""
    n = moles(xi, n0, nu)
    n_total = n.sum()
    delta = nu.sum(axis=0)
    J = nu.T @ (nu / n[:, None]) - np.outer(delta, delta) / n_total
    if modelo == "PR":
        h = 1e-6 * n_total
        for k in range(nu.shape[1]):
            mas, menos = n + h * nu[:, k], n - h * nu[:, k]
            phi_mas = pr_phi(mas / mas.sum(), T, P, *crit)[0]
            phi_menos = pr_phi(menos / menos.sum(), T, P, *crit)[0]
            J[:, k] += nu.T @ (np.log(phi_mas / phi_menos) / (2.0 * h))
    return J


def caja_de_avances(n0, datos):
    """Caja que contiene todos los avances factibles: ningún avance puede
    mover más carbono del que hay. Devuelve (minimos, maximos) de ξ1, ξ2, ξ3."""
    sp = datos["especies"]
    carbono = float(matriz_atomos(datos)[0] @ n0)
    minimos = np.array([-carbono, -carbono, -n0[sp.index("DME")]])
    maximos = np.array([n0[sp.index("CO")], n0[sp.index("CO2")], carbono / 2.0])
    return minimos, maximos


def puntos_factibles(n0, nu, datos, cuantos, semilla):
    """`cuantos` vectores ξ al azar con todas las n_i > 0 (muestreo uniforme
    en la caja de avances, descartando los que no cumplen). Con un margen:
    n_i > 0.001 · n_total,0, para no arrancar pegado a la frontera."""
    rng = np.random.default_rng(semilla)
    minimos, maximos = caja_de_avances(n0, datos)
    margen = 1e-3 * n0.sum()
    puntos = []
    while len(puntos) < cuantos:
        xi = minimos + (maximos - minimos) * rng.random(3)
        if moles(xi, n0, nu).min() > margen:
            puntos.append(xi)
    return np.array(puntos)


def punto_inicial(n0, nu, datos):
    """Punto inicial sin adivinar: el promedio de 200 puntos factibles. La
    región factible es convexa, así que el promedio también es factible y
    queda lejos de la frontera."""
    return puntos_factibles(n0, nu, datos, 200, semilla=0).mean(axis=0)


def resolver(n0, nu, lnK, T, P, crit, modelo, xi0, P0=1.0):
    """Resuelve r(ξ) = 0 con scipy.optimize.least_squares desde xi0.

    Devuelve un diccionario: xi, n, y, n_total, phi, Z, n_raices, Kphi,
    r_max (máx |r_j|) y `converge` (r_max < 1e-8 y todas las n_i > 0)."""
    sol = least_squares(residuales, xi0, jac=jacobiano,
                        args=(n0, nu, lnK, T, P, P0, crit, modelo), method="trf",
                        ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=2000)
    xi = sol.x
    n = moles(xi, n0, nu)
    y = n / n.sum()
    phi, Z, n_raices = coeficientes_fugacidad(y, T, P, crit, modelo)
    r_max = float(np.abs(sol.fun).max())
    return {"modelo": modelo, "T": T, "P": P, "n0": n0, "xi": xi, "n": n, "y": y,
            "n_total": float(n.sum()), "phi": phi, "Z": Z, "n_raices": n_raices,
            "Kphi": np.exp(nu.T @ np.log(phi)), "r_max": r_max,
            "converge": bool(r_max < 1e-8 and n.min() > 0.0), "nfev": int(sol.nfev)}


def resolver_caso(datos, n0, T, P, lnK=None):
    """Resuelve un caso con los dos modelos. Primero el gas ideal desde
    `punto_inicial`; su solución es el punto inicial de Peng–Robinson.
    Devuelve (ideal, pr)."""
    nu = matriz_nu(datos)
    crit = criticas(datos)
    P0 = datos["_meta"]["presion_estandar_bar"]
    if lnK is None:
        lnK = constantes_equilibrio(datos, T)["lnK"]
    ideal = resolver(n0, nu, lnK, T, P, crit, "ideal", punto_inicial(n0, nu, datos), P0)
    pr = resolver(n0, nu, lnK, T, P, crit, "PR", ideal["xi"], P0)
    return ideal, pr


def unicidad(datos, n0, T, P, lnK, modelo, cuantos=8, semilla=1):
    """Resuelve desde `cuantos` puntos iniciales al azar y factibles.
    Devuelve (soluciones ξ [cuantos × 3], peor máx |r_j|)."""
    nu = matriz_nu(datos)
    crit = criticas(datos)
    P0 = datos["_meta"]["presion_estandar_bar"]
    soluciones, peor = [], 0.0
    for xi0 in puntos_factibles(n0, nu, datos, cuantos, semilla):
        res = resolver(n0, nu, lnK, T, P, crit, modelo, xi0, P0)
        soluciones.append(res["xi"])
        peor = max(peor, res["r_max"])
    return np.array(soluciones), peor


# ════════════════════════════════════════════════════════════════════════════
# 6. Indicadores
# ════════════════════════════════════════════════════════════════════════════

def indicadores(datos, n0, n):
    """Conversiones, rendimientos y selectividades de un caso.

    X_CO   = (n_CO,0 − n_CO)/n_CO,0          X_CO2 = (n_CO2,0 − n_CO2)/n_CO2,0
    Y_MeOH = n_MeOH/(n_CO,0 + n_CO2,0)       Y_DME = 2 n_DME/(n_CO,0 + n_CO2,0)
    S_i    = n_i/(n_MeOH + n_DME + n_H2O)    i = MeOH, DME, H2O
    S_DME^C = 2 n_DME/(n_MeOH + 2 n_DME)     (base carbono)
    X_CO2 puede ser negativa: se forma CO2 (R2 en reversa)."""
    sp = datos["especies"]
    co, co2 = sp.index("CO"), sp.index("CO2")
    meoh, h2o, dme = sp.index("CH3OH"), sp.index("H2O"), sp.index("DME")
    carbono_alimentado = n0[co] + n0[co2]
    productos = n[meoh] + n[dme] + n[h2o]
    return {"X_CO": (n0[co] - n[co]) / n0[co],
            "X_CO2": (n0[co2] - n[co2]) / n0[co2],
            "Y_MeOH": n[meoh] / carbono_alimentado,
            "Y_DME": 2.0 * n[dme] / carbono_alimentado,
            "S_MeOH": n[meoh] / productos,
            "S_DME": n[dme] / productos,
            "S_H2O": n[h2o] / productos,
            "S_DME_C": 2.0 * n[dme] / (n[meoh] + 2.0 * n[dme]),
            "n_MeOH": n[meoh], "n_DME": n[dme]}


# ════════════════════════════════════════════════════════════════════════════
# 7. Indicador de condensación (aproximado)
# ════════════════════════════════════════════════════════════════════════════

def psat_antoine(datos, especie, T):
    """Psat [bar] con log10(Psat) = A − B/(T + C) y si T está en el intervalo
    de validez del Antoine. Devuelve (Psat, dentro_del_intervalo)."""
    c = datos["antoine_nist"][especie]
    psat = 10.0 ** (c["A"] - c["B"] / (T + c["C"]))
    return psat, bool(c["T_min"] <= T <= c["T_max"])


def indicador_condensacion(datos, y, T, P):
    """D = Σ y_i P / Psat_i(T) sobre metanol y agua, solo si T < Tc,i.

    D ≥ 1 indica posible fase líquida. Es un criterio aproximado (Raoult,
    líquido ideal), no un cálculo de dos fases.
    Devuelve (D, detalle); detalle = lista de diccionarios por especie con
    `aplica` (T < Tc), Psat, `en_intervalo` y su término de D."""
    sp = datos["especies"]
    D, detalle = 0.0, []
    for especie in CONDENSABLES:
        Tc = datos["criticas"][especie]["Tc"]
        fila = {"especie": especie, "aplica": bool(T < Tc), "Psat": float("nan"),
                "en_intervalo": True, "termino": 0.0}
        if fila["aplica"]:
            fila["Psat"], fila["en_intervalo"] = psat_antoine(datos, especie, T)
            fila["termino"] = float(y[sp.index(especie)] * P / fila["Psat"])
            D += fila["termino"]
        detalle.append(fila)
    return D, detalle
