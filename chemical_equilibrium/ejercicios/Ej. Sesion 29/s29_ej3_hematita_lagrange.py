"""Sesión 29, Ejercicio 3 — Reducción de hematita con H2: multiplicadores de
Lagrange con sólidos puros, a 1000 K y 1 bar.

Gas ideal H2 + H2O; sólidos puros candidatos Fe, FeO, Fe3O4 y Fe2O3. Casos:
  A) 1 Fe2O3 + 10 H2              (el "último caso" de S29, resuelto a mano en clase)
  B) 1 Fe2O3 + 12 H2 + 0.50 H2O   (Ejercicio 3)
  C) 1 Fe2O3 +  6 H2 + 0.50 H2O   (Ejercicio 3, repetición)

Datos: ΔG°f(1000 K) de data/janaf_dgf.json (NIST-JANAF): Fe(s) Fe-003 (ref),
FeO(s) Fe-018 (cr), Fe2O3(s) Fe-030, Fe3O4(s) Fe-032 y H2O H-064. Se usa
FeO(cr), como en clase; no la wustita Fe0.947O (Fe-001). R = 8.314 J/(mol·K).

core.gibbs.minimizar_gibbs no aplica tal cual: el Fe no está en ninguna especie
gaseosa y la alimentación trae un sólido. Se resuelve aquí, como se hizo a mano:
  1. Supuesto Fe + FeO. Ecuaciones de Lagrange:
       H2 : ln y_H2 + 2·λ_H/RT = 0
       H2O: ΔG°_H2O/RT + ln y_H2O + 2·λ_H/RT + λ_O/RT = 0
       FeO: ΔG°_FeO + λ_Fe + λ_O = 0
       Fe : λ_Fe = 0
     con y_H2 + y_H2O = 1.
  2. Moles con los balances de H, O y Fe; factibilidad (todo n ≥ 0) y
     metalización M = 100·n_Fe / (mol de átomos de Fe alimentados).
  3. D_s = ΔG°_s + Σ a_sj·λ_j de hematita y magnetita
     (D > 0 ausencia estable, D < 0 aparece, D = 0 coexistencia).
  4. Conjunto real: se recorren los conjuntos de 1 y 2 sólidos y se toma el que
     cumple n ≥ 0 y D ≥ 0 en todos los ausentes.
  5. Verificación independiente: minimización directa de G con los 4 sólidos
     como variables ≥ 0, balances de átomos y residuos de Lagrange.

Al correrse como programa guarda en salidas/resultados.db (core/resultados_db.py)
el equilibrio real de cada caso, variante "equilibrio": gas, los 4 sólidos
(fase "solido", n = 0 si no está), λ de Fe, O y H, e indicadores M (%) y D_Fe,
D_FeO, D_Fe3O4 y D_Fe2O3 (J/mol). El supuesto Fe + FeO, cuando no es factible
(caso C), va como variante "supuesto_Fe_FeO" con factible = 0 y sin M. La
columna phi queda en NULL: el gas es ideal y el ejercicio no calcula φ.
"""

import itertools
import pathlib
import sys
from math import exp, log

RAIZ = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "core").is_dir())
sys.path.insert(0, str(RAIZ))  # raíz del proyecto
import core.entorno  # noqa: F401

import numpy as np
from scipy.optimize import minimize

from core.gibbs import cargar_dgf
from core.reactions import parse_formula
from core.thermo import R_J

# ══════════════════════════ DATOS (edítalos aquí) ═════════════════════════
T = 1000.0                                           # K
P, P0 = 1.0, 1.0                                     # bar
GAS = ["H2", "H2O"]
SOLIDOS = ["Fe(s)", "FeO(s)", "Fe3O4(s)", "Fe2O3(s)"]    # sólidos puros candidatos
NOMBRE = {"Fe(s)": "hierro", "FeO(s)": "FeO", "Fe3O4(s)": "magnetita",
          "Fe2O3(s)": "hematita"}
ELEMENTOS = ["Fe", "O", "H"]
SUPUESTO = ["Fe(s)", "FeO(s)"]                       # como en clase
CASOS = {"A": {"Fe2O3(s)": 1.0, "H2": 10.0},
         "B": {"Fe2O3(s)": 1.0, "H2": 12.0, "H2O": 0.50},
         "C": {"Fe2O3(s)": 1.0, "H2": 6.0, "H2O": 0.50}}
TEXTO_CASO = {"A": "1 Fe2O3 + 10 H2", "B": "1 Fe2O3 + 12 H2 + 0.50 H2O",
              "C": "1 Fe2O3 + 6 H2 + 0.50 H2O"}

DGF, FUENTES = cargar_dgf(GAS + SOLIDOS, T)          # J/mol, JANAF
RT = R_J * T                                         # J/mol
ATOMOS = {sp: parse_formula(sp.replace("(s)", "")) for sp in GAS + SOLIDOS}
TOL_N, TOL_D = 1e-9, 1e-6                            # mol y J/mol


def titulo(t: str) -> None:
    print(f"\n{'=' * 96}\n{t}\n{'=' * 96}")


def corto(sp: str) -> str:
    return sp.replace("(s)", "")


def atomos_alimentados(alim: dict) -> dict:
    return {el: sum(ATOMOS[sp].get(el, 0) * n for sp, n in alim.items())
            for el in ELEMENTOS}


def lectura(D: float) -> str:
    if D > TOL_D:
        return "D > 0: ausencia estable"
    return "D < 0: aparece" if D < -TOL_D else "D = 0: coexistencia"


# %% Lagrange con un conjunto dado de sólidos presentes (1 o 2)
def resolver_conjunto(solidos, alim) -> dict:
    """Gas H2 + H2O en equilibrio con los sólidos de `solidos`, como a mano.

    Dos sólidos: sus dos condiciones ΔG°_s + a_Fe·λ_Fe + a_O·λ_O = 0 fijan λ_Fe
    y λ_O; λ_O fija y_H2O/y_H2; los balances dan los moles.
    Un sólido: los balances de Fe y O fijan los moles; el gas da λ_O y λ_H, y la
    condición del sólido da λ_Fe.
    Devuelve λ (J/mol), y, n, D_s de los cuatro sólidos, `factible` (todo n ≥ 0)
    y `cumple` (factible y D ≥ 0 en los ausentes)."""
    solidos = list(solidos)
    b = atomos_alimentados(alim)
    n_gas = b["H"] / 2.0                 # H2 y H2O llevan 2 H; los sólidos, ninguno
    a_fe = [ATOMOS[s].get("Fe", 0) for s in solidos]
    a_o = [ATOMOS[s].get("O", 0) for s in solidos]
    dg_h2o = DGF["H2O"] - DGF["H2"]
    out = {"solidos": solidos, "b": b, "lam": None, "y": None, "D": None}
    if len(solidos) == 2:
        lam_fe, lam_o = np.linalg.solve(np.array([a_fe, a_o], float).T,
                                        [-DGF[s] for s in solidos])
        razon = exp(-(dg_h2o + lam_o) / RT)              # y_H2O / y_H2
        y = {"H2": 1.0 / (1.0 + razon), "H2O": razon / (1.0 + razon)}
        n = {sp: y[sp] * n_gas for sp in GAS}
        ns = np.linalg.solve(np.array([a_fe, a_o], float),
                             [b["Fe"], b["O"] - n["H2O"]])
    else:
        ns = np.array([b["Fe"] / a_fe[0]])
        n = {"H2O": b["O"] - a_o[0] * ns[0]}
        n["H2"] = n_gas - n["H2O"]
        if min(n.values()) <= 0:                         # sin gas positivo no hay ln y
            out.update(n=n, n_s=dict(zip(solidos, map(float, ns))), factible=False,
                       cumple=False,
                       motivo=f"n_{min(n, key=n.get)} = {min(n.values()):.4f} ≤ 0")
            return out
        y = {sp: n[sp] / n_gas for sp in GAS}
        lam_o = -dg_h2o - RT * log(y["H2O"] / y["H2"])
        lam_fe = (-DGF[solidos[0]] - a_o[0] * lam_o) / a_fe[0]
    lam_h = -(DGF["H2"] + RT * log(y["H2"] * P / P0)) / 2.0
    lam = {"Fe": float(lam_fe) + 0.0, "O": float(lam_o) + 0.0, "H": float(lam_h) + 0.0}  # sin −0.0
    n_s = {s: 0.0 for s in SOLIDOS}
    n_s.update(zip(solidos, map(float, ns)))
    D = {s: 0.0 if s in solidos else
         DGF[s] + sum(c * lam[el] for el, c in ATOMOS[s].items()) for s in SOLIDOS}
    ausentes = {s: D[s] for s in SOLIDOS if s not in solidos}
    n_min = min([n[sp] for sp in GAS] + [n_s[s] for s in solidos])
    s_min = min(ausentes, key=ausentes.get)
    if n_min < -TOL_N:
        negativo = min(solidos, key=lambda s: n_s[s])
        motivo = f"n_{corto(negativo)} = {n_s[negativo]:.4f} < 0"
    elif ausentes[s_min] < -TOL_D:
        motivo = f"D_{corto(s_min)} = {ausentes[s_min]:.0f} < 0"
    else:
        motivo = "n ≥ 0 y D ≥ 0"
    residuos = [DGF[sp] / RT + log(y[sp] * P / P0)
                + sum(c * lam[el] for el, c in ATOMOS[sp].items()) / RT for sp in GAS]
    residuos += [(DGF[s] + sum(c * lam[el] for el, c in ATOMOS[s].items())) / RT
                 for s in solidos]
    out.update(lam=lam, y=y, n=n, n_s=n_s, D=D, D_min=(s_min, ausentes[s_min]),
               factible=n_min >= -TOL_N,
               cumple=n_min >= -TOL_N and ausentes[s_min] >= -TOL_D, motivo=motivo,
               M=100.0 * n_s["Fe(s)"] / b["Fe"],
               G_RT=sum(n[sp] * (DGF[sp] / RT + log(y[sp] * P / P0)) for sp in GAS)
               + sum(n_s[s] * DGF[s] / RT for s in SOLIDOS),
               residuo=max(abs(r) for r in residuos))
    return out


CONJUNTOS = ([[s] for s in SOLIDOS]
             + [list(c) for c in itertools.combinations(SOLIDOS, 2)])


def buscar_conjunto_real(alim):
    """Recorre los conjuntos de 1 y 2 sólidos; devuelve (todos, los que cumplen)."""
    todos = [resolver_conjunto(c, alim) for c in CONJUNTOS]
    return todos, [r for r in todos if r["cumple"]]


# %% Verificación independiente: minimización directa de G
ESPECIES_MIN = GAS + SOLIDOS
A_EL = np.array([[ATOMOS[sp].get(el, 0) for sp in ESPECIES_MIN] for el in ELEMENTOS],
                dtype=float)
G0_RT = np.array([DGF[sp] for sp in ESPECIES_MIN]) / RT
N_ARRANQUES = 10


def _G_RT(x):
    gas = x[:2]
    return float(gas @ (G0_RT[:2] + np.log(gas / gas.sum()) + log(P / P0))
                 + x[2:] @ G0_RT[2:])


def _grad(x):
    gas = x[:2]
    return np.concatenate([G0_RT[:2] + np.log(gas / gas.sum()) + log(P / P0),
                           G0_RT[2:]])


def minimizar_G_directo(alim, semilla: int = 0) -> dict:
    """min G/RT sobre n = (H2, H2O, Fe, FeO, Fe3O4, Fe2O3) con A n = b, gas > 0 y
    sólidos ≥ 0 (SLSQP, varios arranques). No usa el supuesto ni la búsqueda."""
    n0 = np.array([alim.get(sp, 0.0) for sp in ESPECIES_MIN])
    b = A_EL @ n0
    rng = np.random.default_rng(semilla)
    arranques = ([np.full(len(ESPECIES_MIN), 0.5), np.maximum(n0, 1e-3)]
                 + [rng.uniform(0.05, 3.0, len(ESPECIES_MIN))
                    for _ in range(N_ARRANQUES - 2)])
    buenos = []
    for x0 in arranques:
        r = minimize(_G_RT, x0, jac=_grad, method="SLSQP",
                     bounds=[(1e-12, None)] * 2 + [(0.0, None)] * 4,
                     constraints=[{"type": "eq", "fun": lambda x: A_EL @ x - b,
                                   "jac": lambda x: A_EL}],
                     options={"ftol": 1e-13, "maxiter": 2000})
        if r.success and np.abs(A_EL @ r.x - b).max() < 1e-9:
            buenos.append(r)
    if not buenos:
        raise RuntimeError("la minimización directa de G no convergió")
    mejor = min(buenos, key=lambda r: r.fun)
    x = mejor.x
    n = dict(zip(ESPECIES_MIN, map(float, x)))
    presentes = [s for s in SOLIDOS if n[s] > 1e-6]
    y = {sp: n[sp] / (n["H2"] + n["H2O"]) for sp in GAS}
    # λ por mínimos cuadrados con las condiciones de las especies presentes
    filas = [[ATOMOS[sp].get(el, 0) for el in ELEMENTOS] for sp in GAS + presentes]
    rhs = ([-(DGF[sp] + RT * log(y[sp] * P / P0)) for sp in GAS]
           + [-DGF[s] for s in presentes])
    lam_v = np.linalg.lstsq(np.array(filas, float), np.array(rhs), rcond=None)[0]
    lam = dict(zip(ELEMENTOS, map(float, lam_v)))
    D = {s: DGF[s] + sum(c * lam[el] for el, c in ATOMOS[s].items()) for s in SOLIDOS}
    return {"n": n, "y": y, "presentes": presentes, "lam": lam, "D": D,
            "G_RT": float(mejor.fun), "balance": float(np.abs(A_EL @ x - b).max()),
            "residuo": float(np.abs(np.array(filas, float) @ lam_v - rhs).max()) / RT,
            "convergieron": len(buenos),
            "al_minimo": sum(abs(r.fun - mejor.fun) < 1e-9 for r in buenos)}


# %% Cálculo de los tres casos
SUP, BUSQUEDA, REAL, MIN_G = {}, {}, {}, {}
for caso, alim in CASOS.items():
    SUP[caso] = resolver_conjunto(SUPUESTO, alim)
    BUSQUEDA[caso], cumplen = buscar_conjunto_real(alim)
    if len(cumplen) != 1:
        raise RuntimeError(f"caso {caso}: {len(cumplen)} conjuntos cumplen n ≥ 0 y D ≥ 0")
    REAL[caso] = cumplen[0]
    MIN_G[caso] = minimizar_G_directo(alim)
S0 = SUP["A"]                    # λ y y_i del supuesto: iguales en los tres casos

# %% Salida
titulo(f"Datos: ΔG°f a {T:g} K (J/mol), P = {P:g} bar")
for sp in GAS + SOLIDOS:
    print(f"{sp:<10}{DGF[sp]:>10.0f}   {FUENTES[sp]}")
print(f"R = {R_J} J/(mol·K), RT = {RT:.1f} J/mol. FeO(s) es FeO(cr), Fe-018; no la wustita "
      "Fe0.947O (Fe-001).")
print("Casos: " + "; ".join(f"{c}) {t}" for c, t in TEXTO_CASO.items()))

titulo("1. Supuesto Fe + FeO: ecuaciones de Lagrange")
print("  H2 : ln y_H2 + 2·λ_H/RT = 0")
print("  H2O: ΔG°_H2O/RT + ln y_H2O + 2·λ_H/RT + λ_O/RT = 0")
print("  FeO: ΔG°_FeO + λ_Fe + λ_O = 0")
print("  Fe : λ_Fe = 0")
print("  y_H2 + y_H2O = 1")
print("Con dos sólidos, λ y y_i no dependen de la alimentación: son los mismos en A, B y C.")
print(f"{'':<8}{'J/mol':>14}{'λ/RT':>12}")
for el in ELEMENTOS:
    print(f"{'λ_' + el:<8}{S0['lam'][el] + 0.0:>14.3f}{S0['lam'][el] / RT + 0.0:>12.6f}")
print(f"y_H2O/y_H2 = exp[−(ΔG°_H2O + λ_O)/RT] = {S0['y']['H2O'] / S0['y']['H2']:.6f}")
print(f"y_H2 = {S0['y']['H2']:.6f}, y_H2O = {S0['y']['H2O']:.6f}")

titulo("2. Supuesto Fe + FeO: moles con los balances de H, O y Fe, factibilidad y metalización")
print("H: 2·n_H2 + 2·n_H2O = b_H;  O: n_H2O + n_FeO = b_O;  Fe: n_Fe + n_FeO = b_Fe")
print("M = 100·n_Fe / b_Fe (b_Fe = mol de átomos de Fe alimentados)")
print(f"{'caso':<6}{'b_H':>6}{'b_O':>6}{'b_Fe':>6}{'n_H2':>11}{'n_H2O':>10}{'n_FeO':>10}"
      f"{'n_Fe':>10}{'M (%)':>9}   factibilidad (todo n ≥ 0)")
for caso, s in SUP.items():
    b = s["b"]
    fact = "factible" if s["factible"] else f"NO factible: {s['motivo']}"
    m_txt = f"{s['M']:.3f}" if s["factible"] else "—"
    print(f"{caso:<6}{b['H']:>6g}{b['O']:>6g}{b['Fe']:>6g}{s['n']['H2']:>11.6f}"
          f"{s['n']['H2O']:>10.6f}{s['n_s']['FeO(s)']:>10.6f}{s['n_s']['Fe(s)']:>10.6f}"
          f"{m_txt:>9}   {fact}")

titulo("3. D_s = ΔG°_s + Σ a_sj·λ_j con los λ del supuesto Fe + FeO (J/mol)")
print("Lectura de la diapositiva: D > 0 ausencia estable, D < 0 aparece, D = 0 coexistencia.")
for s in ("Fe2O3(s)", "Fe3O4(s)"):
    a = ATOMOS[s]
    print(f"{NOMBRE[s]:<10}{corto(s):<6} D = {DGF[s]:.0f} + {a['Fe']}·λ_Fe + {a['O']}·λ_O"
          f" = {S0['D'][s]:>9.3f}   {lectura(S0['D'][s])}")
print("Son los mismos en A, B y C, porque solo dependen de los λ.")

titulo("4. Conjunto real de sólidos: conjuntos de 1 y 2 sólidos con n ≥ 0 y D ≥ 0 en los ausentes")
for caso in CASOS:
    s, real = SUP[caso], REAL[caso]
    print(f"\nCaso {caso}: {TEXTO_CASO[caso]}")
    if s["cumple"]:
        print("El supuesto Fe + FeO es factible (todo n ≥ 0) y D ≥ 0 en hematita y magnetita: "
              "es el equilibrio.")
    else:
        print(f"El supuesto Fe + FeO NO es factible: {s['motivo']}. Se busca el conjunto real.")
    print(f"{'conjunto':<16}{'n_H2':>9}{'n_H2O':>9}" + "".join(f"{'n_' + corto(x):>10}" for x in SOLIDOS)
          + f"{'mín D ausentes (J/mol)':>26}   cumple")
    for r in BUSQUEDA[caso]:
        fila = f"{' + '.join(corto(x) for x in r['solidos']):<16}{r['n']['H2']:>9.4f}{r['n']['H2O']:>9.4f}"
        fila += "".join(f"{r['n_s'][x]:>10.4f}" if x in r["solidos"] else f"{'—':>10}"
                        for x in SOLIDOS)
        if r["D"] is None:
            fila += f"{'—':>26}"
        else:
            sp, d = r["D_min"]
            fila += f"{f'{d:.0f} ({corto(sp)})':>26}"
        print(fila + f"   {'SÍ' if r['cumple'] else 'NO'}: {r['motivo']}")
    print(f"Conjunto real: {' + '.join(corto(x) for x in real['solidos'])}. Equilibrio completo:")
    print("  " + ",  ".join(f"λ_{el} = {real['lam'][el] + 0.0:.3f} J/mol (λ/RT = "
                            f"{real['lam'][el] / RT + 0.0:.6f})" for el in ELEMENTOS))
    print("  gas:     " + ",  ".join(f"n_{sp} = {real['n'][sp]:.6f} mol (y = {real['y'][sp]:.6f})"
                                    for sp in GAS))
    print("  sólidos: " + ",  ".join(f"n_{corto(x)} = {real['n_s'][x]:.6f}" for x in SOLIDOS)
          + " mol")
    print(f"  metalización M = 100·{real['n_s']['Fe(s)']:.6f}/{real['b']['Fe']:g} = {real['M']:.3f} %")
    print("  D_s (J/mol): " + ";  ".join(
        f"{corto(x)} {real['D'][x]:.3f} ({'presente' if x in real['solidos'] else lectura(real['D'][x])})"
        for x in SOLIDOS))

titulo("5. Verificación independiente: minimización directa de G (SLSQP), 4 sólidos como variables ≥ 0")
for caso in CASOS:
    real, m = REAL[caso], MIN_G[caso]
    n_lag = {**real["n"], **real["n_s"]}
    print(f"\nCaso {caso}: {TEXTO_CASO[caso]}")
    print(f"{'especie':<10}{'Lagrange (mol)':>16}{'min G (mol)':>14}{'|Δn|':>11}")
    for sp in ESPECIES_MIN:
        print(f"{sp:<10}{n_lag[sp]:>16.6f}{m['n'][sp] + 0.0:>14.6f}{abs(n_lag[sp] - m['n'][sp]):>11.1E}")
    print(f"G/RT: Lagrange = {real['G_RT']:.9f}, min G = {m['G_RT']:.9f}; "
          f"{m['al_minimo']} de {N_ARRANQUES} arranques llegan a ese mínimo")
    print(f"sólidos presentes en min G: {' + '.join(corto(x) for x in m['presentes'])} "
          f"({'el mismo conjunto' if m['presentes'] == real['solidos'] else 'OTRO conjunto'})")
    print(f"balance de átomos (min G): máx |entra − sale| = {m['balance']:.1E} mol")
    print(f"ecuaciones de Lagrange: máx |residuo| = {real['residuo']:.1E} (paso 4) y "
          f"{m['residuo']:.1E} (composición de min G, λ por mínimos cuadrados)")
    print("λ de min G contra el paso 4 (J/mol): máx |Δλ| = "
          f"{max(abs(m['lam'][el] - real['lam'][el]) for el in ELEMENTOS):.1E}")
    print("D_s de los ausentes con los λ de min G (J/mol): " + ";  ".join(
        f"{corto(x)} {m['D'][x]:.3f}" for x in SOLIDOS if x not in m["presentes"]))

titulo("6. Resumen")
print(f"{'caso':<6}{'alimentación':<28}{'sólidos':<12}{'y_H2':>10}{'y_H2O':>10}{'n_Fe':>10}"
      f"{'n_FeO':>10}{'n_Fe3O4':>10}{'n_Fe2O3':>10}{'M (%)':>9}")
for caso in CASOS:
    r = REAL[caso]
    print(f"{caso:<6}{TEXTO_CASO[caso]:<28}{' + '.join(corto(x) for x in r['solidos']):<12}"
          f"{r['y']['H2']:>10.6f}{r['y']['H2O']:>10.6f}"
          + "".join(f"{r['n_s'][x]:>10.6f}" for x in SOLIDOS) + f"{r['M']:>9.3f}")

# %% Base de resultados (SQLite): solo al correrse como programa, no al importarse
if __name__ == "__main__":
    from core import resultados_db

    def guardar(db, caso: str, r: dict, variante: str) -> None:
        indicadores = {"D_" + corto(s): r["D"][s] for s in SOLIDOS}     # J/mol
        if r["factible"]:
            indicadores["M"] = r["M"]                                   # %; sin n ≥ 0 no se define
        db.guardar_corrida(caso, T_K=T, P_bar=P, n_total_gas=sum(r["n"].values()),
                           alimentacion=CASOS[caso], n_gas=r["n"], y=r["y"],
                           n_solidos=r["n_s"], lam_J_mol=r["lam"], indicadores=indicadores,
                           variante=variante, factible=r["factible"])

    EJERCICIO = pathlib.Path(__file__).stem
    guardadas = 0
    with resultados_db.reemplazar(EJERCICIO) as db:
        for caso in CASOS:
            guardar(db, caso, REAL[caso], "equilibrio")
            guardadas += 1
            if not SUP[caso]["factible"]:        # supuesto Fe + FeO descartado: otra variante
                guardar(db, caso, SUP[caso], "supuesto_Fe_FeO")
                guardadas += 1
    print(f"\nBase de resultados: {guardadas} corridas de {EJERCICIO} guardadas en "
          f"{resultados_db.RUTA_DB.relative_to(RAIZ)}")
