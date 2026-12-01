"""3er parcial práctico (Parte B, computadora) — PROBLEMA 3
Mezcla de pentanos en equilibrio a 800 K: multiplicadores de Lagrange, a 1 y 5 bar.

Alimentación: 0.60 mol de n-pentano y 0.40 mol de isopentano. Solo las siete
especies de la tabla, una fase gaseosa ideal, no se alimenta H2. Dos casos
independientes con la misma alimentación: P = 1 bar y P = 5 bar (P° = 1 bar).

a) Balances atómicos; moles y fracciones mol de las 7 especies a ambas presiones.
b) Por presión: % del carbono alimentado en hidrocarburos con al menos un C=C y %
   en moléculas cíclicas.
c) Producción de H2 al subir la presión y Le Chatelier.

Datos: ΔG° a 800 K de la maestra, tal cual (no JANAF ni SVA). R = 8.314 J/(mol·K).

core.gibbs.minimizar_gibbs no aplica tal cual: obtiene los átomos del nombre de la
especie (parse_formula), así que no distingue isómeros (n-pentano e isopentano son
C5H12; 1-penteno y ciclopentano, C5H10) y los nombres del enunciado no son fórmulas.
Se resuelve aquí, con la tabla de átomos explícita:
  1. Balances atómicos: Σ_i a_ik·n_i = b_k, con k = C, H.
  2. Condiciones de Lagrange, una por especie, con y_i = n_i/Σn:
       ΔG°_i/RT + ln(y_i·P/P°) + (C_i·λ_C + H_i·λ_H)/RT = 0
     Son 9 ecuaciones (7 + 2 balances) con 9 incógnitas (ln n_i, λ_C/RT, λ_H/RT).
     Newton con jacobiano analítico en ln n_i, desde el reparto uniforme
     (n_i = Σb/(3·N), el mismo arranque del .gms) y λ inicial por mínimos cuadrados.
  3. Verificación independiente: minimización directa de G (SLSQP, varios arranques).
  4. Validación con PASS/FAIL y VEREDICTO.
"""

import pathlib
import sys
from math import exp, log

RAIZ = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "core").is_dir())
sys.path.insert(0, str(RAIZ))  # raíz del proyecto
import core.entorno  # noqa: F401

import numpy as np
from scipy.optimize import minimize

from core.thermo import R_J

# ══════════════════════════ DATOS (edítalos aquí) ═════════════════════════
T = 800.0                                            # K
PRESIONES = [1.0, 5.0]                               # bar, dos casos independientes
P0 = 1.0                                             # bar
ELEMENTOS = ["C", "H"]
# especie: (C, H, ΔG° a 800 K en J/mol [maestra], grupo)
TABLA = {
    "n-pentano":           (5, 12, 246117.98, "cadena lineal"),
    "isopentano":          (5, 12, 243706.93, "2-metilbutano"),
    "1-penteno":           (5, 10, 265332.34, "C=C terminal"),
    "ciclopentano":        (5, 10, 256644.96, "anillo"),
    "ciclopenteno":        (5, 8, 259466.48, "anillo con un C=C"),
    "1,3-ciclopentadieno": (5, 6, 263585.88, "anillo con dos C=C"),
    "H2":                  (0, 2, 0.0, ""),
}
N0 = {"n-pentano": 0.60, "isopentano": 0.40}         # mol; no se alimenta H2
CON_DOBLE_ENLACE = ["1-penteno", "ciclopenteno", "1,3-ciclopentadieno"]
CICLICAS = ["ciclopentano", "ciclopenteno", "1,3-ciclopentadieno"]
# 5 reacciones independientes desde n-pentano (ν < 0 reactivo, ν > 0 producto)
REACCIONES = {
    "R1": {"n-pentano": -1, "isopentano": 1},
    "R2": {"n-pentano": -1, "1-penteno": 1, "H2": 1},
    "R3": {"n-pentano": -1, "ciclopentano": 1, "H2": 1},
    "R4": {"n-pentano": -1, "ciclopenteno": 1, "H2": 2},
    "R5": {"n-pentano": -1, "1,3-ciclopentadieno": 1, "H2": 3},
}
# ══════════════════════════ FIN DE DATOS ══════════════════════════════════

ESPECIES = list(TABLA)
NS, NE = len(ESPECIES), len(ELEMENTOS)
A = np.array([[TABLA[sp][k] for sp in ESPECIES] for k in range(NE)], dtype=float)  # elem × esp
DG0 = np.array([TABLA[sp][2] for sp in ESPECIES])    # J/mol
RT = R_J * T                                         # J/mol
G0_RT = DG0 / RT
N0_V = np.array([N0.get(sp, 0.0) for sp in ESPECIES])
B = A @ N0_V                                         # moles de átomos alimentados
I_H2 = ESPECIES.index("H2")
ANCHO = 100
TOL_BAL, TOL_LAG, TOL_MIN, TOL_K = 1e-10, 1e-10, 1e-5, 1e-9
N_ARRANQUES = 10


def titulo(t: str) -> None:
    print(f"\n{'=' * ANCHO}\n{t}\n{'=' * ANCHO}")


def g(x: float) -> str:
    """Número sin ceros de más (5 → '5', 0.6 → '0.6')."""
    return f"{x:g}"


def reaccion_texto(nu: dict) -> str:
    def lado(signo):
        return " + ".join((f"{abs(c)} " if abs(c) != 1 else "") + sp
                          for sp, c in nu.items() if c * signo > 0)
    return f"{lado(-1)} = {lado(+1)}"


# %% Lagrange: Newton en (ln n_i, λ_C/RT, λ_H/RT)
def residuos(lnn: np.ndarray, lam: np.ndarray, P: float) -> np.ndarray:
    """F = [condición de Lagrange de cada especie; balance de cada elemento]."""
    n = np.exp(lnn)
    f_esp = G0_RT + lnn - log(n.sum()) + log(P / P0) + A.T @ lam
    return np.concatenate([f_esp, A @ n - B])


def resolver_lagrange(P: float, tol: float = 1e-13, max_iter: int = 200) -> dict:
    """Resuelve las 9 ecuaciones por Newton. Arranque: reparto uniforme
    n_i = Σb/(3·N) y λ/RT por mínimos cuadrados de las condiciones de Lagrange en
    ese punto. El paso se acorta si algún |Δ ln n_i| pasa de 2."""
    lnn = np.full(NS, log(B.sum() / (3.0 * NS)))
    lam = np.linalg.lstsq(A.T, -(G0_RT + lnn - log(np.exp(lnn).sum()) + log(P / P0)),
                          rcond=None)[0]
    for it in range(1, max_iter + 1):
        n = np.exp(lnn)
        F = residuos(lnn, lam, P)
        J = np.zeros((NS + NE, NS + NE))
        J[:NS, :NS] = np.eye(NS) - n / n.sum()        # ∂F_i/∂ln n_j = δ_ij − y_j
        J[:NS, NS:] = A.T                             # ∂F_i/∂(λ_k/RT) = a_ik
        J[NS:, :NS] = A * n                           # ∂(balance k)/∂ln n_j = a_kj·n_j
        d = np.linalg.solve(J, -F)
        paso = min(1.0, 2.0 / max(np.abs(d[:NS]).max(), 1e-300))
        lnn = lnn + paso * d[:NS]
        lam = lam + paso * d[NS:]
        if paso == 1.0 and np.abs(d).max() < tol:
            break
    else:
        raise RuntimeError(f"Newton no convergió en {max_iter} iteraciones (P = {P:g} bar)")
    n = np.exp(lnn)
    F = residuos(lnn, lam, P)
    return {"P": P, "n": n, "y": n / n.sum(), "nT": float(n.sum()), "lam_RT": lam,
            "lam": lam * RT, "iter": it,
            "res_lagrange": float(np.abs(F[:NS]).max()),
            "res_balance": A @ n - B,
            "G_RT": float(n @ (G0_RT + np.log(n / n.sum()) + log(P / P0)))}


# %% Verificación independiente: minimización directa de G
def minimizar_G_directo(P: float, semilla: int = 0) -> dict:
    """min G/RT = Σ n_i·[ΔG°_i/RT + ln(y_i·P/P°)] con A n = b y n > 0 (SLSQP, varios
    arranques). No usa λ ni el resultado de Lagrange."""
    def G_RT(n):
        return float(n @ (G0_RT + np.log(n / n.sum()) + log(P / P0)))

    def grad(n):
        return G0_RT + np.log(n / n.sum()) + log(P / P0)

    rng = np.random.default_rng(semilla)
    arranques = ([np.full(NS, B.sum() / (3.0 * NS)), np.maximum(N0_V, 1e-3)]
                 + [rng.uniform(0.01, 1.0, NS) for _ in range(N_ARRANQUES - 2)])
    buenos = []
    for x0 in arranques:
        r = minimize(G_RT, x0, jac=grad, method="SLSQP", bounds=[(1e-12, None)] * NS,
                     constraints=[{"type": "eq", "fun": lambda n: A @ n - B,
                                   "jac": lambda n: A}],
                     options={"ftol": 1e-15, "maxiter": 2000})
        if r.success and np.abs(A @ r.x - B).max() < 1e-9:
            buenos.append(r)
    if not buenos:
        raise RuntimeError(f"la minimización directa de G no convergió (P = {P:g} bar)")
    mejor = min(buenos, key=lambda r: r.fun)
    return {"n": mejor.x, "G_RT": float(mejor.fun),
            "balance": float(np.abs(A @ mejor.x - B).max()),
            "convergieron": len(buenos),
            "al_minimo": sum(abs(r.fun - mejor.fun) < 1e-9 for r in buenos)}


# %% Reacciones independientes: K = exp(−ΔG°rxn/RT) contra Π(y_i·P/P°)^ν
NU = np.array([[nu.get(sp, 0) for sp in ESPECIES] for nu in REACCIONES.values()], dtype=float)
DNU = NU.sum(axis=1)                                 # Δν de cada reacción
DG_RXN = NU @ DG0                                    # J/mol
K_TERMO = np.exp(-DG_RXN / RT)


def K_composicion(r: dict) -> np.ndarray:
    return np.exp(NU @ np.log(r["y"] * r["P"] / P0))


# %% Cálculo de los dos casos
LAG = {P: resolver_lagrange(P) for P in PRESIONES}
MIN_G = {P: minimizar_G_directo(P) for P in PRESIONES}


def pct_carbono(r: dict, grupo: list) -> float:
    """100·Σ(C_i·n_i)/b_C sobre las especies del grupo."""
    return 100.0 * sum(TABLA[sp][0] * r["n"][ESPECIES.index(sp)] for sp in grupo) / B[0]


# %% Salida
titulo(f"PROBLEMA 3 — Pentanos en equilibrio a {T:g} K, P = "
       + " y ".join(g(P) for P in PRESIONES) + " bar: multiplicadores de Lagrange")
print(f"Datos de la maestra: ΔG° a {T:g} K (J/mol). R = {R_J} J/(mol·K), RT = {RT:.1f} J/mol, "
      f"P° = {P0:g} bar. Gas ideal.")
print(f"{'especie':<22}{'C':>3}{'H':>4}{'ΔG° (J/mol)':>14}{'ΔG°/RT':>11}{'n0 (mol)':>10}   grupo")
for i, sp in enumerate(ESPECIES):
    c, h, dg, grupo = TABLA[sp]
    print(f"{sp:<22}{c:>3}{h:>4}{dg:>14.2f}{G0_RT[i]:>11.6f}{N0_V[i]:>10.2f}   {grupo}".rstrip())

titulo("a) Balances atómicos de la alimentación")
for k, el in enumerate(ELEMENTOS):
    suma = " + ".join(f"{g(A[k, i])}·{g(N0_V[i])}" for i in range(NS) if N0_V[i] > 0)
    print(f"b_{el} = {suma} = {B[k]:.4f} mol de átomos de {el}")
print("Balances Σ a_ik·n_i = b_k:")
for k, el in enumerate(ELEMENTOS):
    suma = " + ".join(f"{g(A[k, i])}·n({sp})" for i, sp in enumerate(ESPECIES) if A[k, i])
    print(f"  {el}: {suma} = {g(B[k])}")

titulo("a) Equilibrio por multiplicadores de Lagrange: moles y fracciones mol")
print("Para cada especie i:  ΔG°_i/RT + ln(y_i·P/P°) + (C_i·λ_C + H_i·λ_H)/RT = 0,  y_i = n_i/Σn")
print("más los dos balances: 9 ecuaciones, 9 incógnitas (ln n_i, λ_C/RT, λ_H/RT).")
print("Newton en ln n_i desde el reparto uniforme n_i = Σb/(3·N) = "
      f"{B.sum() / (3.0 * NS):.6f} mol; λ inicial por mínimos cuadrados.")
for P in PRESIONES:
    r = LAG[P]
    print(f"\nP = {P:g} bar   ({r['iter']} iteraciones de Newton)")
    print(f"{'especie':<22}{'n0 (mol)':>10}{'n (mol)':>14}{'y':>12}")
    for i, sp in enumerate(ESPECIES):
        print(f"{sp:<22}{N0_V[i]:>10.2f}{r['n'][i]:>14.6f}{r['y'][i]:>12.6f}")
    print(f"{'total':<22}{N0_V.sum():>10.2f}{r['nT']:>14.6f}{r['y'].sum():>12.6f}")
    for k, el in enumerate(ELEMENTOS):
        print(f"λ_{el} = {r['lam'][k]:>14.3f} J/mol   (λ_{el}/RT = {r['lam_RT'][k]:.6f})")

titulo("b) Carbono alimentado en hidrocarburos con C=C y en moléculas cíclicas")
print(f"% del carbono alimentado = 100·Σ(5·n_i)/b_C, con b_C = {g(B[0])} mol")
print(f"Con al menos un C=C: {', '.join(CON_DOBLE_ENLACE)}")
print(f"Cíclicas:            {', '.join(CICLICAS)}")
ambos = [sp for sp in CON_DOBLE_ENLACE if sp in CICLICAS]
print(f"({' y '.join(ambos)} cuentan en los dos grupos: son cíclicas y tienen C=C.)")
print(f"{'P (bar)':<9}{'% C en C=C':>12}{'% C en cíclicas':>18}")
for P in PRESIONES:
    print(f"{g(P):<9}{pct_carbono(LAG[P], CON_DOBLE_ENLACE):>12.4f}"
          f"{pct_carbono(LAG[P], CICLICAS):>18.4f}")

titulo("c) Producción de H2 al subir la presión y Le Chatelier")
print("Reacciones independientes desde n-pentano y su Δν = Σν_i (cambio en moles de gas):")
for (nombre, nu), dnu in zip(REACCIONES.items(), DNU):
    print(f"  {nombre}: {reaccion_texto(nu):<48} Δν = {f'{dnu:+.0f}' if dnu else '0'}")
P_BAJA, P_ALTA = PRESIONES[0], PRESIONES[-1]
H2_BAJA, H2_ALTA = LAG[P_BAJA]["n"][I_H2], LAG[P_ALTA]["n"][I_H2]
NT_BAJA, NT_ALTA = LAG[P_BAJA]["nT"], LAG[P_ALTA]["nT"]
print(f"{'P (bar)':<9}{'H2 (mol)':>12}{'n total (mol)':>16}{'y_H2':>12}")
for P in PRESIONES:
    print(f"{g(P):<9}{LAG[P]['n'][I_H2]:>12.6f}{LAG[P]['nT']:>16.6f}{LAG[P]['y'][I_H2]:>12.6f}")
print(f"Cambio de {g(P_BAJA)} a {g(P_ALTA)} bar: ΔH2 = {H2_ALTA - H2_BAJA:+.6f} mol "
      f"({100.0 * (H2_ALTA - H2_BAJA) / H2_BAJA:+.2f} %), "
      f"Δn total = {NT_ALTA - NT_BAJA:+.6f} mol")
H2_BAJA_CON_P = H2_ALTA < H2_BAJA
if H2_BAJA_CON_P:
    print(f"Al subir la presión de {g(P_BAJA)} a {g(P_ALTA)} bar se produce menos H2 "
          f"({H2_BAJA:.4f} → {H2_ALTA:.4f} mol).")
    print("Sí es consistente con Le Chatelier: las deshidrogenaciones (R2 a R5) tienen Δν > 0,")
    print("aumentan los moles de gas, así que al subir P el equilibrio se desplaza hacia menos")
    print("moles (hacia los pentanos). La isomerización R1 tiene Δν = 0: isopentano/n-pentano = "
          + " y ".join(f"{LAG[P]['n'][ESPECIES.index('isopentano')] / LAG[P]['n'][ESPECIES.index('n-pentano')]:.4f}"
                       for P in PRESIONES)
          + f" a {g(P_BAJA)} y {g(P_ALTA)} bar.")
else:
    print(f"Al subir la presión de {g(P_BAJA)} a {g(P_ALTA)} bar el H2 NO baja "
          f"({H2_BAJA:.4f} → {H2_ALTA:.4f} mol): NO es lo que predice Le Chatelier. REVISAR.")

titulo("Verificación independiente: minimización directa de G (SLSQP)")
print("min G/RT = Σ n_i·[ΔG°_i/RT + ln(y_i·P/P°)] con los dos balances y n_i > 0; "
      f"{N_ARRANQUES} arranques.")
for P in PRESIONES:
    r, m = LAG[P], MIN_G[P]
    print(f"\nP = {P:g} bar")
    print(f"{'especie':<22}{'Lagrange (mol)':>16}{'min G (mol)':>14}{'|Δn|':>11}")
    for i, sp in enumerate(ESPECIES):
        print(f"{sp:<22}{r['n'][i]:>16.6f}{m['n'][i]:>14.6f}{abs(r['n'][i] - m['n'][i]):>11.1E}")
    print(f"G/RT: Lagrange = {r['G_RT']:.9f}, min G = {m['G_RT']:.9f}; {m['al_minimo']} de "
          f"{N_ARRANQUES} arranques llegan a ese mínimo")

titulo("Validación")
ok = True


def chk(cond, txt: str) -> None:
    global ok
    ok &= bool(cond)
    print(f"  [{'PASS' if cond else 'FAIL'}] {txt}")


rango_A = int(np.linalg.matrix_rank(A))
chk(np.abs(A @ NU.T).max() == 0 and np.linalg.matrix_rank(NU) == len(REACCIONES) == NS - rango_A,
    f"las {len(REACCIONES)} reacciones conservan C y H y son independientes "
    f"(N − rango(A) = {NS} − {rango_A} = {NS - rango_A})")
print("  Reacciones: K = exp(−ΔG°rxn/RT) a 800 K")
for (nombre, nu), dg, K in zip(REACCIONES.items(), DG_RXN, K_TERMO):
    print(f"    {nombre}: {reaccion_texto(nu):<48} ΔG°rxn = {dg:>10.2f} J/mol   K = {K:.6E}")
for P in PRESIONES:
    r, m = LAG[P], MIN_G[P]
    print(f"  P = {P:g} bar")
    bal = r["res_balance"]
    chk(np.abs(bal).max() < TOL_BAL,
        f"balances: C entra − sale = {bal[0]:.1E} mol, H = {bal[1]:.1E} mol")
    chk(r["n"].min() > 0 and abs(r["y"].sum() - 1.0) < 1e-12,
        f"n_i > 0 (mín = {r['n'].min():.3E} mol, {ESPECIES[int(r['n'].argmin())]}) y "
        f"Σy = {r['y'].sum():.12f}")
    chk(r["res_lagrange"] < TOL_LAG,
        f"ecuaciones de Lagrange: máx |residuo| = {r['res_lagrange']:.1E}")
    dn = float(np.abs(r["n"] - m["n"]).max())
    chk(dn < TOL_MIN and m["G_RT"] >= r["G_RT"] - 1e-9,
        f"Lagrange contra minimización directa: máx |Δn| = {dn:.1E} mol; "
        f"G/RT(min G) − G/RT(Lagrange) = {m['G_RT'] - r['G_RT']:.1E}")
    Kc = K_composicion(r)
    err = np.abs(Kc / K_TERMO - 1.0)
    chk(err.max() < TOL_K,
        f"K de las 5 reacciones: máx |Π(y_i·P/P°)^ν / K − 1| = {err.max():.1E}")
    for nombre, K, kc, e in zip(REACCIONES, K_TERMO, Kc, err):
        print(f"         {nombre}: K = {K:.6E}   Π(y_i·P/P°)^ν = {kc:.6E}   error rel. = {e:.1E}")
chk(H2_BAJA_CON_P and NT_ALTA < NT_BAJA,
    f"c) al subir P bajan el H2 ({H2_BAJA:.6f} → {H2_ALTA:.6f} mol) y n total "
    f"({NT_BAJA:.6f} → {NT_ALTA:.6f} mol), como predice Δν > 0")

print("\n>>> RESULTADOS")
for P in PRESIONES:
    r = LAG[P]
    print(f"    P = {P:g} bar: " + ", ".join(f"{sp} {r['n'][i]:.4f}" for i, sp in enumerate(ESPECIES))
          + f" mol; n total {r['nT']:.4f} mol")
    print(f"      b) C en especies con C=C = {pct_carbono(r, CON_DOBLE_ENLACE):.2f} %, "
          f"C en cíclicas = {pct_carbono(r, CICLICAS):.2f} %")
print(f"    c) H2: {H2_BAJA:.4f} mol a {g(P_BAJA)} bar → {H2_ALTA:.4f} mol a {g(P_ALTA)} bar "
      f"({100.0 * (H2_ALTA - H2_BAJA) / H2_BAJA:+.1f} %)")
print(f"\nVEREDICTO: {'OK' if ok else 'REVISAR'}")
