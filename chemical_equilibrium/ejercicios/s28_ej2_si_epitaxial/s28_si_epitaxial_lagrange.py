"""Sesión 28, Ejercicio — Si epitaxial a 1300 K y 1 bar por Lagrange con prueba de fase.

Mismo problema que ejercicios/s24_ej3_si_epitaxial/s24_ej3_si_epitaxial.py (de ahí se importan los
datos y los resultados, no se copian), ahora como en la Sesión 28:
  1. Se resuelve solo el gas (SiCl2, SiCl4, SiCl3H, SiCl2H2, SiClH3, SiH4, H2,
     HCl) con las condiciones de Lagrange.
  2. Prueba de fase con los λ del gas: Δ_Si = g_Si(s)/RT + λ_Si/RT = λ_Si/RT
     (Si(s) de referencia, ΔfG = 0).
  3. Si Δ_Si < 0, Si(s) entra con g_Si(s)/RT + λ_Si/RT = 0 y n_Si en el
     balance de Si, y se recalcula (core.gibbs, `condensadas=["Si(s)"]`).
R mínimo para depositar desde SiCl4: Δ_Si(R) = 0 con el gas solo.

core usa R = 8.314 J/(mol·K); s24_ej3 usa 8.314462618 (CODATA), así que los
n_Si(s) difieren ~3e-5.

Sección 4 (S29): comparación con la diapositiva "Resultados" de la Sesión 29, con
1:10, D_s = λ_Si del gas solo y las presiones parciales del gas solo con R = 1.

Al correrse como programa guarda el barrido de la sección 1 (los dos clorosilanos,
todas las R) en salidas/resultados.db (core/resultados_db.py): caso
"<clorosilano> R=<R>", variante "equilibrio", Si(s) como fase "solido" (n = 0 si
no entra) e indicadores n_Si_s (mol) y Delta_Si_gas (Δ_Si del gas solo, sin unidades).
"""

import contextlib
import importlib.util
import io
import pathlib
import sys
from math import exp

RAIZ = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "core").is_dir())
sys.path.insert(0, str(RAIZ))  # raíz del proyecto
import core.entorno  # noqa: F401

from scipy.optimize import brentq

from core.gibbs import minimizar_gibbs, prueba_de_fase, validar_gibbs
from core.thermo import R_J


def importar_s24():
    """Carga ejercicios/s24_ej3_si_epitaxial/s24_ej3_si_epitaxial.py sin imprimir ni escribir salidas."""
    spec = importlib.util.spec_from_file_location(
        "s24_ej3", RAIZ / "ejercicios" / "s24_ej3_si_epitaxial" / "s24_ej3_si_epitaxial.py")
    mod = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(mod)
    return mod


S24 = importar_s24()

# ══════════════════════════ DATOS (de s24_ej3) ════════════════════════════
T, P = S24.T, S24.P                                  # 1300 K, 1 bar
GAS = list(S24.GAS)
DGF = {sp: 1000.0 * v for sp, v in S24.DGF.items() if sp != "Si"}   # J/mol
DGF["Si(s)"] = 1000.0 * S24.DGF["Si"]                # 0: Si de referencia (JANAF Si-001)
CLOROSILANOS = list(S24.CLOROSILANOS)
RELACIONES = list(S24.RELACIONES)


def titulo(t: str) -> None:
    print(f"\n{'=' * 84}\n{t}\n{'=' * 84}")


def equilibrio(clorosilano, R):
    return minimizar_gibbs(GAS, DGF, {clorosilano: 1.0, "H2": float(R)}, T, P,
                           condensadas=["Si(s)"])


def delta_gas(clorosilano, R):
    """Δ_Si de la prueba de fase con los λ del gas solo."""
    gas = minimizar_gibbs(GAS, DGF, {clorosilano: 1.0, "H2": float(R)}, T, P)
    return prueba_de_fase(gas, "Si(s)", DGF)


# %% 1. Barrido con prueba de fase en cada punto
RESULTADOS, VALIDACION = {}, {}
for cl in CLOROSILANOS:
    for R in RELACIONES:
        r = equilibrio(cl, R)
        with contextlib.redirect_stdout(io.StringIO()):
            VALIDACION[(cl, R)] = validar_gibbs(r, n_arranques=5)
        RESULTADOS[(cl, R)] = r

for cl in CLOROSILANOS:
    titulo(f"1. {cl} + R H2 a {T:g} K y {P:g} bar: prueba de fase y n_Si(s)")
    print(f"{'R':>5}{'Δ_Si gas solo':>15}{'decisión':>22}{'n_Si(s)':>11}{'s24_ej3':>11}"
          f"{'|Δn|':>10}{'λ_Si/RT':>10}{'λ_Cl/RT':>10}{'λ_H/RT':>9}  valid.")
    for R in RELACIONES:
        r = RESULTADOS[(cl, R)]
        n_si = r.n_cond.get("Si(s)", 0.0)
        s24 = S24.RESULTADOS[(cl, R)]["n_Si"]
        v = VALIDACION[(cl, R)]
        dec = "Si(s) entra" if "Si(s)" in r.n_cond else "solo gas (Δ > 0)"
        print(f"{R:>5g}{r.delta_fase_gas['Si(s)']:>15.4f}{dec:>22}{n_si:>11.5f}{s24:>11.5f}"
              f"{abs(n_si - s24):>10.1e}{r.lam_RT['Si']:>10.4f}{r.lam_RT['Cl']:>10.4f}"
              f"{r.lam_RT['H']:>9.4f}  {v.n_pass}/{v.n_warn}/{v.n_fail}")

# %% 2. R mínimo para depositar desde SiCl4
R_MIN = brentq(lambda R: delta_gas("SiCl4", R), 5.0, 10.0, xtol=1e-12)
titulo("2. R mínimo para depositar Si(s) desde SiCl4 (Δ_Si del gas solo = 0)")
print(f"R_min = {R_MIN:.4f}  (s24_ej3, con n_Si(s) = 0: {S24.R_MIN:.4f}; "
      f"diferencia {R_MIN - S24.R_MIN:+.1e}, por R = 8.314 vs 8.314462618)")
print("Desde SiCl3H, Δ_Si < 0 en todo el intervalo: siempre hay depósito.")

# %% 3. Contraste con s24_ej3
DIF = max(abs(RESULTADOS[k].n_cond.get("Si(s)", 0.0) - S24.RESULTADOS[k]["n_Si"])
          for k in RESULTADOS)
REGIMEN = all(("Si(s)" in RESULTADOS[k].n_cond) == (S24.RESULTADOS[k]["regimen"] == "Si(s)")
              for k in RESULTADOS)
titulo("3. Contraste con s24_ej3 (base SiCl4, SiCl3H, H2 y solver propio)")
print(f"máx |n_Si(s) Lagrange − n_Si(s) s24| = {DIF:.1e} en {len(RESULTADOS)} puntos")
print(f"mismo régimen (con o sin sólido) en todos los puntos: {'SÍ' if REGIMEN else 'NO'}")
print("La validación (PASS/WARN/FAIL) incluye el punto 9: Δ ≥ 0 sin sólido y n ≥ 0 con sólido.")

# %% 4. S29: comparación con la maestra (diapositiva Resultados de la Sesión 29)
# Valores de la maestra, tal cual; aquí solo se ponen en una columna de comparación.
R_S29 = 10                                           # clorosilano:H2 = 1:10
MAESTRA_S29 = {
    "SiCl4": {"n": {"SiCl2": 0.144599, "SiCl4": 0.506008, "SiCl3H": 0.307098,
                    "SiCl2H2": 0.026287, "SiClH3": 0.000632, "SiH4": 0.000006,
                    "H2": 9.463068, "HCl": 0.712267},
              "n_gas": 11.159967, "n_Si": 0.015368,
              "lam_Cl": 1.314929e5, "lam_H": 891.332515},
    "SiCl3H": {"n": {"SiCl2": 0.119480, "SiCl4": 0.338005, "SiCl3H": 0.232301,
                     "SiCl2H2": 0.022518, "SiClH3": 0.000614, "SiH4": 0.000007,
                     "H2": 10.027162, "HCl": 0.666469},
               "n_gas": 11.406556, "n_Si": 0.287076,
               "lam_Cl": 1.326422e5, "lam_H": 696.537679},
}
MAESTRA_DS = {1: 1.56e4, 10: -1.61e3}                # D_s = λ_Si del gas solo (SiCl4), J/mol
MAESTRA_P_SICL4 = 0.40240                            # bar, SiCl4 con R = 1
MAESTRA_SUMA_SICL4 = 9838.744                        # ΔfG + λ_Si + 4·λ_Cl, J/mol
P0 = 1.0                                             # bar
RT = R_J * T                                         # λ (J/mol) = (λ/RT)·R·T
ATOMOS = {"SiCl2": {"Si": 1, "Cl": 2}, "SiCl4": {"Si": 1, "Cl": 4},
          "SiCl3H": {"Si": 1, "Cl": 3, "H": 1}, "SiCl2H2": {"Si": 1, "Cl": 2, "H": 2},
          "SiClH3": {"Si": 1, "Cl": 1, "H": 3}, "SiH4": {"Si": 1, "H": 4},
          "H2": {"H": 2}, "HCl": {"Cl": 1, "H": 1}}

# a) 1:10 con prueba de fase: los mismos puntos de la sección 1
S29_A = {}
for cl in CLOROSILANOS:
    r = RESULTADOS[(cl, R_S29)]
    S29_A[cl] = {"n": dict(r.n), "y": dict(r.y), "n_gas": r.n_total,
                 "n_Si": r.n_cond.get("Si(s)", 0.0),
                 "lam": {el: v * RT for el, v in r.lam_RT.items()}}

# b) y c) gas solo, sin Si(s): D_s = ΔfG_Si(s) + λ_Si = λ_Si
GAS_SOLO = {R: minimizar_gibbs(GAS, DGF, {"SiCl4": 1.0, "H2": float(R)}, T, P)
            for R in MAESTRA_DS}
S29_DS = {R: DGF["Si(s)"] + g.lam_RT["Si"] * RT for R, g in GAS_SOLO.items()}
LAM_R1 = {el: v * RT for el, v in GAS_SOLO[1].lam_RT.items()}
S29_P = {}
for sp in GAS:
    suma_lam = sum(c * LAM_R1[el] for el, c in ATOMOS[sp].items())
    S29_P[sp] = {"suma_lam": suma_lam, "suma": DGF[sp] + suma_lam,
                 "p": P0 * exp(-(DGF[sp] + suma_lam) / RT)}



def bar(v: float) -> str:
    """6 decimales; las trazas que así saldrían como 0, en notación científica."""
    return f"{v:.6f}" if v >= 5e-7 else f"{v:.2E}"


titulo("4. S29: comparación con la maestra (diapositiva Resultados)")
print(f"λ en J/mol: λ = (λ/RT)·R·T, con R = {R_J} J/(mol·K) y T = {T:g} K (RT = {RT:.1f} J/mol).")
for cl in CLOROSILANOS:
    a, m = S29_A[cl], MAESTRA_S29[cl]
    print(f"\na) {cl}:H2 = 1:{R_S29} a {T:g} K y {P:g} bar, con Si(s)")
    print(f"{'especie':<12}{'n_i (mol)':>12}{'y_i':>12}{'% mol':>10}{'maestra n_i':>14}{'|Δn|':>10}")
    for sp in GAS:
        print(f"{sp:<12}{a['n'][sp]:>12.6f}{a['y'][sp]:>12.6f}{100 * a['y'][sp]:>10.4f}"
              f"{m['n'][sp]:>14.6f}{abs(a['n'][sp] - m['n'][sp]):>10.1E}")
    print(f"{'gas total':<12}{a['n_gas']:>12.6f}{sum(a['y'].values()):>12.6f}"
          f"{100 * sum(a['y'].values()):>10.4f}{m['n_gas']:>14.6f}"
          f"{abs(a['n_gas'] - m['n_gas']):>10.1E}")
    print(f"{'Si(s)':<12}{a['n_Si']:>12.6f}{'':>22}{m['n_Si']:>14.6f}"
          f"{abs(a['n_Si'] - m['n_Si']):>10.1E}")
    print(f"{'λ_Si (J/mol)':<14}{round(a['lam']['Si'], 6) + 0.0:>16.6f}   (con sólido, λ_Si = −ΔfG_Si(s) = 0)")
    print(f"{'λ_Cl (J/mol)':<14}{a['lam']['Cl']:>16.6E}   maestra {m['lam_Cl']:.6E}")
    print(f"{'λ_H  (J/mol)':<14}{a['lam']['H']:>16.6f}   maestra {m['lam_H']:.6f}")

print("\nb) D_s = ΔfG_Si(s) + λ_Si = λ_Si del gas solo, SiCl4 + R H2 (J/mol)")
print(f"{'R':>5}{'λ_Si/RT':>11}{'D_s (J/mol)':>15}{'maestra':>12}   decisión")
for R, ds in S29_DS.items():
    dec = "D_s > 0: Si(s) no se forma" if ds > 0 else "D_s < 0: Si(s) sí se forma"
    print(f"{R:>5g}{GAS_SOLO[R].lam_RT['Si']:>11.4f}{ds:>15.4E}{MAESTRA_DS[R]:>12.2E}   {dec}")

print("\nc) Presiones parciales del gas solo, SiCl4:H2 = 1:1 (R = 1)")
print("   p_i = P°·exp[−(ΔfG_i + Σ a_ij·λ_j)/RT], con los λ del gas solo:")
print("   " + ", ".join(f"λ_{el} = {v:.3f}" for el, v in LAM_R1.items()) + " J/mol")
print(f"{'especie':<10}{'ΔfG_i':>12}{'Σ a_ij·λ_j':>14}{'ΔfG_i + Σ':>14}{'p_i (bar)':>12}{'y_i·P (bar)':>13}")
for sp in GAS:
    d = S29_P[sp]
    print(f"{sp:<10}{DGF[sp]:>12.0f}{d['suma_lam']:>14.3f}{d['suma']:>14.3f}{bar(d['p']):>12}"
          f"{bar(GAS_SOLO[1].y[sp] * P):>13}")
print(f"Σ p_i = {sum(d['p'] for d in S29_P.values()):.6f} bar")
print(f"maestra: p_SiCl4 ≈ {MAESTRA_P_SICL4:.5f} bar, con ΔfG + λ_Si + 4·λ_Cl = {MAESTRA_SUMA_SICL4:.3f} J/mol")
print(f"aquí:    p_SiCl4 = {S29_P['SiCl4']['p']:.5f} bar, con ΔfG + λ_Si + 4·λ_Cl = {S29_P['SiCl4']['suma']:.3f} J/mol")

# %% Base de resultados (SQLite): solo al correrse como programa, no al importarse
if __name__ == "__main__":
    from core import resultados_db

    EJERCICIO = pathlib.Path(__file__).stem
    with resultados_db.reemplazar(EJERCICIO) as db:
        for (cl, R), r in RESULTADOS.items():
            db.guardar_gibbs(f"{cl} R={R:g}", r,
                             {"n_Si_s": r.n_cond.get("Si(s)", 0.0),           # mol
                              "Delta_Si_gas": r.delta_fase_gas["Si(s)"]},     # sin unidades
                             variante="equilibrio")
    print(f"\nBase de resultados: {len(RESULTADOS)} corridas de {EJERCICIO} guardadas en "
          f"{resultados_db.RUTA_DB.relative_to(RAIZ)}")
