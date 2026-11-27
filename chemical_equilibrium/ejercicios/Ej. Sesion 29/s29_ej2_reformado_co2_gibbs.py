"""Sesión 29, Ejercicio 2 — Reformado de CH4 con H2O y CO2 por minimización de Gibbs.

Una sola fase gaseosa con CH4, CO2, CO, H2O, H2 y N2 a 1000 K; el N2 es inerte.
Alimentación: 1 mol CH4, 1 mol H2O, 0.50 mol N2 y CO2 = 0.5, 1.0 y 2.0 mol.
Presiones: 1 y 100 bar. Son 6 casos.

Datos: ΔG°f(1000 K) de data/janaf_dgf.json (core.gibbs.cargar_dgf); N2 es la
referencia (JANAF N-023, ΔfG = 0).

SUPUESTO (pendiente de confirmar con la maestra), en SUPUESTO_PHI: solución
ideal de gases (Lewis-Randall). φ_i es el de la especie pura a (T, P), por la
virial generalizada de Pitzer (core.nonideal.phi_pitzer, Tc/Pc/ω de
data/criticas_b1.json), y entra en G como ln(y_i·φ_i·P/P°), igual que en S27
(minimizar_gibbs(..., phi=...)). También se resuelve con φ = 1 para comparar.

Por caso: moles y fracción mol de las 6 especies, φ_i (con Tr, Pr, B0, B1 y la
validez Vr ≥ 2), conversión de CH4, mol de H2 por mol de CH4 alimentado y H2/CO.

Al correrse como programa guarda los 12 escenarios en salidas/resultados.db
(core/resultados_db.py): caso "CO2=<mol> P=<bar>", variante "phi_pitzer" o
"phi_1", e indicadores X_CH4, H2_CH4 y H2_CO (los tres sin unidades).
"""

import contextlib
import io
import pathlib
import sys

RAIZ = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "core").is_dir())
sys.path.insert(0, str(RAIZ))  # raíz del proyecto
import core.entorno  # noqa: F401

from core.gibbs import cargar_dgf, minimizar_gibbs, validar_gibbs
from core.nonideal import cargar_criticas, phi_pitzer

# ══════════════════════════ DATOS (edítalos aquí) ═════════════════════════
SUPUESTO_PHI = ("solución ideal de gases (Lewis-Randall): φ_i de la especie pura a (T, P) por "
                "Pitzer, dentro de ln(y_i·φ_i·P/P°)")       # pendiente de confirmar con la maestra
ESPECIES = ["CH4", "CO2", "CO", "H2O", "H2", "N2"]
T = 1000.0                                           # K
P0 = 1.0                                             # bar
PRESIONES = [1.0, 100.0]                             # bar
CO2_ALIM = [0.5, 1.0, 2.0]                           # mol
ALIM_FIJA = {"CH4": 1.0, "H2O": 1.0, "N2": 0.50}     # mol
NOTA_CARBONO = "el enunciado considera solo estas especies y una fase gaseosa"

DGF, FUENTES = cargar_dgf(ESPECIES, T)               # J/mol, JANAF
CRITICAS = cargar_criticas(ESPECIES)                 # {especie: (Tc, Pc, ω)}
CASOS = [(co2, P) for P in PRESIONES for co2 in CO2_ALIM]


def titulo(t: str) -> None:
    print(f"\n{'=' * 100}\n{t}\n{'=' * 100}")


def alimentacion(co2: float) -> dict:
    return {"CH4": ALIM_FIJA["CH4"], "CO2": co2, "H2O": ALIM_FIJA["H2O"],
            "N2": ALIM_FIJA["N2"]}


def indicadores(r) -> dict:
    """Conversión de CH4, mol H2 por mol de CH4 alimentado y H2/CO."""
    n0 = r.n0["CH4"]
    return {"X_CH4": (n0 - r.n["CH4"]) / n0, "H2_CH4": r.n["H2"] / n0,
            "H2_CO": r.n["H2"] / r.n["CO"]}


# %% 1. φ_i de especie pura a (T, P): solo depende de T y P, no de la composición
DETALLE_PHI = {P: {sp: phi_pitzer(T, P, *CRITICAS[sp]) for sp in ESPECIES}
               for P in PRESIONES}
PHI = {P: {sp: d["phi"] for sp, d in DETALLE_PHI[P].items()} for P in PRESIONES}

# %% 2. Los 6 casos, con φ de Pitzer y con φ = 1
RES, VALID, IND = {}, {}, {}
for co2, P in CASOS:
    for con_phi in (True, False):
        r = minimizar_gibbs(ESPECIES, DGF, alimentacion(co2), T, P, P0,
                            phi=PHI[P] if con_phi else None)
        with contextlib.redirect_stdout(io.StringIO()):
            VALID[(co2, P, con_phi)] = validar_gibbs(r, nota_carbono=NOTA_CARBONO)
        RES[(co2, P, con_phi)] = r
        IND[(co2, P, con_phi)] = indicadores(r)

# %% Salida
titulo(f"Datos: ΔG°f a {T:g} K (J/mol)")
for sp in ESPECIES:
    print(f"{sp:<6}{DGF[sp]:>10.0f}   {FUENTES[sp]}")

titulo(f"1. Coeficientes de fugacidad φ_i de especie pura (Pitzer) a {T:g} K")
print(f"SUPUESTO (pendiente de confirmar con la maestra): {SUPUESTO_PHI}.")
print("ln φ = (Pr/Tr)·(B0 + ω·B1), B0 = 0.083 − 0.422/Tr^1.6, B1 = 0.139 − 0.172/Tr^4.2;")
print("Z = 1 + (B0 + ω·B1)·Pr/Tr, Vr = Z·Tr/Pr; la correlación es válida si Vr ≥ 2.")
for P in PRESIONES:
    print(f"\nP = {P:g} bar")
    print(f"{'especie':<8}{'Tc (K)':>9}{'Pc (bar)':>10}{'ω':>8}{'Tr':>9}{'Pr':>9}{'B0':>10}"
          f"{'B1':>10}{'Z':>9}{'Vr':>10}{'Vr ≥ 2':>8}{'φ_i':>10}")
    for sp in ESPECIES:
        Tc, Pc, w = CRITICAS[sp]
        d = DETALLE_PHI[P][sp]
        print(f"{sp:<8}{Tc:>9.2f}{Pc:>10.2f}{w:>8.3f}{d['Tr']:>9.4f}{d['Pr']:>9.4f}"
              f"{d['B0']:>10.5f}{d['B1']:>10.5f}{d['Z']:>9.5f}{d['Vr']:>10.3f}"
              f"{'sí' if d['valido'] else 'NO':>8}{d['phi']:>10.5f}")

titulo(f"2. Equilibrio por caso: CH4 {ALIM_FIJA['CH4']:g}, H2O {ALIM_FIJA['H2O']:g}, "
       f"N2 {ALIM_FIJA['N2']:.2f} y CO2 variable (mol), a {T:g} K")
for k, (co2, P) in enumerate(CASOS, 1):
    r, r1 = RES[(co2, P, True)], RES[(co2, P, False)]
    i, i1 = IND[(co2, P, True)], IND[(co2, P, False)]
    print(f"\nCaso {k}: CO2 = {co2:g} mol, P = {P:g} bar")
    print(f"{'especie':<8}{'n0 (mol)':>10}{'n_i (mol)':>13}{'y_i':>12}{'φ_i':>10}"
          f"{'n_i (φ = 1)':>14}{'y_i (φ = 1)':>13}")
    for sp in ESPECIES:
        print(f"{sp:<8}{r.n0[sp]:>10.2f}{r.n[sp]:>13.6f}{r.y[sp]:>12.6f}{r.phi[sp]:>10.5f}"
              f"{r1.n[sp]:>14.6f}{r1.y[sp]:>13.6f}")
    print(f"{'total':<8}{sum(r.n0.values()):>10.2f}{r.n_total:>13.6f}{sum(r.y.values()):>12.6f}"
          f"{'':>10}{r1.n_total:>14.6f}{sum(r1.y.values()):>13.6f}")
    print(f"conversión de CH4           = {i['X_CH4']:.6f}   (φ = 1: {i1['X_CH4']:.6f})")
    print(f"mol H2 / mol CH4 alimentado = {i['H2_CH4']:.6f}   (φ = 1: {i1['H2_CH4']:.6f})")
    print(f"H2/CO                       = {i['H2_CO']:.6f}   (φ = 1: {i1['H2_CO']:.6f})")

titulo("3. Resumen de los 6 casos")
print(f"{'CO2 (mol)':>9}{'P (bar)':>9}{'φ':>9}{'X_CH4':>10}{'H2/CH4 alim.':>14}{'H2/CO':>10}"
      f"{'n total':>11}")
for co2, P in CASOS:
    for con_phi in (True, False):
        i, r = IND[(co2, P, con_phi)], RES[(co2, P, con_phi)]
        print(f"{co2:>9g}{P:>9g}{'Pitzer' if con_phi else '1':>9}{i['X_CH4']:>10.5f}"
              f"{i['H2_CH4']:>14.5f}{i['H2_CO']:>10.5f}{r.n_total:>11.5f}")

titulo("4. Validación (validar_gibbs)")
print(f"El punto 7 (a_C) es n/a: {NOTA_CARBONO}.")
for (co2, P, con_phi), v in VALID.items():
    etiqueta = f"CO2 = {co2:g} mol, P = {P:g} bar, φ {'Pitzer' if con_phi else '= 1'}"
    print(f"  {etiqueta:<38}{v.n_pass} PASS {v.n_warn} WARN {v.n_fail} FAIL")

# %% Base de resultados (SQLite): solo al correrse como programa, no al importarse
if __name__ == "__main__":
    from core import resultados_db

    EJERCICIO = pathlib.Path(__file__).stem
    with resultados_db.reemplazar(EJERCICIO) as db:
        for (co2, P, con_phi), r in RES.items():
            db.guardar_gibbs(f"CO2={co2:g} P={P:g}", r, IND[(co2, P, con_phi)],
                             variante="phi_pitzer" if con_phi else "phi_1")
    print(f"\nBase de resultados: {len(RES)} corridas de {EJERCICIO} guardadas en "
          f"{resultados_db.RUTA_DB.relative_to(RAIZ)}")
