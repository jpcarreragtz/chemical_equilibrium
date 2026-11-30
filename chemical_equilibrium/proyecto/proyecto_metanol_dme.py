"""
proyecto_metanol_dme.py — Proyecto final de Equilibrio Químico (Otoño 2026).

Equilibrio de la síntesis de metanol y DME con tres reacciones simultáneas,
gas ideal y gas real (Peng–Robinson), y el estudio paramétrico de la Tabla 1
del enunciado (temperatura, presión y relación H2/CO).

Corre con el botón ▶ o con  python3 proyecto/proyecto_metanol_dme.py
Todas las entradas (T, P, alimentación, listas de casos) están en
`datos_proyecto.json`: se cambia ahí y se vuelve a correr.

Escribe en proyecto/salidas/: tabla_K.csv, resultados_casos.csv, barridos.csv,
RESULTADOS.md y las cinco figuras. El modelo está en `modelo.py`.
"""

import pathlib
import sys

RAIZ = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "core").is_dir())
sys.path.insert(0, str(RAIZ))
import core.entorno  # noqa: F401

import csv
import re
import textwrap
import unicodedata
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI))
import modelo

SALIDAS = AQUI / "salidas"
MODELOS = ("ideal", "PR")
NOMBRE_MODELO = {"ideal": "gas ideal", "PR": "Peng–Robinson"}

# Un color y un marcador por especie, los mismos en todas las figuras
COLOR = {"CO": "#257de0", "CO2": "#f47230", "H2": "#00b894",
         "H2O": "#f2a600", "DME": "#ee7fac", "CH3OH": "#008a17"}
MARCADOR = {"CO": "o", "CO2": "s", "H2": "^", "H2O": "v", "DME": "P", "CH3OH": "D"}
COLOR_REACCION = ("#6a4ce2", "#ec4647", "#444444")
ROTULO = {"CO": "CO", "CO2": "CO$_2$", "H2": "H$_2$", "CH3OH": "CH$_3$OH",
          "H2O": "H$_2$O", "DME": "DME"}


# ════════════════════════════════════════════════════════════════════════════
# Salida: lo mismo va a la terminal y a RESULTADOS.md
# ════════════════════════════════════════════════════════════════════════════

SECCIONES = []          # [{"titulo": str, "bloques": [("texto", lineas) | ("tabla", ...)]}]
VALIDACIONES = []       # [(numero, nivel)]


def ancho(texto):
    """Columnas que ocupa un texto en la terminal (sin contar acentos combinados)."""
    return sum(1 for c in texto if not unicodedata.combining(c))


def seccion(titulo):
    print(f"\n{'═' * 78}\n{titulo}\n{'═' * 78}")
    SECCIONES.append({"titulo": titulo, "bloques": []})


def texto(*lineas):
    """Texto libre. En la terminal se parte a 100 columnas; al .md va completo."""
    for linea in lineas:
        sangria = " " * (len(linea) - len(linea.lstrip()) + (2 if linea.startswith("- ") else 0))
        print(textwrap.fill(linea, width=100, subsequent_indent=sangria) if linea else "")
    SECCIONES[-1]["bloques"].append(("texto", list(lineas)))


def tabla(encabezados, filas, titulo=None):
    """Imprime una tabla alineada: primera columna a la izquierda, el resto a
    la derecha. Las celdas ya vienen como texto."""
    filas = [[str(c) for c in fila] for fila in filas]
    anchos = [max(ancho(f[k]) for f in [encabezados] + filas) for k in range(len(encabezados))]

    def renglon(celdas):
        partes = [c + " " * (anchos[k] - ancho(c)) if k == 0 else " " * (anchos[k] - ancho(c)) + c
                  for k, c in enumerate(celdas)]
        return "  " + "  ".join(partes).rstrip()

    if titulo:
        print(f"\n  {titulo}")
    print(renglon(encabezados))
    print("  " + "  ".join("-" * a for a in anchos))
    for fila in filas:
        print(renglon(fila))
    SECCIONES[-1]["bloques"].append(("tabla", titulo, list(encabezados), filas))


def validacion(numero, nombre, nivel, *lineas):
    """Una validación numerada con su nivel: PASS, FAIL o info."""
    VALIDACIONES.append((numero, nivel))
    etiqueta = f"[{nivel}]"
    texto("", f"{etiqueta} {numero}. {nombre}", *[f"       {linea}" for linea in lineas])


def escribir_md(ruta):
    """RESULTADOS.md con las mismas secciones que la terminal."""
    out = ["# Resultados — equilibrio de la síntesis de metanol y DME", "",
           "Archivo generado por `proyecto_metanol_dme.py`. No se edita a mano: "
           "se cambia `datos_proyecto.json` y se vuelve a correr.", ""]
    for sec in SECCIONES:
        out += [f"## {sec['titulo']}", ""]
        for bloque in sec["bloques"]:
            if bloque[0] == "texto":
                out += [linea.strip() + "  " if linea.strip() else "" for linea in bloque[1]] + [""]
            else:
                _, titulo, encabezados, filas = bloque
                if titulo:
                    out += [f"**{titulo}**", ""]
                out.append("| " + " | ".join(encabezados) + " |")
                out.append("|" + "|".join([":--"] + ["--:"] * (len(encabezados) - 1)) + "|")
                out += ["| " + " | ".join(fila) + " |" for fila in filas]
                out.append("")
    ruta.write_text("\n".join(out), encoding="utf-8")


def fijo(x, decimales=4):
    return f"{x:.{decimales}f}"


def cient(x, cifras=4):
    return f"{x:.{cifras - 1}e}"


def enumerar(elementos):
    """["a", "b", "c"] -> "a, b y c"."""
    return " y ".join([", ".join(elementos[:-1])] * (len(elementos) > 1) + elementos[-1:])


def dif_pct(pr, ideal):
    """Diferencia porcentual de PR respecto del gas ideal."""
    return 100.0 * (pr - ideal) / abs(ideal)


# ════════════════════════════════════════════════════════════════════════════
# Casos y solución
# ════════════════════════════════════════════════════════════════════════════

def rango(inicio, fin, paso):
    """inicio, inicio + paso, ..., fin (ambos incluidos)."""
    return [inicio + paso * k for k in range(int(round((fin - inicio) / paso)) + 1)]


def nuevo_caso(datos, estudio, etiqueta, T, P, razon):
    """Un caso: la alimentación de referencia con H2 = razon · CO."""
    sp = datos["especies"]
    n0 = modelo.vector_n0(datos, datos["casos"]["referencia"]["n0_mol"])
    n0[sp.index("H2")] = razon * n0[sp.index("CO")]
    return {"estudio": estudio, "etiqueta": etiqueta, "T": float(T), "P": float(P),
            "razon": float(razon), "n0": n0}


def casos_de_un_estudio(datos, estudio, valores):
    """Lista de casos que cambian una sola variable respecto de la referencia."""
    ref = datos["casos"]["referencia"]
    razon_ref = ref["n0_mol"]["H2"] / ref["n0_mol"]["CO"]
    if estudio == "T":
        return [nuevo_caso(datos, "T", f"{v:g} K", v, ref["P_bar"], razon_ref) for v in valores]
    if estudio == "P":
        return [nuevo_caso(datos, "P", f"{v:g} bar", ref["T_K"], v, razon_ref) for v in valores]
    return [nuevo_caso(datos, "H2/CO", f"H2/CO = {v:g}", ref["T_K"], ref["P_bar"], v) for v in valores]


def casos_tabla_1(datos):
    """{estudio: casos} de la Tabla 1; la referencia (H2/CO = 2.5) entra en H2/CO."""
    c = datos["casos"]
    razon_ref = c["referencia"]["n0_mol"]["H2"] / c["referencia"]["n0_mol"]["CO"]
    razones = sorted(set(c["relaciones_H2_CO"]) | {razon_ref})
    return {"T": casos_de_un_estudio(datos, "T", c["temperaturas_K"]),
            "P": casos_de_un_estudio(datos, "P", c["presiones_bar"]),
            "H2/CO": casos_de_un_estudio(datos, "H2/CO", razones)}


def casos_barridos(datos):
    """{estudio: casos} de los barridos finos de las figuras."""
    b = datos["casos"]["barridos_finos"]
    return {"T": casos_de_un_estudio(datos, "T", rango(*b["T_K"])),
            "P": casos_de_un_estudio(datos, "P", rango(*b["P_bar"])),
            "H2/CO": casos_de_un_estudio(datos, "H2/CO", rango(*b["H2_CO"]))}


_K = {}
_SOLUCIONES = {}


def constantes(datos, T):
    """constantes_equilibrio(T), calculadas una sola vez por temperatura."""
    if T not in _K:
        _K[T] = modelo.constantes_equilibrio(datos, T)
    return _K[T]


def clave(caso):
    return (caso["T"], caso["P"], tuple(caso["n0"]))


def resolver(datos, caso):
    """{modelo: resultado} de un caso, con indicadores e indicador D. Un caso
    que ya se resolvió (la referencia aparece en los tres estudios) no se repite."""
    if clave(caso) not in _SOLUCIONES:
        lnK = constantes(datos, caso["T"])["lnK"]
        ideal, pr = modelo.resolver_caso(datos, caso["n0"], caso["T"], caso["P"], lnK)
        for res in (ideal, pr):
            res["ind"] = modelo.indicadores(datos, caso["n0"], res["n"])
            res["D"], res["detalle_D"] = modelo.indicador_condensacion(
                datos, res["y"], caso["T"], caso["P"])
        _SOLUCIONES[clave(caso)] = {"ideal": ideal, "PR": pr}
    return _SOLUCIONES[clave(caso)]


def casos_unicos(estudios):
    """Casos de todos los estudios sin repetir la referencia."""
    vistos, unicos = set(), []
    for casos in estudios.values():
        for caso in casos:
            if clave(caso) not in vistos:
                vistos.add(clave(caso))
                unicos.append(caso)
    return unicos


def condiciones(caso):
    return f"{caso['T']:g} K, {caso['P']:g} bar, H2/CO = {caso['razon']:g}"


# ════════════════════════════════════════════════════════════════════════════
# Secciones del reporte
# ════════════════════════════════════════════════════════════════════════════

def reporte_datos(datos):
    sp = datos["especies"]
    ref = datos["casos"]["referencia"]
    seccion("1. SISTEMA, DATOS Y FUENTES")
    texto(*[f"{nombre}: {r['texto']}" for nombre, r in datos["reacciones"].items()],
          "La water-gas shift no es una reacción aparte: es R1 − R2.",
          f"Referencia: {ref['T_K']:g} K, {ref['P_bar']:g} bar; alimentación (mol): "
          + ", ".join(f"{s} {v:g}" for s, v in ref["n0_mol"].items() if v > 0),
          f"Estado estándar: gas ideal puro a P° = {datos['_meta']['presion_estandar_bar']:g} bar. "
          f"R = {modelo.R_J} J/(mol K) en K y {modelo.R_CM3} cm³ bar/(mol K) en Peng–Robinson.")
    origen = {s: f"JANAF {datos['janaf'][s]['tabla']}" for s in modelo.ESPECIES_JANAF}
    origen["CH3OH"] = "SVA C.1 y C.4, ec. 13.18"
    origen["DME"] = "NIST y Chao (1986), ec. 13.18"
    filas = []
    for s in sp:
        if s in modelo.ESPECIES_JANAF:
            h, g = (1000.0 * datos["janaf"][s][c]["298.15"] for c in ("dHf_kJ", "dGf_kJ"))
        else:
            h, g = modelo.formacion_298(datos, s)
        crit = datos["criticas"][s]
        filas.append([s, fijo(h / 1000, 3), fijo(g / 1000, 3), fijo(crit["Tc"], 2),
                      fijo(crit["Pc"], 2), fijo(crit["omega"], 3), origen[s]])
    tabla(["especie", "ΔH°f,298 (kJ/mol)", "ΔG°f,298 (kJ/mol)", "Tc (K)", "Pc (bar)", "ω",
           "origen de ΔG°f(T) y ΔH°f(T)"], filas, "Propiedades de formación y críticas")
    cp = {"CH3OH": datos["sva"]["CH3OH"]["Cp_R"], "DME": datos["dme"]["Cp_R_ajuste"]}
    cp.update({el: datos["sva"][el]["Cp_R"] for el in ("C(grafito)", "H2", "O2")})
    tabla(["especie", "A", "B·10³", "C·10⁶", "D·10⁻⁵"],
          [[s, fijo(c["A"], 3), fijo(c["B"] * 1e3, 3), fijo(c["C"] * 1e6, 3), fijo(c["D"] * 1e-5, 3)]
           for s, c in cp.items()],
          "Cp/R = A + B T + C T² + D T⁻² de las reacciones de formación (ec. 13.18)")
    texto("", "Fuentes:",
          f"- JANAF: {datos['janaf']['_fuente']}",
          f"- SVA: {datos['sva']['_fuente']}",
          *[f"- DME, {k}: {v}" for k, v in datos["dme"]["_fuentes"].items()],
          f"- Críticas: {datos['criticas']['_fuente']}",
          f"- Antoine: {datos['antoine_nist']['_fuente']}")


def reporte_comprobaciones(datos):
    """Los dos cálculos que el JSON pide rehacer para el DME."""
    seccion("2. COMPROBACIÓN DE LOS DATOS DEL DME")
    (A, B, C), error = modelo.ajuste_cp_dme(datos)
    json_cp = datos["dme"]["Cp_R_ajuste"]
    difs = [abs(A / json_cp["A"] - 1), abs(B / json_cp["B"] - 1), abs(C / json_cp["C"] - 1)]
    nivel = "PASS" if max(difs) < 1e-5 else "FAIL"
    texto(f"[{nivel}] Ajuste de Cp/R con numpy.polyfit sobre los 6 puntos de Chao:",
          f"       recalculado: A = {A:.5f}, B = {B:.5e}, C = {C:.5e}",
          f"       JSON:        A = {json_cp['A']:.5f}, B = {json_cp['B']:.5e}, C = {json_cp['C']:.5e}",
          f"       diferencia relativa máxima {max(difs):.1e} (< 1e-5); "
          f"error máximo del ajuste {error:.2f} J/(mol K)")
    g = modelo.gf298_dme(datos)
    nivel2 = "PASS" if abs(g - datos["dme"]["Gf298"]) < 0.05 else "FAIL"
    texto(f"[{nivel2}] ΔG°f,298 del DME = ΔH°f − T0·ΔS°f = {g:.1f} J/mol "
          f"(JSON: {datos['dme']['Gf298']:.1f} J/mol)")
    return nivel == "PASS" and nivel2 == "PASS"


def reporte_K(datos, temperaturas):
    sp = datos["especies"]
    seccion("3. ΔG°f(T), ΔH°f(T) Y CONSTANTES DE EQUILIBRIO")
    interpoladas = [T for T in temperaturas if constantes(datos, T)["interpolado"]]
    if interpoladas:
        texto("AVISO: " + enumerar([f"{T:g} K" for T in interpoladas]) + " no están en la malla de "
              "JANAF (cada 100 K). ΔG°f y ΔH°f de CO, CO2 y H2O se interpolan linealmente "
              "entre los dos puntos vecinos. En 400, 500 y 600 K se usa el valor tabulado.")
    for campo, nombre in (("dGf", "ΔG°f(T), kJ/mol"), ("dHf", "ΔH°f(T), kJ/mol")):
        tabla(["T (K)"] + sp,
              [[f"{T:g}"] + [fijo(v / 1000, 3) for v in constantes(datos, T)[campo]]
               for T in temperaturas], nombre)
    filas = []
    for T in temperaturas:
        k = constantes(datos, T)
        for j, nombre in enumerate(datos["reacciones"]):
            filas.append([f"{T:g}" if j == 0 else "", nombre, fijo(k["dG"][j] / 1000, 3),
                          fijo(k["dH"][j] / 1000, 3), cient(k["K"][j]), fijo(k["lnK"][j], 4)])
    tabla(["T (K)", "reacción", "ΔG° (kJ/mol)", "ΔH° (kJ/mol)", "K", "ln K"], filas,
          "Constantes de equilibrio, K = exp(−ΔG°/RT)")


def filas_lado_a_lado(etiqueta, ideal, pr, formatos):
    """Tres renglones por caso: gas ideal, PR y la diferencia porcentual.
    `ideal` y `pr` son listas de números; `formatos`, sus decimales."""
    return [[etiqueta, "gas ideal"] + [fijo(v, d) for v, d in zip(ideal, formatos)],
            ["", "PR"] + [fijo(v, d) for v, d in zip(pr, formatos)],
            ["", "dif. %"] + [f"{dif_pct(p, i):+.2f}" for p, i in zip(pr, ideal)]]


def reporte_estudio(datos, numero, titulo, casos):
    sp = datos["especies"]
    seccion(f"{numero}. {titulo}")
    texto("dif. % = 100·(PR − gas ideal)/|gas ideal|. Un avance negativo es una reacción "
          "en reversa; X_CO2 < 0 significa que se forma CO2.")
    avances, rendimientos, moles_n, fracciones = [], [], [], []
    for caso in casos:
        sol = resolver(datos, caso)
        i, p = sol["ideal"], sol["PR"]

        def lista(res, claves):
            return [res["ind"][c] for c in claves]

        avances += filas_lado_a_lado(
            caso["etiqueta"],
            list(i["xi"]) + lista(i, ("X_CO", "X_CO2", "n_MeOH", "n_DME")) + [i["n_total"]],
            list(p["xi"]) + lista(p, ("X_CO", "X_CO2", "n_MeOH", "n_DME")) + [p["n_total"]],
            (4, 4, 4, 4, 4, 4, 4, 3))
        claves = ("Y_MeOH", "Y_DME", "S_MeOH", "S_DME", "S_H2O", "S_DME_C")
        rendimientos += filas_lado_a_lado(caso["etiqueta"], lista(i, claves), lista(p, claves), (4,) * 6)
        moles_n += filas_lado_a_lado(caso["etiqueta"], i["n"], p["n"], (4,) * 6)
        fracciones += filas_lado_a_lado(caso["etiqueta"], i["y"], p["y"], (5,) * 6)
    tabla(["caso", "modelo", "ξ1 (mol)", "ξ2 (mol)", "ξ3 (mol)", "X_CO", "X_CO2",
           "n_MeOH (mol)", "n_DME (mol)", "n_total (mol)"], avances,
          "Avances, conversiones y producción")
    tabla(["caso", "modelo", "Y_MeOH", "Y_DME", "S_MeOH", "S_DME", "S_H2O", "S_DME (base C)"],
          rendimientos, "Rendimientos (por mol de CO + CO2 alimentado) y selectividades "
          "(sobre MeOH + DME + H2O)")
    tabla(["caso", "modelo"] + [f"n_{s}" for s in sp], moles_n, "Moles en el equilibrio, n_i (mol)")
    tabla(["caso", "modelo"] + [f"y_{s}" for s in sp], fracciones, "Fracciones mol, y_i")


def reporte_pr(datos, unicos, todos):
    sp = datos["especies"]
    seccion("7. PENG–ROBINSON: Z, φ EN LA MEZCLA Y K_φ POR CASO")
    texto("φ_i es el coeficiente de fugacidad de la especie i en la mezcla, a la composición "
          "de equilibrio. K_φ,j = Π φ_i^ν_ij; K_j = K_φ,j · K_y,j · (P/P°)^δ_j.")
    filas = []
    for caso in unicos:
        pr = resolver(datos, caso)["PR"]
        filas.append([condiciones(caso), fijo(pr["Z"], 4), str(pr["n_raices"])]
                     + [fijo(v, 4) for v in pr["phi"]] + [fijo(v, 4) for v in pr["Kphi"]])
    tabla(["caso", "Z", "raíces"] + [f"φ_{s}" for s in sp] + ["K_φ1", "K_φ2", "K_φ3"], filas)
    tres = [c for c in todos if resolver(datos, c)["PR"]["n_raices"] == 3]
    if tres:
        texto("", "AVISO: la cúbica de PR tiene tres raíces reales mayores que B (posible "
              "región de dos fases) en: " + "; ".join(condiciones(c) for c in tres))
    else:
        texto("", f"La cúbica de PR tiene una sola raíz real mayor que B en los {len(todos)} "
              "casos resueltos (Tabla 1 y barridos): no hay raíz de líquido.")


def reporte_condensacion(datos, unicos, todos):
    seccion("8. INDICADOR DE CONDENSACIÓN")
    texto("D = Σ y_i·P/Psat_i(T) sobre metanol y agua, solo si T < Tc,i. D ≥ 1 indica posible "
          "fase líquida.", "Es un criterio aproximado (Raoult, líquido ideal), no un cálculo de "
          "dos fases. Psat con Antoine del NIST WebBook.")
    temperaturas = sorted({c["T"] for c in unicos})
    filas, notas = [], []
    for T in temperaturas:
        fila = [f"{T:g}"]
        for especie in modelo.CONDENSABLES:
            Tc = datos["criticas"][especie]["Tc"]
            ant = datos["antoine_nist"][especie]
            if T >= Tc:
                fila.append("supercrítico")
                continue
            psat, dentro = modelo.psat_antoine(datos, especie, T)
            fila.append(fijo(psat, 2) + ("" if dentro else " *"))
            if not dentro:
                notas.append(f"AVISO: * Antoine de {especie} extrapolado a {T:g} K "
                             f"(válido de {ant['T_min']:g} a {ant['T_max']:g} K).")
        filas.append(fila)
    tabla(["T (K)", "Psat CH3OH (bar)", "Psat H2O (bar)"], filas, "Presiones de saturación usadas")
    texto(*notas)
    filas = []
    for caso in unicos:
        for m in MODELOS:
            res = resolver(datos, caso)[m]
            terminos = [fijo(d["termino"], 4) if d["aplica"] else "—" for d in res["detalle_D"]]
            filas.append([condiciones(caso) if m == "ideal" else "", NOMBRE_MODELO[m]]
                         + terminos + [fijo(res["D"], 4), "posible líquido" if res["D"] >= 1 else ""])
    tabla(["caso", "modelo", "y·P/Psat CH3OH", "y·P/Psat H2O", "D", "aviso"], filas,
          "Indicador D por caso")
    con_liquido = [(c, m) for c in todos for m in MODELOS if resolver(datos, c)[m]["D"] >= 1]
    peor = max(((resolver(datos, c)[m]["D"], c, m) for c in todos for m in MODELOS),
               key=lambda t: t[0])
    texto("", f"D máximo en todos los casos (Tabla 1 y barridos): {peor[0]:.4f} "
          f"({condiciones(peor[1])}, {NOMBRE_MODELO[peor[2]]}).")
    if con_liquido:
        texto("AVISO: D ≥ 1 en: " + "; ".join(f"{condiciones(c)} ({NOMBRE_MODELO[m]})"
                                              for c, m in con_liquido))
    else:
        texto("Ningún caso llega a D ≥ 1.")


# ════════════════════════════════════════════════════════════════════════════
# Validaciones
# ════════════════════════════════════════════════════════════════════════════

def nivel(cumple):
    return "PASS" if cumple else "FAIL"


def validar_balances(datos, todos):
    A = modelo.matriz_atomos(datos)
    peor = max(np.abs(A @ (resolver(datos, c)[m]["n"] - c["n0"])).max()
               for c in todos for m in MODELOS)
    validacion(1, "Balance de elementos", nivel(peor < 1e-9),
               f"máx |entrada − salida| de C, H y O = {peor:.1e} mol (< 1e-9) "
               f"en {len(todos)} casos × 2 modelos")


def validar_factibilidad(datos, todos):
    resultados = [resolver(datos, c)[m] for c in todos for m in MODELOS]
    n_min = min(r["n"].min() for r in resultados)
    suma = max(abs(r["y"].sum() - 1.0) for r in resultados)
    validacion(2, "Factibilidad física", nivel(n_min > 0 and suma < 1e-12),
               f"mínima n_i = {n_min:.4e} mol (> 0); máx |Σy_i − 1| = {suma:.1e}")


def validar_convergencia(datos, unicos, todos):
    r_max = max(resolver(datos, c)[m]["r_max"] for c in todos for m in MODELOS)
    converge = all(resolver(datos, c)[m]["converge"] for c in todos for m in MODELOS)
    dispersion, peor_r = 0.0, 0.0
    for caso in unicos:
        lnK = constantes(datos, caso["T"])["lnK"]
        for m in MODELOS:
            xis, r = modelo.unicidad(datos, caso["n0"], caso["T"], caso["P"], lnK, m, cuantos=8)
            dispersion = max(dispersion, np.abs(xis - resolver(datos, caso)[m]["xi"]).max())
            peor_r = max(peor_r, r)
    cumple = converge and r_max < 1e-8 and peor_r < 1e-8 and dispersion < 1e-6
    validacion(3, "Convergencia y unicidad", nivel(cumple),
               f"máx |r_j| = {r_max:.1e} (< 1e-8) en {len(todos)} casos × 2 modelos",
               f"8 arranques al azar por caso de la Tabla 1 ({len(unicos)} casos × 2 modelos): "
               f"máx |r_j| = {peor_r:.1e},",
               f"diferencia máxima de ξ contra la solución reportada = {dispersion:.1e} mol (< 1e-6)")


def validar_wgs(datos):
    filas, peor = [], 0.0
    for T in (400, 500, 600):
        K = modelo.constantes_equilibrio(datos, T)["K"]
        log_janaf = sum(signo * datos["janaf"][s]["logKf"][str(T)]
                        for s, signo in (("CO2", 1), ("CO", -1), ("H2O", -1)))
        dif = 100.0 * (K[0] / K[1] / 10.0 ** log_janaf - 1.0)
        peor = max(peor, abs(dif))
        filas.append(f"{T} K: K1/K2 = {K[0] / K[1]:.3f}; JANAF (log Kf) = {10.0 ** log_janaf:.3f}; "
                     f"dif. = {dif:+.3f} %")
    validacion(4, "K de la WGS (K1/K2) contra log Kf de JANAF", nivel(peor < 0.5),
               *filas, f"diferencia máxima {peor:.3f} % (< 0.5 %; log Kf viene con 3 decimales)")


def validar_dme(datos):
    sp = datos["especies"]
    filas = []
    for T in (400, 500, 600):
        g_1318 = modelo.propiedades_formacion(datos, T)[0][sp.index("DME")]
        g_directo = modelo.dgf_dme_directo(datos, T)
        dif = g_1318 - g_directo
        efecto = 100.0 * (np.exp(-dif / (modelo.R_J * T)) - 1.0)
        filas.append(f"{T} K: ec. 13.18 = {g_1318:.1f}; directo (Chao + JANAF) = {g_directo:.1f}; "
                     f"dif. = {dif:+.1f} J/mol; efecto en K3 = {efecto:+.2f} %")
    validacion(5, "ΔG°f(T) del DME: ec. 13.18 contra el cálculo directo", "info",
               *filas, "dif. = ec. 13.18 − directo. Efecto en K3 = cuánto cambia la K3 del modelo "
               "(ec. 13.18) respecto de la que daría el cálculo directo.",
               "El cálculo directo usa H°(T) − H°(0) y S° de Chao y H − H(Tr) y S de C-002, "
               "H-050 y O-029, sin el ajuste de Cp.")


def validar_limite_ideal(datos):
    ref = datos["casos"]["referencia"]
    caso = nuevo_caso(datos, "límite", "P baja", ref["T_K"], 0.01,
                      ref["n0_mol"]["H2"] / ref["n0_mol"]["CO"])
    ideal, pr = modelo.resolver_caso(datos, caso["n0"], caso["T"], caso["P"])
    d_phi = np.abs(pr["phi"] - 1.0).max()
    d_xi = np.abs(pr["xi"] - ideal["xi"]).max()
    cumple = d_phi < 1e-4 and d_xi < 1e-5 and ideal["converge"] and pr["converge"]
    validacion(6, "Límite de gas ideal (P = 0.01 bar, referencia)", nivel(cumple),
               f"máx |φ_i − 1| = {d_phi:.1e} (< 1e-4); máx |ξ_PR − ξ_ideal| = {d_xi:.1e} mol (< 1e-5)",
               "ξ ideal = " + ", ".join(f"{v:.6e}" for v in ideal["xi"]) + " mol")


def validar_virial(datos):
    from core.nonideal import phi_pitzer
    sp = datos["especies"]
    Tc, Pc, omega = modelo.criticas(datos)
    T, P = datos["casos"]["referencia"]["T_K"], 10.0
    filas = []
    for i, s in enumerate(sp):
        puro = np.zeros(len(sp))
        puro[i] = 1.0
        phi_pr = modelo.pr_phi(puro, T, P, Tc, Pc, omega)[0][i]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            virial = phi_pitzer(T, P, Tc[i], Pc[i], omega[i])
        filas.append(f"{s:6s} PR = {phi_pr:.4f}; virial = {virial['phi']:.4f}; "
                     f"dif. = {dif_pct(phi_pr, virial['phi']):+.2f} %"
                     + ("" if virial["valido"] else "  (virial fuera de su zona de validez)"))
    validacion(7, f"φ de especie pura: PR contra la virial de Pitzer ({T:g} K, {P:g} bar)", "info",
               *filas)


def validar_gibbs(datos):
    """El caso de referencia ideal contra core.gibbs.minimizar_gibbs con los
    mismos ΔG°f. El DME entra como CH3OCH3 para que core lea su fórmula."""
    from core.gibbs import minimizar_gibbs
    sp = datos["especies"]
    ref = datos["casos"]["referencia"]
    nombres = ["CH3OCH3" if s == "DME" else s for s in sp]
    n0 = modelo.vector_n0(datos, ref["n0_mol"])
    k = constantes(datos, float(ref["T_K"]))
    ideal, _ = modelo.resolver_caso(datos, n0, ref["T_K"], ref["P_bar"], k["lnK"])
    res = minimizar_gibbs(nombres, dict(zip(nombres, k["dGf"])), dict(zip(nombres, n0)),
                          T=ref["T_K"], P=ref["P_bar"], P0=datos["_meta"]["presion_estandar_bar"])
    n_gibbs = np.array([res.n[s] for s in nombres])
    dif = np.abs(n_gibbs - ideal["n"]).max()
    validacion(8, "Minimización de Gibbs (core.gibbs.minimizar_gibbs), referencia ideal",
               nivel(dif < 1e-6),
               "n por avances = " + ", ".join(fijo(v, 6) for v in ideal["n"]) + " mol",
               "n por Gibbs   = " + ", ".join(fijo(v, 6) for v in n_gibbs) + " mol",
               f"máx |Δn_i| = {dif:.1e} mol (< 1e-6). Rango de la matriz atómica = "
               f"{np.linalg.matrix_rank(modelo.matriz_atomos(datos))}: 6 − 3 = 3 reacciones "
               "independientes.")


def validar_tendencias(datos, tabla_1, barridos):
    lineas, cumple = [], True
    for estudio, sentido, palabra in (("T", -1, "baja al subir T"), ("P", 1, "sube al subir P")):
        for m in MODELOS:
            for origen, casos in (("Tabla 1", tabla_1[estudio]), ("barrido", barridos[estudio])):
                x = np.array([resolver(datos, c)[m]["ind"]["X_CO"] for c in casos])
                ok = bool(np.all(sentido * np.diff(x) > 0))
                cumple = cumple and ok
                lineas.append(f"X_CO {palabra}, {NOMBRE_MODELO[m]}, {origen}: "
                              f"{x[0]:.4f} → {x[-1]:.4f} ({'monótona' if ok else 'NO monótona'})")
    validacion(9, "Tendencias (reacciones exotérmicas con Δν < 0)", nivel(cumple), *lineas)


def reporte_validaciones(datos, tabla_1, barridos):
    seccion("9. VALIDACIONES")
    unicos = casos_unicos(tabla_1)
    todos = casos_unicos({**tabla_1, **{f"b{k}": v for k, v in barridos.items()}})
    validar_balances(datos, todos)
    validar_factibilidad(datos, todos)
    validar_convergencia(datos, unicos, todos)
    validar_wgs(datos)
    validar_dme(datos)
    validar_limite_ideal(datos)
    validar_virial(datos)
    validar_gibbs(datos)
    validar_tendencias(datos, tabla_1, barridos)
    cuenta = {n: sum(1 for _, v in VALIDACIONES if v == n) for n in ("PASS", "FAIL", "info")}
    texto("", f"RESULTADO: {cuenta['PASS']} PASS, {cuenta['FAIL']} FAIL, "
          f"{cuenta['info']} informativas (5 y 7 no tienen criterio de aprobación).")
    return cuenta["FAIL"] == 0


# ════════════════════════════════════════════════════════════════════════════
# CSV
# ════════════════════════════════════════════════════════════════════════════

def num(x):
    return f"{x:.10g}"


def encabezado_csv(datos):
    sp = datos["especies"]
    return (["estudio", "caso", "modelo", "T_K", "P_bar", "H2_CO"]
            + [f"n0_{s}_mol" for s in sp] + ["xi1_mol", "xi2_mol", "xi3_mol"]
            + [f"n_{s}_mol" for s in sp] + ["n_total_mol"] + [f"y_{s}" for s in sp]
            + ["X_CO", "X_CO2", "Y_MeOH", "Y_DME", "S_MeOH", "S_DME", "S_H2O", "S_DME_base_C"]
            + ["Z"] + [f"phi_{s}" for s in sp] + ["Kphi_R1", "Kphi_R2", "Kphi_R3"]
            + ["raices_PR", "D_condensacion", "max_abs_r"])


def fila_csv(caso, res):
    ind = res["ind"]
    return ([caso["estudio"], caso["etiqueta"], res["modelo"], num(caso["T"]), num(caso["P"]),
             num(caso["razon"])]
            + [num(v) for v in caso["n0"]] + [num(v) for v in res["xi"]]
            + [num(v) for v in res["n"]] + [num(res["n_total"])] + [num(v) for v in res["y"]]
            + [num(ind[c]) for c in ("X_CO", "X_CO2", "Y_MeOH", "Y_DME", "S_MeOH", "S_DME",
                                     "S_H2O", "S_DME_C")]
            + [num(res["Z"])] + [num(v) for v in res["phi"]] + [num(v) for v in res["Kphi"]]
            + [str(res["n_raices"]), num(res["D"]), f"{res['r_max']:.3e}"])


def escribir_csv(ruta, encabezado, filas):
    with open(ruta, "w", newline="", encoding="utf-8") as f:
        escritor = csv.writer(f)
        escritor.writerow(encabezado)
        escritor.writerows(filas)


def escribir_csv_casos(datos, ruta, estudios):
    filas = [fila_csv(c, resolver(datos, c)[m])
             for casos in estudios.values() for c in casos for m in MODELOS]
    escribir_csv(ruta, encabezado_csv(datos), filas)


def escribir_csv_K(datos, ruta, temperaturas):
    filas = []
    for T in temperaturas:
        k = constantes(datos, T)
        for j, nombre in enumerate(datos["reacciones"]):
            filas.append([num(T), nombre, num(k["dG"][j]), num(k["dH"][j]), num(k["K"][j]),
                          num(k["lnK"][j]), "si" if k["interpolado"] else "no"])
    escribir_csv(ruta, ["T_K", "reaccion", "dG_J_mol", "dH_J_mol", "K", "lnK",
                        "JANAF_interpolado"], filas)


# ════════════════════════════════════════════════════════════════════════════
# Figuras
# ════════════════════════════════════════════════════════════════════════════

def estilo_figuras():
    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 10, "legend.fontsize": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
        "xtick.color": "#666666", "ytick.color": "#666666",
        "xtick.labelcolor": "#191919", "ytick.labelcolor": "#191919",
        "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.8,
        "lines.linewidth": 2.0, "lines.markersize": 7.5, "legend.frameon": False,
        "savefig.dpi": 200, "savefig.bbox": "tight", "figure.facecolor": "white"})


def trazar_serie(ax, datos, x_de, valor_de, barrido, puntos, color, marcador, rotulo):
    """Una cantidad contra x: línea continua = PR, punteada = gas ideal;
    marcadores en los puntos de la Tabla 1 (llenos = PR, huecos = gas ideal)."""
    for m, estilo, cara, talla in (("ideal", "--", "white", 10.0), ("PR", "-", color, 6.0)):
        ax.plot([x_de(c) for c in barrido],
                [valor_de(resolver(datos, c)[m]) for c in barrido], estilo, color=color)
        ax.plot([x_de(c) for c in puntos],
                [valor_de(resolver(datos, c)[m]) for c in puntos], linestyle="none",
                marker=marcador, color=color, markerfacecolor=cara, markeredgewidth=1.5,
                markersize=talla)
        ax.plot([], [], estilo, marker=marcador, color=color, markerfacecolor=cara,
                markeredgewidth=1.5, markersize=talla,
                label=f"{rotulo}, {'PR' if m == 'PR' else 'gas ideal'}")


def figura_efecto(datos, ruta, barrido, puntos, x_de, etiqueta_x):
    """Dos paneles: (a) conversiones de CO y CO2; (b) moles de metanol y DME."""
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10.5, 4.3))
    for especie, clave_x in (("CO", "X_CO"), ("CO2", "X_CO2")):
        trazar_serie(ax_a, datos, x_de, lambda r, k=clave_x: r["ind"][k], barrido, puntos,
                     COLOR[especie], MARCADOR[especie], f"$X$ de {ROTULO[especie]}")
    ax_a.axhline(0.0, color="#999999", linewidth=0.8)
    ax_a.set_ylabel("Conversión, $X$ (–)")
    for especie, clave_n in (("CH3OH", "n_MeOH"), ("DME", "n_DME")):
        trazar_serie(ax_b, datos, x_de, lambda r, k=clave_n: r["ind"][k], barrido, puntos,
                     COLOR[especie], MARCADOR[especie], ROTULO[especie])
    ax_b.set_ylabel("Moles en el equilibrio, $n$ (mol)")
    for ax, letra in ((ax_a, "(a)"), (ax_b, "(b)")):
        ax.set_xlabel(etiqueta_x)
        ax.set_title(letra, loc="left", fontsize=10, color="#191919")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.tight_layout()
    fig.savefig(ruta)
    plt.close(fig)


def rotulo_reaccion(texto_reaccion):
    """"CO2 + 3 H2 = CH3OH + H2O" con subíndices y ⇌ para la leyenda."""
    return re.sub(r"(?<=[A-Za-z])(\d)", r"$_\1$", texto_reaccion).replace("=", "⇌")


def inverso_1000(x):
    """1000/x sin aviso de división entre cero (matplotlib prueba x = 0)."""
    x = np.asarray(x, dtype=float)
    return np.divide(1000.0, x, out=np.full_like(x, np.inf), where=x != 0)


def figura_lnK(datos, ruta, temperaturas, marcadas):
    fig, ax = plt.subplots(figsize=(7.6, 4.3))
    for j, nombre in enumerate(datos["reacciones"]):
        ax.plot([1000.0 / T for T in temperaturas],
                [constantes(datos, T)["lnK"][j] for T in temperaturas], "-",
                color=COLOR_REACCION[j])
        ax.plot([1000.0 / T for T in marcadas], [constantes(datos, T)["lnK"][j] for T in marcadas],
                linestyle="none", marker="os^"[j], color=COLOR_REACCION[j],
                label=f"{nombre}: {rotulo_reaccion(datos['reacciones'][nombre]['texto'])}")
    ax.set_xlabel("1000/$T$ (K$^{-1}$)")
    ax.set_ylabel("ln $K$ (–)")
    arriba = ax.secondary_xaxis("top", functions=(inverso_1000, inverso_1000))
    arriba.set_xticks(marcadas)
    arriba.set_xlabel("$T$ (K)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.tight_layout()
    fig.savefig(ruta)
    plt.close(fig)


def figura_phi(datos, ruta, barrido, puntos):
    sp = datos["especies"]
    fig, ax = plt.subplots(figsize=(6.8, 4.3))
    ax.axhline(1.0, color="#666666", linestyle="--", linewidth=1.5, label="gas ideal ($\\hat{\\phi}_i$ = 1)")
    for i, s in enumerate(sp):
        ax.plot([c["P"] for c in barrido], [resolver(datos, c)["PR"]["phi"][i] for c in barrido],
                "-", color=COLOR[s])
        ax.plot([c["P"] for c in puntos], [resolver(datos, c)["PR"]["phi"][i] for c in puntos],
                linestyle="none", marker=MARCADOR[s], color=COLOR[s])
        ax.plot([], [], "-", marker=MARCADOR[s], color=COLOR[s], label=ROTULO[s])
    ax.set_xlabel("Presión, $P$ (bar)")
    ax.set_ylabel("Coeficiente de fugacidad en la mezcla, $\\hat{\\phi}_i$ (–)")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.tight_layout()
    fig.savefig(ruta)
    plt.close(fig)


def hacer_figuras(datos, tabla_1, barridos):
    estilo_figuras()
    T_barrido = [c["T"] for c in barridos["T"]]
    figura_lnK(datos, SALIDAS / "fig1_lnK_vs_T.png", T_barrido, [c["T"] for c in tabla_1["T"]])
    figura_efecto(datos, SALIDAS / "fig2_efecto_T.png", barridos["T"], tabla_1["T"],
                  lambda c: c["T"], "Temperatura, $T$ (K)")
    figura_efecto(datos, SALIDAS / "fig3_efecto_P.png", barridos["P"], tabla_1["P"],
                  lambda c: c["P"], "Presión, $P$ (bar)")
    figura_efecto(datos, SALIDAS / "fig4_efecto_H2_CO.png", barridos["H2/CO"], tabla_1["H2/CO"],
                  lambda c: c["razon"], "Relación H$_2$/CO en la alimentación (mol/mol)")
    figura_phi(datos, SALIDAS / "fig5_phi_vs_P.png", barridos["P"], tabla_1["P"])


def reporte_archivos(datos):
    ref = datos["casos"]["referencia"]
    seccion("10. FIGURAS Y ARCHIVOS")
    texto("Línea continua = Peng–Robinson; punteada = gas ideal; marcadores en los puntos de la "
          "Tabla 1 (llenos = PR, huecos = gas ideal).",
          "- fig1_lnK_vs_T.png — ln K de R1, R2 y R3 contra 1000/T.",
          f"- fig2_efecto_T.png — (a) X_CO y X_CO2, (b) moles de metanol y DME contra T, a {ref['P_bar']:g} bar.",
          f"- fig3_efecto_P.png — los mismos dos paneles contra P, a {ref['T_K']:g} K.",
          f"- fig4_efecto_H2_CO.png — los mismos dos paneles contra H2/CO, a {ref['T_K']:g} K y {ref['P_bar']:g} bar.",
          f"- fig5_phi_vs_P.png — φ en la mezcla de las 6 especies contra P a {ref['T_K']:g} K, "
          "en la composición de equilibrio de cada presión.",
          "- tabla_K.csv — por T y reacción: ΔG°, ΔH°, K y ln K.",
          "- resultados_casos.csv — una fila por caso de la Tabla 1 y modelo.",
          "- barridos.csv — los barridos finos de las figuras.",
          "- RESULTADOS.md — este reporte.")


# ════════════════════════════════════════════════════════════════════════════
# Programa principal
# ════════════════════════════════════════════════════════════════════════════

def main():
    datos = modelo.cargar_datos(AQUI / "datos_proyecto.json")
    SALIDAS.mkdir(exist_ok=True)
    print("PROYECTO FINAL DE EQUILIBRIO QUÍMICO — síntesis de metanol y DME (Otoño 2026)")

    tabla_1 = casos_tabla_1(datos)
    barridos = casos_barridos(datos)
    unicos = casos_unicos(tabla_1)
    todos = casos_unicos({**tabla_1, **{f"b{k}": v for k, v in barridos.items()}})
    T_tabla = sorted({400.0} | {c["T"] for c in tabla_1["T"]})
    T_todas = sorted(set(T_tabla) | {c["T"] for c in barridos["T"]})

    reporte_datos(datos)
    datos_ok = reporte_comprobaciones(datos)
    reporte_K(datos, T_tabla)
    ref = datos["casos"]["referencia"]
    reporte_estudio(datos, 4, f"EFECTO DE LA TEMPERATURA ({ref['P_bar']:g} bar, alimentación de "
                    "referencia)", tabla_1["T"])
    reporte_estudio(datos, 5, f"EFECTO DE LA PRESIÓN ({ref['T_K']:g} K, alimentación de referencia)",
                    tabla_1["P"])
    reporte_estudio(datos, 6, f"EFECTO DE LA RELACIÓN H2/CO ({ref['T_K']:g} K, {ref['P_bar']:g} bar; "
                    "CO y CO2 fijos)", tabla_1["H2/CO"])
    reporte_pr(datos, unicos, todos)
    reporte_condensacion(datos, unicos, todos)
    validaciones_ok = reporte_validaciones(datos, tabla_1, barridos)

    hacer_figuras(datos, tabla_1, barridos)
    escribir_csv_K(datos, SALIDAS / "tabla_K.csv", T_todas)
    escribir_csv_casos(datos, SALIDAS / "resultados_casos.csv", tabla_1)
    escribir_csv_casos(datos, SALIDAS / "barridos.csv", barridos)
    reporte_archivos(datos)
    escribir_md(SALIDAS / "RESULTADOS.md")
    print(f"\nSalidas en: {SALIDAS}")
    return 0 if (datos_ok and validaciones_ok) else 1


if __name__ == "__main__":
    sys.exit(main())
