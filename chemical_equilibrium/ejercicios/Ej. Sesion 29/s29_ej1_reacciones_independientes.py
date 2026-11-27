"""Sesión 29, Ejercicio 1 — Reacciones independientes por el método matricial,
con dos conjuntos de componentes.

Especies (en este orden): CH4, CO, CO2, H2O, H2, NH3, N2, O2, NO, NO2, N2O,
HCN; elementos C, H, O, N. Todas gaseosas. Solo se pide la estequiometría:
NO se calculan F ni composiciones de equilibrio.

El enunciado da las componentes (criterio 1 de CLAUDE.md), en dos incisos:
  a) CO, H2, N2, O2
  b) CH4, CO2, NH3, H2O

Para cada inciso, con el orden de CLAUDE.md:
  3. Aᵀ con columnas [componentes | no componentes] -> [I | Z] por
     operaciones de renglón
  4. F → −F: [−I | −Z]; −Z da los ν de las componentes
  5. ν completa: −Z sobre la identidad, una columna por reacción, cada
     columna al mínimo entero positivo
  6. reacciones leídas de los signos de ν
  7. Aᵀν = 0
Al final se comparan los dos conjuntos: mismo número de reacciones, mismo
espacio (rango(a) = rango(b) = rango(a ∪ b)) y cada reacción de b) como
combinación lineal de las de a).

Aritmética exacta (fractions) en core/independencia.py. Modelo:
ejercicios/s24_ej4_perclorato/s24_ej4_perclorato_matrices.py.
"""

import pathlib
import sys
from fractions import Fraction

RAIZ = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "core").is_dir())
sys.path.insert(0, str(RAIZ))  # raíz del proyecto
import core.entorno  # noqa: F401

from core.independencia import (comprobar_conservacion, elegir_componentes,
                                escalar_columnas, formatear_matriz,
                                generan_mismo_espacio, matriz_atomica,
                                negar_renglones, nu_completa, nu_por_especie,
                                num_reacciones_independientes, rango,
                                reaccion_desde_columna, reducir_por_componentes,
                                transpuesta)

# ══════════════════════════ DATOS (edítalos aquí) ═════════════════════════
ESPECIES = ["CH4", "CO", "CO2", "H2O", "H2", "NH3", "N2", "O2", "NO", "NO2",
            "N2O", "HCN"]
ELEMENTOS = ["C", "H", "O", "N"]
ALIMENTACION = []                                    # el enunciado no la da
COMPLEMENTO = None
COMPONENTES_ENUNCIADO = {"a": ["CO", "H2", "N2", "O2"],
                         "b": ["CH4", "CO2", "NH3", "H2O"]}


def titulo(t: str) -> None:
    print(f"\n{'=' * 72}\n{t}\n{'=' * 72}")


# %% 1. Matriz atómica A (especies × elementos) y su transpuesta
A, elementos = matriz_atomica(ESPECIES, ELEMENTOS)
At = transpuesta(A)
N = len(ESPECIES)

titulo("1. Matriz atómica A (especies × elementos)")
print(formatear_matriz(A, filas=ESPECIES, columnas=elementos))
print("\nAᵀ (elementos × especies)")
print(formatear_matriz(At, filas=elementos, columnas=ESPECIES))

# %% 2. Rango y número de reacciones independientes
rg = rango(At)
r = num_reacciones_independientes(A)

titulo("2. Rango y reacciones independientes")
print(f"N = {N} especies, rango(A) = rango(Aᵀ) = {rg}")
print(f"r = N − rango = {N} − {rg} = {r}")
print("r no depende de las componentes: es el mismo en los incisos a) y b).")


# %% 3–7. Un inciso completo: componentes, [I | Z], [−I | −Z], ν, reacciones, Aᵀν = 0
def resolver_inciso(letra: str) -> dict:
    """Pasos 3 a 7 con las componentes del inciso; imprime y devuelve todo."""
    comp, criterio = elegir_componentes(ESPECIES, A, ALIMENTACION, COMPLEMENTO,
                                        COMPONENTES_ENUNCIADO[letra])
    red = reducir_por_componentes(At, ESPECIES, comp)
    k = len(comp)
    filas_f = [f"f{i + 1}" for i in range(len(At))]

    titulo(f"{letra}) 3. Componentes y operaciones de renglón sobre Aᵀ")
    print(criterio)
    print(f"\nComponentes (pivotes): {', '.join(comp)}; "
          f"no componentes: {', '.join(red['no_componentes'])}")
    print("\nAᵀ con columnas reordenadas [componentes | no componentes]:")
    print(formatear_matriz(red["inicial"], filas=filas_f,
                           columnas=red["columnas"], corte=k))
    for n, (desc, M) in enumerate(red["pasos"], 1):
        print(f"\nPaso {n}: {desc}")
        print(formatear_matriz(M, filas=filas_f, columnas=red["columnas"], corte=k))
    print("\nMatriz reducida [I | Z]:")
    print(formatear_matriz(red["reducida"], filas=comp,
                           columnas=red["columnas"], corte=k))

    menos_IZ = negar_renglones(red["reducida"])
    titulo(f"{letra}) 4. F → −F en todos los renglones: [−I | −Z]")
    print("−Z contiene directamente los coeficientes ν de las componentes.")
    print(formatear_matriz(menos_IZ, filas=comp, columnas=red["columnas"], corte=k))

    nu_frac, filas_nu = nu_completa(red)
    nu, factores = escalar_columnas(nu_frac)
    nombres = [f"R{letra}{i + 1}" for i in range(len(nu[0]))]
    titulo(f"{letra}) 5. Matriz ν completa: −Z sobre la identidad de las no componentes")
    if any(f != 1 for f in factores):
        print(formatear_matriz(nu_frac, filas=filas_nu, columnas=nombres))
        print("\nCada columna se escala al mínimo entero positivo: "
              + ", ".join(f"{n} ×{f}" for n, f in zip(nombres, factores)) + "\n")
    print(formatear_matriz(nu, filas=filas_nu, columnas=nombres))

    reacciones = [reaccion_desde_columna(col, filas_nu, ESPECIES)
                  for col in transpuesta(nu)]
    titulo(f"{letra}) 6. Reacciones leídas de ν (ν < 0 reactivo, ν > 0 producto, "
           "ν = 0 no participa)")
    for nombre, txt in zip(nombres, reacciones):
        print(f"{nombre}: {txt}")

    prod, conserva = comprobar_conservacion(red["inicial"], transpuesta(nu))
    titulo(f"{letra}) 7. Comprobación Aᵀν = 0 (columnas de Aᵀ en el orden de los "
           "renglones de ν)")
    print(formatear_matriz(prod, filas=elementos, columnas=nombres))
    print(f"\nAᵀν = 0: {'SÍ' if conserva else 'NO'} — cada reacción conserva "
          + ", ".join(elementos[:-1]) + f" y {elementos[-1]}")

    return {"componentes": comp, "criterio": criterio, "red": red,
            "menos_IZ": menos_IZ, "nu_frac": nu_frac, "filas_nu": filas_nu,
            "nu": nu, "factores": factores, "nombres": nombres,
            "reacciones": reacciones, "conserva": conserva,
            # una lista por reacción, columnas en el orden de ESPECIES
            "nu_especie": nu_por_especie(nu, filas_nu, ESPECIES)}


INCISOS = {letra: resolver_inciso(letra) for letra in COMPONENTES_ENUNCIADO}
INC_A, INC_B = INCISOS["a"], INCISOS["b"]

# %% 8. Comparación de los dos conjuntos
N_A, N_B = len(INC_A["reacciones"]), len(INC_B["reacciones"])
RANGO_A = rango(INC_A["nu_especie"])
RANGO_B = rango(INC_B["nu_especie"])
RANGO_UNION = rango(INC_A["nu_especie"] + INC_B["nu_especie"])
MISMO_ESPACIO = RANGO_A == RANGO_B == RANGO_UNION
MISMO_ESPACIO_CORE = generan_mismo_espacio(
    [dict(zip(ESPECIES, fila)) for fila in INC_A["nu_especie"]],
    [dict(zip(ESPECIES, fila)) for fila in INC_B["nu_especie"]])


def combinacion_lineal(fila_b):
    """Coeficientes c_j (exactos) con  reacción de b) = Σ_j c_j · Ra_j.
    Cada Ra_j es la única de a) que contiene a su no componente, así que
    c_j = ν de esa especie en la reacción de b) ÷ ν de esa especie en Ra_j.
    Se comprueba especie por especie que la suma reproduce la reacción."""
    c = []
    for j, sp in enumerate(INC_A["red"]["no_componentes"]):
        i = ESPECIES.index(sp)
        c.append(Fraction(fila_b[i]) / Fraction(INC_A["nu_especie"][j][i]))
    suma = [sum((cj * Fraction(fa[i]) for cj, fa in zip(c, INC_A["nu_especie"])),
                Fraction(0)) for i in range(N)]
    if suma != [Fraction(x) for x in fila_b]:
        raise ArithmeticError("la combinación lineal no reproduce la reacción")
    return c


def texto_combinacion(c) -> str:
    partes = []
    for cj, nombre in zip(c, INC_A["nombres"]):
        if cj == 0:
            continue
        m = abs(cj)                                  # 3 -> "3·", 3/2 -> "(3/2)·"
        mag = "" if m == 1 else (f"{m}·" if m.denominator == 1 else f"({m})·")
        partes.append(("− " if cj < 0 else "+ ") + mag + nombre)
    txt = " ".join(partes)
    return txt[2:] if txt.startswith("+ ") else "−" + txt[2:]


COMBINACIONES = [combinacion_lineal(fila) for fila in INC_B["nu_especie"]]

titulo("8. Comparación de los dos conjuntos de reacciones")
print(f"Número de reacciones: a) {N_A}, b) {N_B}, r = N − rango = {r}  ->  "
      f"{'el mismo' if N_A == N_B == r else 'DISTINTO'}")
print(f"rango(a) = {RANGO_A}, rango(b) = {RANGO_B}, rango(a ∪ b) = {RANGO_UNION}")
print(f"Generan el mismo espacio de reacciones (rango(a) = rango(b) = rango(a ∪ b)): "
      f"{'SÍ' if MISMO_ESPACIO else 'NO'}")
print(f"  (core.independencia.generan_mismo_espacio: {'SÍ' if MISMO_ESPACIO_CORE else 'NO'})")
print("\nCada reacción de b) como combinación lineal de las de a)")
print("(coeficiente de Ra_j = ν de la no componente j en la reacción de b), entre su ν "
      "en Ra_j;\n se comprobó especie por especie, con fracciones exactas):")
for nombre, txt, c in zip(INC_B["nombres"], INC_B["reacciones"], COMBINACIONES):
    print(f"{nombre}: {txt}")
    print(f"     = {texto_combinacion(c)}")

# %% 9. Diferencias entre los dos conjuntos
titulo("9. Diferencias entre los dos conjuntos")
print(f"""Lo que NO cambia:
  * El número de reacciones independientes: r = N − rango(A) = {N} − {rg} = {r} en los dos
    incisos. Depende solo de las especies y de los elementos.
  * El espacio de reacciones: rango(a) = rango(b) = rango(a ∪ b) = {RANGO_UNION}, y cada reacción
    de b) es combinación lineal exacta de las de a). Son dos bases del mismo espacio.
  * Aᵀν = 0 en los dos: todas las reacciones conservan C, H, O y N.
Lo que SÍ cambia:
  * Las reacciones. Cada columna de ν forma UNA especie no componente a partir de las
    componentes elegidas, así que al cambiar las componentes cambian las {r} reacciones.
  * a) Con CO, H2, N2 y O2 las no componentes son {', '.join(INC_A['red']['no_componentes'])}:
    son reacciones de formación a partir de H2, N2 y O2, con CO como única fuente de C.
  * b) Con CH4, CO2, NH3 y H2O las no componentes son {', '.join(INC_B['red']['no_componentes'])}:
    aquí CO, H2, N2 y O2 son los productos, y los coeficientes son más grandes porque
    cada componente trae dos elementos y hay que combinarlas para aislar uno.
  * Las constantes de equilibrio de cada reacción también cambian, pero no son
    independientes de las otras: con Rb = Σ c_j·Ra_j, K_b = Π K_a,j^c_j.
Consecuencia: los dos conjuntos describen la misma estequiometría, y un cálculo de
equilibrio con cualquiera de los dos daría la misma composición. La elección de las
componentes solo cambia la forma de escribir las reacciones; el único requisito es que
las componentes sean linealmente independientes (rango {rg}), que es lo que permite llegar
a [I | Z].""")
