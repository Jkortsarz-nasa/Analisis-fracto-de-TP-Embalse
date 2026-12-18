"""Curvas de iniciación por fatiga para defectos volumétricos — Anexo D.4.

Esta biblioteca convierte la tensión alternante efectiva ``S_p`` calculada
por A.6.2.3 en un número admisible de ciclos ``N_i``. Se mantiene separada
de ``fatigue_A6_2.py`` para conservar la división entre el procedimiento de
evaluación (A.6.2) y las propiedades/curvas del material (Anexo D).

Implementado:
- curvas axiales determinísticas D.4-1 a D.4-5;
- modelo axial estadístico D.4-6;
- límites de predicción D.4-7 a D.4-10 con la Tabla D.6;
- curva circunferencial tabulada D.4.3 / Tabla D.7;
- asignación de ``N_i`` para el uso acumulado A.6.2.4.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping

import numpy as np
from scipy.stats import t as student_t


EXPONENTE_N_DETERMINISTICO = 0.177
N0_ESTADISTICO = math.exp(18.366)
EPSILON_DOT_REF_S_INV = 1.194e-5
DF_N = 27
SE_N = 0.848
W_N_TABLA_D_6 = (
    (4.5558, 0.3286, -0.0546, 0.6834),
    (0.3286, 0.0552, -0.0020, 0.0465),
    (-0.0546, -0.0020, 0.0064, -0.0030),
    (0.6834, 0.0465, -0.0030, 0.1088),
)
TABLA_D_7_CIRCUNFERENCIAL = (
    (775.0, 34.0),
    (729.0, 40.0),
    (680.0, 50.0),
    (557.0, 100.0),
    (499.0, 150.0),
    (462.0, 200.0),
    (417.0, 300.0),
    (385.0, 400.0),
    (362.0, 500.0),
    (303.0, 1_000.0),
    (278.0, 1_500.0),
    (256.0, 2_000.0),
    (238.0, 3_000.0),
    (218.0, 4_000.0),
    (208.0, 5_000.0),
    (179.0, 10_000.0),
    (152.0, 20_000.0),
    (139.0, 30_000.0),
    (128.0, 40_000.0),
    (119.0, 60_000.0),
    (109.0, 80_000.0),
    (104.0, 100_000.0),
    (90.0, 200_000.0),
    (85.0, 300_000.0),
    (80.0, 600_000.0),
    (77.0, 1_000_000.0),
)


def _validar_finito_D4(
    nombre: str,
    valor: float,
    *,
    minimo: float | None = None,
    estricto: bool = False,
) -> float:
    """Convierte a float y valida finitud y límite inferior."""
    valor = float(valor)
    if not math.isfinite(valor):
        raise ValueError(f"{nombre} debe ser un número finito.")
    if minimo is not None:
        invalido = valor <= minimo if estricto else valor < minimo
        if invalido:
            operador = "mayor que" if estricto else "mayor o igual que"
            raise ValueError(f"{nombre} debe ser {operador} {minimo}.")
    return valor


def normalizar_radio_raiz_deterministico_D_4_2_1(rho_um: float) -> dict:
    """Aplica los límites de radio de raíz de la curva determinística.

    La curva es válida entre 10 y 150 µm. Para radios mayores que 150 µm,
    D.4.2.1 permite asumir conservadoramente ``rho = 150 µm``.
    """
    rho = _validar_finito_D4("rho_um", rho_um, minimo=0.0, estricto=True)
    if rho < 10.0:
        raise ValueError(
            "La curva determinística D.4.2.1 no es válida para rho < 10 µm."
        )
    rho_efectivo = min(rho, 150.0)
    return {
        "rho_original_um": rho,
        "rho_efectivo_um": rho_efectivo,
        "radio_limitado_a_150_um": rho > 150.0,
        "referencia_normativa": "CSA N285.8-15 D.4.2.1",
    }


def calcular_S_R_rho_D_4_2_D_4_3(rho_um: float) -> dict:
    """Calcula el coeficiente de iniciación ``S_Rρ`` [MPa]."""
    radio = normalizar_radio_raiz_deterministico_D_4_2_1(rho_um)
    rho = radio["rho_efectivo_um"]
    if 10.0 <= rho <= 15.0:
        S_R_rho = 2017.0
        ecuacion = "D.4-2"
    else:
        S_R_rho = 1176.7 + 13572.0 / rho - 14512.5 / rho**2
        ecuacion = "D.4-3"
    return {
        **radio,
        "S_R_rho_MPa": float(S_R_rho),
        "ecuacion": ecuacion,
    }


def calcular_S_p_deterministico_D_4_1(
    N: float,
    rho_um: float,
) -> dict:
    """Calcula ``S_p = S_Rρ·N^-0.177`` — ecuación D.4-1."""
    N = _validar_finito_D4("N", N, minimo=0.0, estricto=True)
    coeficiente = calcular_S_R_rho_D_4_2_D_4_3(rho_um)
    S_p = coeficiente["S_R_rho_MPa"] * N ** (-EXPONENTE_N_DETERMINISTICO)
    return {
        **coeficiente,
        "N_ciclos": N,
        "S_p_MPa": float(S_p),
        "referencia_normativa": "CSA N285.8-15 D.4-1",
    }


def calcular_limites_S_p_D_4_4_D_4_5(rho_um: float) -> dict:
    """Calcula los límites inferior y superior de la curva axial."""
    coeficiente = calcular_S_R_rho_D_4_2_D_4_3(rho_um)
    S_R_rho = coeficiente["S_R_rho_MPa"]
    return {
        **coeficiente,
        "S_p_LL_MPa": 0.0867 * S_R_rho,
        "S_p_UL_MPa": 0.6653 * S_R_rho,
        "referencia_normativa": "CSA N285.8-15 D.4-4 / D.4-5",
    }


def calcular_N_admisible_deterministico_D_4_1(
    S_p_MPa: float,
    rho_um: float,
    *,
    limitar_inferior: bool = True,
    permitir_extrapolacion_superior: bool = False,
) -> dict:
    """Invierte D.4-1 para obtener el número admisible de ciclos.

    Si ``S_p`` está por debajo del límite inferior y
    ``limitar_inferior=True``, se usa el límite inferior, equivalente a
    aproximadamente 10^6 ciclos. Por encima del límite superior no se
    extrapola salvo autorización explícita.
    """
    S_p = _validar_finito_D4("S_p_MPa", S_p_MPa, minimo=0.0)
    limites = calcular_limites_S_p_D_4_4_D_4_5(rho_um)
    inferior = limites["S_p_LL_MPa"]
    superior = limites["S_p_UL_MPa"]
    debajo = S_p < inferior
    encima = S_p > superior
    if encima and not permitir_extrapolacion_superior:
        raise ValueError(
            f"S_p={S_p:.6g} MPa supera el límite superior "
            f"{superior:.6g} MPa de la curva determinística."
        )
    S_usado = inferior if debajo and limitar_inferior else S_p
    if S_usado <= 0.0:
        raise ValueError("S_p efectivo debe ser mayor que cero.")
    N = (limites["S_R_rho_MPa"] / S_usado) ** (
        1.0 / EXPONENTE_N_DETERMINISTICO
    )
    return {
        **limites,
        "S_p_original_MPa": S_p,
        "S_p_usado_MPa": S_usado,
        "S_p_limitado_inferiormente": debajo and limitar_inferior,
        "S_p_sobre_limite_superior": encima,
        "N_admisible": float(N),
        "referencia_normativa": "CSA N285.8-15 D.4-1 a D.4-5",
    }


def normalizar_condiciones_estadisticas_D_4_2_2_3(
    *,
    rho_um: float,
    t_r_s: float,
    S_p_MPa: float | None = None,
    T_C: float | None = None,
    T_min_C: float | None = None,
    T_max_C: float | None = None,
) -> dict:
    """Aplica y reporta los límites de validez de D.4.2.2.3."""
    rho = _validar_finito_D4("rho_um", rho_um, minimo=0.0, estricto=True)
    if rho < 10.0:
        raise ValueError(
            "La curva estadística D.4.2.2 no es válida para rho < 10 µm."
        )
    if 10.0 <= rho < 15.0:
        rho_efectivo = 15.0
    elif rho > 150.0:
        rho_efectivo = 150.0
    else:
        rho_efectivo = rho

    t_r = _validar_finito_D4("t_r_s", t_r_s, minimo=0.0, estricto=True)
    t_r_efectivo = max(t_r, 0.5)
    resultado = {
        "rho_original_um": rho,
        "rho_efectivo_um": rho_efectivo,
        "radio_reemplazado_por_limite": rho_efectivo != rho,
        "t_r_original_s": t_r,
        "t_r_efectivo_s": t_r_efectivo,
        "t_r_limitado_a_0_5_s": t_r < 0.5,
        "t_r_mayor_50_s_requiere_justificacion": t_r > 50.0,
        "referencia_normativa": "CSA N285.8-15 D.4.2.2.3",
    }

    if S_p_MPa is not None:
        S_p = _validar_finito_D4("S_p_MPa", S_p_MPa, minimo=0.0)
        limites = calcular_limites_S_p_D_4_4_D_4_5(rho_efectivo)
        S_usado = max(S_p, limites["S_p_LL_MPa"])
        resultado.update(
            {
                "S_p_original_MPa": S_p,
                "S_p_efectivo_MPa": S_usado,
                "S_p_limitado_inferiormente": S_p < limites["S_p_LL_MPa"],
                "S_p_sobre_limite_superior": S_p > limites["S_p_UL_MPa"],
                "S_p_LL_MPa": limites["S_p_LL_MPa"],
                "S_p_UL_MPa": limites["S_p_UL_MPa"],
            }
        )

    if T_C is not None:
        T = _validar_finito_D4("T_C", T_C)
        if T_min_C is None or T_max_C is None:
            raise ValueError(
                "Para verificar T_C deben indicarse T_min_C y T_max_C."
            )
        T_min = _validar_finito_D4("T_min_C", T_min_C)
        T_max = _validar_finito_D4("T_max_C", T_max_C)
        if T_max < T_min:
            raise ValueError("T_max_C no puede ser menor que T_min_C.")
        resultado.update(
            {
                "T_C": T,
                "T_min_C": T_min,
                "T_max_C": T_max,
                "cumple_rango_temperatura": T_min <= T <= T_max,
            }
        )
    return resultado


def calcular_N_media_estadistica_D_4_6(
    *,
    S_p_MPa: float,
    rho_um: float,
    E_MPa: float,
    t_r_s: float,
    F_en: float,
    N_0: float = N0_ESTADISTICO,
    epsilon_dot_ref_s_inv: float = EPSILON_DOT_REF_S_INV,
) -> dict:
    """Calcula el número medio predicho de ciclos ``N^M`` — D.4-6."""
    condiciones = normalizar_condiciones_estadisticas_D_4_2_2_3(
        rho_um=rho_um,
        t_r_s=t_r_s,
        S_p_MPa=S_p_MPa,
    )
    S_p = condiciones["S_p_efectivo_MPa"]
    if S_p <= 300.0:
        raise ValueError(
            "La ecuación D.4-6 requiere S_p efectivo mayor que 300 MPa "
            "por el término (S_p - 300)."
        )
    rho = condiciones["rho_efectivo_um"]
    t_r = condiciones["t_r_efectivo_s"]
    E = _validar_finito_D4("E_MPa", E_MPa, minimo=0.0, estricto=True)
    F_en = _validar_finito_D4("F_en", F_en, minimo=0.0, estricto=True)
    N_0 = _validar_finito_D4("N_0", N_0, minimo=0.0, estricto=True)
    epsilon_dot = _validar_finito_D4(
        "epsilon_dot_ref_s_inv",
        epsilon_dot_ref_s_inv,
        minimo=0.0,
        estricto=True,
    )

    N_M = (
        (N_0 / F_en)
        * (15.0 / rho) ** 0.740
        * (2.0 * S_p / (E * epsilon_dot * t_r)) ** 0.137
        * (1.0 / (S_p - 300.0)) ** 1.777
    )
    return {
        **condiciones,
        "E_MPa": E,
        "F_en": F_en,
        "N_0": N_0,
        "epsilon_dot_ref_s_inv": epsilon_dot,
        "N_M": float(N_M),
        "referencia_normativa": "CSA N285.8-15 D.4-6",
    }


def calcular_vector_V_N_D_4_10(
    *,
    S_p_MPa: float,
    rho_um: float,
    E_MPa: float,
    t_r_s: float,
    epsilon_dot_ref_s_inv: float = EPSILON_DOT_REF_S_INV,
) -> np.ndarray:
    """Calcula el vector de derivadas transformadas ``V_N`` — D.4-10."""
    condiciones = normalizar_condiciones_estadisticas_D_4_2_2_3(
        rho_um=rho_um,
        t_r_s=t_r_s,
        S_p_MPa=S_p_MPa,
    )
    S_p = condiciones["S_p_efectivo_MPa"]
    if S_p <= 300.0:
        raise ValueError("D.4-10 requiere S_p efectivo mayor que 300 MPa.")
    rho = condiciones["rho_efectivo_um"]
    t_r = condiciones["t_r_efectivo_s"]
    E = _validar_finito_D4("E_MPa", E_MPa, minimo=0.0, estricto=True)
    epsilon_dot = _validar_finito_D4(
        "epsilon_dot_ref_s_inv",
        epsilon_dot_ref_s_inv,
        minimo=0.0,
        estricto=True,
    )
    return np.array(
        [
            1.0,
            math.log(15.0 / rho),
            math.log(2.0 * S_p / (E * epsilon_dot * t_r)),
            math.log(1.0 / (S_p - 300.0)),
        ],
        dtype=float,
    )


def calcular_PI_N_D_4_9(
    V_N: Iterable[float],
    W_N: Iterable[Iterable[float]] | None = None,
    *,
    CL: float = 0.95,
    DF_N: int = DF_N,
    SE_N: float = SE_N,
) -> dict:
    """Calcula ``PI_N`` usando por defecto ``W_N`` de la Tabla D.6."""
    V = np.asarray(list(V_N), dtype=float)
    W = np.asarray(W_N_TABLA_D_6 if W_N is None else W_N, dtype=float)
    if V.shape != (4,):
        raise ValueError("V_N debe contener cuatro componentes.")
    if W.shape != (4, 4):
        raise ValueError("W_N debe ser una matriz 4x4 de la Tabla D.6.")
    if not np.isfinite(V).all() or not np.isfinite(W).all():
        raise ValueError("V_N y W_N deben contener valores finitos.")
    CL = _validar_finito_D4("CL", CL, minimo=0.0, estricto=True)
    if CL >= 1.0:
        raise ValueError("CL debe ser menor que 1.")
    DF = int(DF_N)
    if DF <= 0:
        raise ValueError("DF_N debe ser un entero positivo.")
    SE = _validar_finito_D4("SE_N", SE_N, minimo=0.0, estricto=True)
    termino_varianza = 1.0 + float(V @ W @ V.T)
    if termino_varianza < 0.0:
        raise ValueError("1 + V_N W_N V_N^T no puede ser negativo.")
    cuantilo_t = float(student_t.ppf((1.0 + CL) / 2.0, DF))
    PI_N = SE * cuantilo_t * math.sqrt(termino_varianza)
    return {
        "PI_N": float(PI_N),
        "CL": CL,
        "DF_N": DF,
        "SE_N": SE,
        "cuantilo_t": cuantilo_t,
        "termino_varianza": termino_varianza,
        "referencia_normativa": "CSA N285.8-15 D.4-9",
    }


def calcular_limites_prediccion_D_4_7_D_4_8(
    N_M: float,
    PI_N: float,
) -> dict:
    """Calcula los límites inferior y superior de predicción."""
    N_M = _validar_finito_D4("N_M", N_M, minimo=0.0, estricto=True)
    PI_N = _validar_finito_D4("PI_N", PI_N, minimo=0.0)
    return {
        "N_M": N_M,
        "PI_N": PI_N,
        "N_L": N_M * math.exp(-PI_N),
        "N_U": N_M * math.exp(PI_N),
        "referencia_normativa": "CSA N285.8-15 D.4-7 / D.4-8",
    }


def evaluar_curva_estadistica_D_4_2_2(
    *,
    S_p_MPa: float,
    rho_um: float,
    E_MPa: float,
    t_r_s: float,
    F_en: float,
    W_N: Iterable[Iterable[float]] | None = None,
    CL: float = 0.95,
) -> dict:
    """Evalúa la media y los límites; usa la Tabla D.6 por defecto."""
    media = calcular_N_media_estadistica_D_4_6(
        S_p_MPa=S_p_MPa,
        rho_um=rho_um,
        E_MPa=E_MPa,
        t_r_s=t_r_s,
        F_en=F_en,
    )
    V_N = calcular_vector_V_N_D_4_10(
        S_p_MPa=media["S_p_efectivo_MPa"],
        rho_um=media["rho_efectivo_um"],
        E_MPa=E_MPa,
        t_r_s=media["t_r_efectivo_s"],
    )
    intervalo = calcular_PI_N_D_4_9(V_N, W_N, CL=CL)
    limites = calcular_limites_prediccion_D_4_7_D_4_8(
        media["N_M"], intervalo["PI_N"]
    )
    resultado = {
        "media": media,
        "V_N": V_N,
        "intervalo": intervalo,
        **limites,
    }
    resultado["referencia_normativa"] = "CSA N285.8-15 D.4.2.2"
    return resultado


def asignar_N_i_deterministico_D_4_2_4_5(
    tipos_ciclo: Iterable[Mapping[str, object]],
    *,
    rho_um: float,
    permitir_extrapolacion_superior: bool = False,
) -> list[dict]:
    """Agrega ``N_i`` a ciclos que ya contienen ``S_MPa`` y ``n_i``."""
    resultados = []
    for indice, ciclo in enumerate(tipos_ciclo, start=1):
        if "S_MPa" not in ciclo or "n_i" not in ciclo:
            raise KeyError(
                f"El ciclo {indice} debe contener 'S_MPa' y 'n_i'."
            )
        rho_ciclo = float(ciclo.get("rho_um", rho_um))
        curva = calcular_N_admisible_deterministico_D_4_1(
            S_p_MPa=float(ciclo["S_MPa"]),
            rho_um=rho_ciclo,
            permitir_extrapolacion_superior=permitir_extrapolacion_superior,
        )
        detalle = dict(ciclo)
        detalle.update(
            {
                "rho_um": rho_ciclo,
                "N_i": curva["N_admisible"],
                "curva_D4": curva,
            }
        )
        resultados.append(detalle)
    if not resultados:
        raise ValueError("Debe proporcionarse al menos un tipo de ciclo.")
    return resultados


def asignar_N_i_estadistico_D_4_2_2(
    tipos_ciclo: Iterable[Mapping[str, object]],
    *,
    rho_um: float,
    E_MPa: float,
    t_r_s: float,
    F_en: float,
    usar_limite_inferior: bool = True,
    W_N: Iterable[Iterable[float]] | None = None,
    CL: float = 0.95,
) -> list[dict]:
    """Agrega ``N_i`` estadístico, conservadoramente ``N_L`` por defecto."""
    resultados = []
    for indice, ciclo in enumerate(tipos_ciclo, start=1):
        if "S_MPa" not in ciclo or "n_i" not in ciclo:
            raise KeyError(
                f"El ciclo {indice} debe contener 'S_MPa' y 'n_i'."
            )
        curva = evaluar_curva_estadistica_D_4_2_2(
            S_p_MPa=float(ciclo["S_MPa"]),
            rho_um=float(ciclo.get("rho_um", rho_um)),
            E_MPa=float(ciclo.get("E_MPa", E_MPa)),
            t_r_s=float(ciclo.get("t_r_s", t_r_s)),
            F_en=float(ciclo.get("F_en", F_en)),
            W_N=W_N,
            CL=CL,
        )
        detalle = dict(ciclo)
        detalle.update(
            {
                "N_i": curva["N_L"] if usar_limite_inferior else curva["N_M"],
                "criterio_N_i": (
                    "limite_inferior_N_L"
                    if usar_limite_inferior
                    else "media_N_M"
                ),
                "curva_D4": curva,
            }
        )
        resultados.append(detalle)
    if not resultados:
        raise ValueError("Debe proporcionarse al menos un tipo de ciclo.")
    return resultados


def obtener_matriz_W_N_tabla_D_6() -> np.ndarray:
    """Devuelve una copia de la matriz normativa ``W_N`` de la Tabla D.6."""
    return np.asarray(W_N_TABLA_D_6, dtype=float).copy()


def obtener_tabla_D_7_circunferencial() -> list[dict]:
    """Devuelve una copia de los puntos de la curva circunferencial."""
    return [
        {"S_p_MPa": S_p, "N_admisible": N}
        for S_p, N in TABLA_D_7_CIRCUNFERENCIAL
    ]


def calcular_N_admisible_circunferencial_D_4_3(
    S_p_MPa: float,
    rho_um: float,
    *,
    metodo: str = "conservador",
) -> dict:
    """Obtiene ``N_i`` de la Tabla D.7 para una falla circunferencial.

    ``metodo='conservador'`` usa el menor número de ciclos del intervalo.
    ``metodo='log_lineal'`` interpola linealmente ``log10(N)`` entre los
    dos puntos tabulados. La norma sólo proporciona valores tabulados, por
    lo que el escalón conservador es el método predeterminado.
    """
    S_p = _validar_finito_D4("S_p_MPa", S_p_MPa, minimo=0.0)
    rho = _validar_finito_D4("rho_um", rho_um, minimo=0.0, estricto=True)
    if rho < 10.0:
        raise ValueError(
            "La curva circunferencial D.4.3 no es válida para rho < 10 µm."
        )
    if metodo not in {"conservador", "log_lineal"}:
        raise ValueError("metodo debe ser 'conservador' o 'log_lineal'.")

    if S_p > 775.0:
        return {
            "S_p_original_MPa": S_p,
            "S_p_usado_MPa": S_p,
            "rho_um": rho,
            "N_admisible": 0.0,
            "metodo": metodo,
            "sobre_limite_superior": True,
            "limitado_inferiormente": False,
            "cumple_rango_tabla": False,
            "referencia_normativa": "CSA N285.8-15 D.4.3 / Tabla D.7",
        }

    S_usado = max(S_p, 77.0)
    limitado_inferiormente = S_p < 77.0
    for S_tabla, N_tabla in TABLA_D_7_CIRCUNFERENCIAL:
        if math.isclose(S_usado, S_tabla, rel_tol=0.0, abs_tol=1e-12):
            return {
                "S_p_original_MPa": S_p,
                "S_p_usado_MPa": S_usado,
                "rho_um": rho,
                "N_admisible": N_tabla,
                "metodo": "tabulado",
                "sobre_limite_superior": False,
                "limitado_inferiormente": limitado_inferiormente,
                "cumple_rango_tabla": True,
                "puntos_intervalo": ((S_tabla, N_tabla),),
                "referencia_normativa": "CSA N285.8-15 D.4.3 / Tabla D.7",
            }

    for (S_alto, N_alto), (S_bajo, N_bajo) in zip(
        TABLA_D_7_CIRCUNFERENCIAL,
        TABLA_D_7_CIRCUNFERENCIAL[1:],
    ):
        if S_alto > S_usado > S_bajo:
            if metodo == "conservador":
                N_admisible = N_alto
            else:
                fraccion = (S_alto - S_usado) / (S_alto - S_bajo)
                log_N = math.log10(N_alto) + fraccion * (
                    math.log10(N_bajo) - math.log10(N_alto)
                )
                N_admisible = 10.0**log_N
            return {
                "S_p_original_MPa": S_p,
                "S_p_usado_MPa": S_usado,
                "rho_um": rho,
                "N_admisible": float(N_admisible),
                "metodo": metodo,
                "sobre_limite_superior": False,
                "limitado_inferiormente": limitado_inferiormente,
                "cumple_rango_tabla": True,
                "puntos_intervalo": (
                    (S_alto, N_alto),
                    (S_bajo, N_bajo),
                ),
                "referencia_normativa": "CSA N285.8-15 D.4.3 / Tabla D.7",
            }
    raise RuntimeError("No se pudo localizar S_p dentro de la Tabla D.7.")


def asignar_N_i_circunferencial_D_4_3(
    tipos_ciclo: Iterable[Mapping[str, object]],
    *,
    rho_um: float,
    metodo: str = "conservador",
) -> list[dict]:
    """Agrega a cada ciclo el ``N_i`` circunferencial de la Tabla D.7."""
    resultados = []
    for indice, ciclo in enumerate(tipos_ciclo, start=1):
        if "S_MPa" not in ciclo or "n_i" not in ciclo:
            raise KeyError(
                f"El ciclo {indice} debe contener 'S_MPa' y 'n_i'."
            )
        curva = calcular_N_admisible_circunferencial_D_4_3(
            S_p_MPa=float(ciclo["S_MPa"]),
            rho_um=float(ciclo.get("rho_um", rho_um)),
            metodo=metodo,
        )
        if curva["N_admisible"] <= 0.0:
            raise ValueError(
                f"El ciclo {indice} tiene S_p > 775 MPa y N_i = 0."
            )
        detalle = dict(ciclo)
        detalle.update(
            {
                "N_i": curva["N_admisible"],
                "curva_D4": curva,
            }
        )
        resultados.append(detalle)
    if not resultados:
        raise ValueError("Debe proporcionarse al menos un tipo de ciclo.")
    return resultados
