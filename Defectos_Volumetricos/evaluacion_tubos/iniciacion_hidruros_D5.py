"""Iniciación de fisura desde regiones hidruradas — Anexo D.5.

Esta biblioteca contiene las propiedades y relaciones del Anexo D.5 y se
mantiene separada de ``dhc.py``, que implementa el procedimiento A.5.3.

Implementado con las ecuaciones proporcionadas:
- tensión umbral planar y desplazamiento crítico, D.5.1–D.5.2;
- niveles tabulados D.8 y factores no-ratcheting de la Tabla 6;
- relación cerrada y parámetros D.9, D.5-2 a D.5-11;
- factor estadístico no-ratcheting, D.5-12 y D.5-13;
- sobrecarga de regiones hidruradas, D.5-14 a D.5-29;
- matriz de derivadas parciales ``W_o`` de la Tabla D.10.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.stats import norm
from scipy.stats import t as student_t


P_C_D_5_1_MPA = 450.0
PARAMETROS_BETA_D_5_16 = (0.55, 1.33, 1.52, 0.0, 3.16, 1.28)
MU_F_NR_D_5_12 = -1.047
ETA_F_NR_D_5_12 = 0.1265
DELTA_F_NR_D_5_12 = 1.159
DF_SIGMA_D_5_20 = 106
SE_SIGMA_D_5_20 = 0.140
F_NR_TABLA_6 = 1.2
TABLA_D_8 = (
    (0.015, 1415.0, 1525.0),
    (0.020, 1280.0, 1360.0),
    (0.025, 1185.0, 1250.0),
    (0.030, 1110.0, 1170.0),
    (0.040, 1015.0, 1060.0),
    (0.050, 950.0, 985.0),
    (0.075, 850.0, 875.0),
    (0.100, 795.0, 810.0),
    (0.125, 750.0, 765.0),
    (0.150, 725.0, 735.0),
    (0.200, 685.0, 695.0),
    (0.250, 660.0, 665.0),
    (0.300, 640.0, 645.0),
    (0.350, 625.0, 630.0),
    (0.400, 615.0, 615.0),
    (0.450, 605.0, 605.0),
    (0.500, 600.0, 600.0),
)
W_O_TABLA_D_10 = (
    (0.430, -0.773, -0.0493, -0.0158, -0.564, 0.258),
    (-0.773, 1.50, -3.2e-4, 0.0294, 0.765, -0.574),
    (-0.0493, -3.2e-4, 0.893, -1.5e-5, 0.00456, -6.4e-4),
    (-0.0158, 0.0294, -1.5e-5, 0.0110, -0.00438, -0.0299),
    (-0.564, 0.765, 0.00456, -0.00438, 2.33, -0.375),
    (0.258, -0.574, -6.4e-4, -0.0299, -0.375, 0.508),
)


@dataclass(frozen=True)
class ParametrosD5_3:
    """Parámetros de la Tabla D.9 para las ecuaciones D.5-2 a D.5-11."""

    C1: float
    C2: float
    C3: float
    eta: float
    C_beta: float | None = None
    C_beta_c: float | None = None


PARAMETROS_TABLA_D_9 = {
    ("debris_fretting", "elastico"): ParametrosD5_3(
        1.16650, 1.09571, 0.20215, 0.25266
    ),
    ("debris_fretting", "elastoplastico"): ParametrosD5_3(
        1.04076, 0.87540, 0.11091, 0.53413, 0.60000, 0.83000
    ),
    ("bpf_fondo_redondo", "elastico"): ParametrosD5_3(
        1.45868, 0.80392, 0.30511, 0.34344
    ),
    ("bpf_fondo_redondo", "elastoplastico"): ParametrosD5_3(
        1.33774, 0.69929, 0.30414, 0.33839, 0.38189, 0.75956
    ),
    ("bpf_fondo_plano", "elastico"): ParametrosD5_3(
        1.45172, 0.81297, 0.29354, 0.33794
    ),
    ("bpf_fondo_plano", "elastoplastico"): ParametrosD5_3(
        1.32041, 0.69644, 0.28453, 0.34413, 0.41120, 0.75576
    ),
}


def _validar_finito_D5(
    nombre: str,
    valor: float,
    *,
    minimo: float | None = None,
    estricto: bool = False,
) -> float:
    valor = float(valor)
    if not math.isfinite(valor):
        raise ValueError(f"{nombre} debe ser un número finito.")
    if minimo is not None:
        invalido = valor <= minimo if estricto else valor < minimo
        if invalido:
            operador = "mayor que" if estricto else "mayor o igual que"
            raise ValueError(f"{nombre} debe ser {operador} {minimo}.")
    return valor


def _normalizar_tipo_falla_D9(tipo_falla: str) -> str:
    clave = str(tipo_falla).strip().lower().replace("-", "_").replace(" ", "_")
    aliases = {
        "debris": "debris_fretting",
        "debris_fretting_flaw": "debris_fretting",
        "bpf_redondo": "bpf_fondo_redondo",
        "round_bottom_bpf": "bpf_fondo_redondo",
        "bearing_pad_fretting_round": "bpf_fondo_redondo",
        "bpf_plano": "bpf_fondo_plano",
        "flat_bottom_bpf": "bpf_fondo_plano",
        "bearing_pad_fretting_flat": "bpf_fondo_plano",
    }
    clave = aliases.get(clave, clave)
    validos = {
        "debris_fretting",
        "bpf_fondo_redondo",
        "bpf_fondo_plano",
    }
    if clave not in validos:
        raise ValueError(
            "tipo_falla debe ser 'debris_fretting', "
            "'bpf_fondo_redondo' o 'bpf_fondo_plano'."
        )
    return clave


def _normalizar_comportamiento_D9(comportamiento: str) -> str:
    clave = (
        str(comportamiento)
        .strip()
        .lower()
        .replace("-", "")
        .replace("_", "")
        .replace(" ", "")
    )
    aliases = {
        "elastic": "elastico",
        "elastico": "elastico",
        "elasticplastic": "elastoplastico",
        "elastoplastic": "elastoplastico",
        "elastoplastico": "elastoplastico",
    }
    if clave not in aliases:
        raise ValueError(
            "comportamiento debe ser 'elastico' o 'elastoplastico'."
        )
    return aliases[clave]


def obtener_parametros_tabla_D_9(
    tipo_falla: str,
    comportamiento: str,
) -> ParametrosD5_3:
    """Devuelve los parámetros normativos de la Tabla D.9."""
    clave = (
        _normalizar_tipo_falla_D9(tipo_falla),
        _normalizar_comportamiento_D9(comportamiento),
    )
    return PARAMETROS_TABLA_D_9[clave]


def obtener_tabla_D_8() -> list[dict]:
    """Devuelve una copia de los niveles tabulados de D.8."""
    return [
        {
            "rho_mm": rho_mm,
            "rho_um": 1_000.0 * rho_mm,
            "sigma_th_bearing_pad_MPa": sigma_bpf,
            "sigma_th_debris_MPa": sigma_debris,
        }
        for rho_mm, sigma_bpf, sigma_debris in TABLA_D_8
    ]


def obtener_matriz_W_o_tabla_D_10() -> np.ndarray:
    """Devuelve una copia de la matriz normativa ``W_o`` de la Tabla D.10."""
    return np.asarray(W_O_TABLA_D_10, dtype=float).copy()


def obtener_F_NR_tabla_6(
    *,
    rho_um: float,
    H_eq_ppm: float,
    comportamiento: str,
    direccion_falla: str = "axial",
    usa_creep_relaxation: bool = False,
    justificacion_creep: bool = False,
    justificacion_no_axial: bool = False,
) -> dict:
    """Devuelve ``F_NR=1.2`` y reporta las condiciones de la Tabla 6."""
    rho = _validar_finito_D5("rho_um", rho_um, minimo=0.0)
    H_eq = _validar_finito_D5("H_eq_ppm", H_eq_ppm, minimo=0.0)
    comportamiento_norm = _normalizar_comportamiento_D9(comportamiento)
    direccion = str(direccion_falla).strip().lower()
    if direccion not in {"axial", "circunferencial", "mixta", "oblicua"}:
        raise ValueError("direccion_falla no reconocida.")
    criterios = {
        "rho_mayor_o_igual_10_um": rho >= 10.0,
        "H_eq_menor_o_igual_40_ppm": H_eq <= 40.0,
        "creep_justificado_si_aplica": (
            not usa_creep_relaxation or justificacion_creep
        ),
        "direccion_no_axial_justificada_si_aplica": (
            direccion == "axial" or justificacion_no_axial
        ),
    }
    return {
        "F_NR": F_NR_TABLA_6,
        "comportamiento": comportamiento_norm,
        "direccion_falla": direccion,
        **criterios,
        "cumple_condiciones_tabla_6": all(criterios.values()),
        "referencia_normativa": "CSA N285.8-15 Tabla 6",
    }


def calcular_sigma_th_tabla_D8_D_5_3_1(
    *,
    rho_um: float,
    a_mm: float,
    tipo_falla: str,
    metodo: str = "conservador",
    no_ratcheting: bool = False,
    H_eq_ppm: float | None = None,
    comportamiento: str = "elastico",
    direccion_falla: str = "axial",
    justificacion_no_axial: bool = False,
) -> dict:
    """Obtiene el umbral lower-bound de D.8 y aplica Tabla 6 si corresponde."""
    rho = _validar_finito_D5(
        "rho_um", rho_um, minimo=0.0, estricto=True
    )
    a = _validar_finito_D5("a_mm", a_mm, minimo=0.0, estricto=True)
    if a < 0.10:
        raise ValueError("La Tabla D.8 sólo es válida para a >= 0.10 mm.")
    if not 15.0 <= rho <= 500.0:
        raise ValueError(
            "La Tabla D.8 contiene radios entre 15 y 500 µm; "
            "no se extrapola fuera de ese intervalo."
        )
    tipo = str(tipo_falla).strip().lower().replace("-", "_").replace(" ", "_")
    aliases = {
        "bearing_pad": "bearing_pad_fretting",
        "bpf": "bearing_pad_fretting",
        "bpf_fondo_redondo": "bearing_pad_fretting",
        "bpf_fondo_plano": "bearing_pad_fretting",
        "debris": "debris_fretting",
    }
    tipo = aliases.get(tipo, tipo)
    if tipo not in {"bearing_pad_fretting", "debris_fretting"}:
        raise ValueError(
            "tipo_falla debe ser 'bearing_pad_fretting' o "
            "'debris_fretting'."
        )
    if metodo not in {"conservador", "lineal"}:
        raise ValueError("metodo debe ser 'conservador' o 'lineal'.")
    columna = 1 if tipo == "bearing_pad_fretting" else 2
    rho_mm = rho / 1_000.0
    sigma_base = None
    puntos = None
    metodo_usado = "tabulado"
    for fila in TABLA_D_8:
        if math.isclose(rho_mm, fila[0], rel_tol=0.0, abs_tol=1e-12):
            sigma_base = fila[columna]
            puntos = (fila,)
            break
    if sigma_base is None:
        for fila_baja, fila_alta in zip(TABLA_D_8, TABLA_D_8[1:]):
            if fila_baja[0] < rho_mm < fila_alta[0]:
                puntos = (fila_baja, fila_alta)
                if metodo == "conservador":
                    sigma_base = fila_alta[columna]
                else:
                    fraccion = (
                        (rho_mm - fila_baja[0])
                        / (fila_alta[0] - fila_baja[0])
                    )
                    sigma_base = fila_baja[columna] + fraccion * (
                        fila_alta[columna] - fila_baja[columna]
                    )
                metodo_usado = metodo
                break
    if sigma_base is None:
        raise RuntimeError("No se pudo localizar rho en la Tabla D.8.")

    F_NR = 1.0
    tabla_6 = None
    if no_ratcheting:
        if H_eq_ppm is None:
            raise ValueError(
                "Para aplicar Tabla 6 debe indicarse H_eq_ppm."
            )
        tabla_6 = obtener_F_NR_tabla_6(
            rho_um=rho,
            H_eq_ppm=H_eq_ppm,
            comportamiento=comportamiento,
            direccion_falla=direccion_falla,
            justificacion_no_axial=justificacion_no_axial,
        )
        if not tabla_6["cumple_condiciones_tabla_6"]:
            raise ValueError(
                "No se cumplen o justifican las condiciones de la Tabla 6."
            )
        F_NR = tabla_6["F_NR"]
    return {
        "rho_um": rho,
        "rho_mm": rho_mm,
        "a_mm": a,
        "tipo_falla": tipo,
        "metodo": metodo_usado,
        "puntos_intervalo": puntos,
        "sigma_th_ratcheting_MPa": float(sigma_base),
        "F_NR": F_NR,
        "sigma_th_MPa": float(sigma_base * F_NR),
        "condicion_no_ratcheting": no_ratcheting,
        "detalle_tabla_6": tabla_6,
        "referencia_normativa": "CSA N285.8-15 D.5.3.1 / Tabla D.8",
    }


def obtener_pc_D_5_1(pc_MPa: float = P_C_D_5_1_MPA) -> dict:
    """Devuelve la tensión umbral planar ``p_c`` [MPa], D.5.1."""
    pc = _validar_finito_D5("pc_MPa", pc_MPa, minimo=0.0, estricto=True)
    return {
        "pc_MPa": pc,
        "valor_aceptable_normativo": pc == P_C_D_5_1_MPA,
        "distribucion_probabilidad_requiere_justificacion": True,
        "sin_restriccion_numero_ciclos_termicos": True,
        "referencia_normativa": "CSA N285.8-15 D.5.1",
    }


def calcular_E_prima_D_5_1(E_MPa: float, nu: float) -> float:
    """Calcula ``E' = E/(1-nu²)`` [MPa]."""
    E = _validar_finito_D5("E_MPa", E_MPa, minimo=0.0, estricto=True)
    nu = _validar_finito_D5("nu", nu, minimo=0.0)
    if nu >= 0.5:
        raise ValueError("nu debe ser menor que 0.5.")
    return E / (1.0 - nu**2)


def calcular_vc_D_5_1(
    K_IH_MPa_sqrt_m: float,
    E_MPa: float,
    nu: float,
    pc_MPa: float = P_C_D_5_1_MPA,
) -> dict:
    """Calcula ``v_c = K_IH²/(E' p_c)`` — ecuación D.5-1."""
    K_IH = _validar_finito_D5(
        "K_IH_MPa_sqrt_m",
        K_IH_MPa_sqrt_m,
        minimo=0.0,
        estricto=True,
    )
    pc = _validar_finito_D5("pc_MPa", pc_MPa, minimo=0.0, estricto=True)
    E_prima = calcular_E_prima_D_5_1(E_MPa, nu)
    v_c_m = K_IH**2 / (E_prima * pc)
    return {
        "K_IH_MPa_sqrt_m": K_IH,
        "E_prima_MPa": E_prima,
        "pc_MPa": pc,
        "v_c_m": v_c_m,
        "v_c_mm": 1_000.0 * v_c_m,
        "v_c_um": 1_000_000.0 * v_c_m,
        "referencia_normativa": "CSA N285.8-15 D.5-1",
    }


def calcular_theta_D_5_3(
    K_IH_MPa_sqrt_m: float,
    rho_um: float,
    pc_MPa: float = P_C_D_5_1_MPA,
) -> dict:
    """Calcula ``theta = K_IH/(p_c sqrt(pi rho))`` — D.5-3."""
    K_IH = _validar_finito_D5(
        "K_IH_MPa_sqrt_m",
        K_IH_MPa_sqrt_m,
        minimo=0.0,
        estricto=True,
    )
    rho_um = _validar_finito_D5(
        "rho_um", rho_um, minimo=0.0, estricto=True
    )
    pc = _validar_finito_D5("pc_MPa", pc_MPa, minimo=0.0, estricto=True)
    rho_m = rho_um * 1e-6
    return {
        "theta": K_IH / (pc * math.sqrt(math.pi * rho_m)),
        "rho_um": rho_um,
        "rho_m": rho_m,
        "referencia_normativa": "CSA N285.8-15 D.5-3",
    }


def calcular_f0_f1_D_5_5_D_5_6(a_mm: float, w_mm: float) -> dict:
    """Calcula los factores geométricos ``f0`` y ``f1``."""
    a = _validar_finito_D5("a_mm", a_mm, minimo=0.0, estricto=True)
    w = _validar_finito_D5("w_mm", w_mm, minimo=0.0, estricto=True)
    x = a / w
    raiz_x = math.sqrt(x)
    f0 = raiz_x * (
        1.122
        - 0.231 * x
        + 10.550 * x**2
        - 21.710 * x**3
        + 30.382 * x**4
    )
    f1 = (
        0.561
        - 0.3465 * x
        + 26.375 * x**2
        - 75.985 * x**3
        + 136.719 * x**4
    ) / raiz_x
    if f0 <= 0.0 or f1 <= 0.0:
        raise ValueError(
            "D.5-5/D.5-6 produjeron f0 o f1 no positivo; "
            "verifique la relación a/w y la aplicabilidad."
        )
    return {
        "a_mm": a,
        "w_mm": w,
        "a_sobre_w": x,
        "f0": f0,
        "f1": f1,
        "referencia_normativa": "CSA N285.8-15 D.5-5 / D.5-6",
    }


def calcular_Sc_D_5_7(
    K_IH_MPa_sqrt_m: float,
    pc_MPa: float = P_C_D_5_1_MPA,
) -> dict:
    """Calcula ``S_c = pi/8 (K_IH/p_c)²`` — D.5-7."""
    K_IH = _validar_finito_D5(
        "K_IH_MPa_sqrt_m",
        K_IH_MPa_sqrt_m,
        minimo=0.0,
        estricto=True,
    )
    pc = _validar_finito_D5("pc_MPa", pc_MPa, minimo=0.0, estricto=True)
    S_c_m = math.pi / 8.0 * (K_IH / pc) ** 2
    return {
        "S_c_m": S_c_m,
        "S_c_mm": 1_000.0 * S_c_m,
        "referencia_normativa": "CSA N285.8-15 D.5-7",
    }


def calcular_phi_D_5_4(
    a_mm: float,
    w_mm: float,
    K_IH_MPa_sqrt_m: float,
    pc_MPa: float = P_C_D_5_1_MPA,
    beta: float = 0.0,
) -> dict:
    """Calcula el factor ``phi`` de la ecuación D.5-4."""
    geometria = calcular_f0_f1_D_5_5_D_5_6(a_mm, w_mm)
    K_IH = _validar_finito_D5(
        "K_IH_MPa_sqrt_m",
        K_IH_MPa_sqrt_m,
        minimo=0.0,
        estricto=True,
    )
    pc = _validar_finito_D5("pc_MPa", pc_MPa, minimo=0.0, estricto=True)
    beta = _validar_finito_D5("beta", beta, minimo=0.0)
    if beta >= 1.0:
        raise ValueError("beta debe ser menor que 1 para D.5-4.")
    w_m = geometria["w_mm"] / 1_000.0
    f0 = geometria["f0"]
    f1 = geometria["f1"]
    uno_menos_beta3 = 1.0 - beta**3
    prefactor = (
        6.0 * f0 * w_m * pc**2
        / (math.pi * f1 * uno_menos_beta3 * K_IH**2)
    )
    termino_interno = (
        (1.0 - beta) ** 2
        + math.pi
        * f1
        * uno_menos_beta3
        * K_IH**2
        / (3.0 * f0 * w_m * pc**2)
    )
    phi_cuadrado = prefactor * (
        beta - 1.0 + math.sqrt(termino_interno)
    )
    if phi_cuadrado < -1e-12:
        raise ValueError("D.5-4 produjo phi² negativo.")
    phi = math.sqrt(max(phi_cuadrado, 0.0))
    return {
        **geometria,
        "beta": beta,
        "phi": phi,
        "referencia_normativa": "CSA N285.8-15 D.5-4",
    }


def calcular_sigma_th_D_5_2(
    *,
    a_mm: float,
    w_mm: float,
    rho_um: float,
    K_IH_MPa_sqrt_m: float,
    parametros: ParametrosD5_3,
    pc_MPa: float = P_C_D_5_1_MPA,
    beta: float = 0.0,
    phi_pl: float = 1.0,
) -> dict:
    """Calcula la tensión umbral pico ``sigma_th`` — D.5-2 a D.5-7."""
    a = _validar_finito_D5("a_mm", a_mm, minimo=0.0, estricto=True)
    if a > 2.0:
        raise ValueError("D.5.3.2.3 limita la profundidad a a <= 2.0 mm.")
    rho = _validar_finito_D5(
        "rho_um", rho_um, minimo=0.0, estricto=True
    )
    if rho < 10.0:
        raise ValueError("D.5.3.2.3 requiere rho >= 10 µm.")
    pc = _validar_finito_D5("pc_MPa", pc_MPa, minimo=0.0, estricto=True)
    phi_pl = _validar_finito_D5(
        "phi_pl", phi_pl, minimo=0.0, estricto=True
    )
    for nombre in ("C1", "C2", "C3"):
        _validar_finito_D5(
            f"parametros.{nombre}",
            getattr(parametros, nombre),
        )
    _validar_finito_D5(
        "parametros.eta",
        parametros.eta,
        minimo=0.0,
    )
    theta = calcular_theta_D_5_3(K_IH_MPa_sqrt_m, rho, pc)
    phi = calcular_phi_D_5_4(
        a,
        w_mm,
        K_IH_MPa_sqrt_m,
        pc,
        beta,
    )
    S_c = calcular_Sc_D_5_7(K_IH_MPa_sqrt_m, pc)
    incremento = theta["theta"] * (
        1.14 * parametros.C1 * phi_pl
        + 2.0 * parametros.C2 * phi["phi"] * theta["theta"]
    ) / (1.0 + theta["theta"])
    factor_profundidad = 1.0 - parametros.C3 * (
        S_c["S_c_mm"] / a
    ) ** parametros.eta
    # D.5-2, p. 204. El factor de profundidad multiplica solo al incremento.
    sigma_th = pc * (1.0 + incremento * factor_profundidad)
    if sigma_th <= 0.0:
        raise ValueError(
            "D.5-2 produjo sigma_th no positiva; verifique Tabla D.9 "
            "y los límites de aplicabilidad."
        )
    return {
        "sigma_th_MPa": sigma_th,
        "pc_MPa": pc,
        "theta": theta["theta"],
        "phi": phi["phi"],
        "phi_pl": phi_pl,
        "beta": beta,
        "S_c_mm": S_c["S_c_mm"],
        "factor_profundidad": factor_profundidad,
        "parametros_D5_3": parametros,
        "referencia_normativa": "CSA N285.8-15 D.5-2 a D.5-7",
    }


def calcular_limite_fluencia_D_5_8(sigma_y_MPa: float, nu: float) -> float:
    """Calcula el segundo miembro de la condición D.5-8."""
    sigma_y = _validar_finito_D5(
        "sigma_y_MPa", sigma_y_MPa, minimo=0.0, estricto=True
    )
    nu = _validar_finito_D5("nu", nu, minimo=0.0)
    if nu >= 0.5:
        raise ValueError("nu debe ser menor que 0.5.")
    return sigma_y / math.sqrt(1.0 - nu + nu**2)


def calcular_phi_pl_D_5_9(theta: float, beta_c: float) -> float:
    """Calcula el factor plástico ``phi_pl`` — D.5-9."""
    theta = _validar_finito_D5("theta", theta, minimo=0.0)
    beta_c = _validar_finito_D5(
        "beta_c", beta_c, minimo=0.0, estricto=True
    )
    if beta_c >= 1.0:
        raise ValueError("beta_c debe ser menor que 1 para D.5-9.")
    return 2.0 / (1.0 + 2.0 * theta) * math.sqrt(
        theta**2 / (1.0 - beta_c) + 1.0 / (4.0 * beta_c)
    )


def evaluar_sigma_th_elastoplastica_D_5_3_2_1(
    *,
    a_mm: float,
    w_mm: float,
    rho_um: float,
    K_IH_MPa_sqrt_m: float,
    sigma_y_MPa: float,
    nu: float,
    parametros: ParametrosD5_3,
    parametros_elastoplasticos: ParametrosD5_3 | None = None,
    pc_MPa: float = P_C_D_5_1_MPA,
) -> dict:
    """Selecciona la rama D.5-8 preservando parámetros distintos de D.9."""
    parametros_pl = (
        parametros
        if parametros_elastoplasticos is None
        else parametros_elastoplasticos
    )
    elastica = calcular_sigma_th_D_5_2(
        a_mm=a_mm,
        w_mm=w_mm,
        rho_um=rho_um,
        K_IH_MPa_sqrt_m=K_IH_MPa_sqrt_m,
        parametros=parametros,
        pc_MPa=pc_MPa,
        beta=0.0,
        phi_pl=1.0,
    )
    limite = calcular_limite_fluencia_D_5_8(sigma_y_MPa, nu)
    hay_fluencia = elastica["sigma_th_MPa"] > limite
    if not hay_fluencia:
        return {
            **elastica,
            "sigma_th_elastica_MPa": elastica["sigma_th_MPa"],
            "limite_fluencia_D_5_8_MPa": limite,
            "se_predice_fluencia": False,
            "comportamiento_usado": "elastico",
            "referencia_normativa": "CSA N285.8-15 D.5.3.2.1",
        }

    if parametros_pl.C_beta is None or parametros_pl.C_beta_c is None:
        raise ValueError(
            "La rama elastoplástica requiere C_beta y C_beta_c "
            "de la Tabla D.9."
        )
    sigma_y = _validar_finito_D5(
        "sigma_y_MPa", sigma_y_MPa, minimo=0.0, estricto=True
    )
    pc = _validar_finito_D5("pc_MPa", pc_MPa, minimo=0.0, estricto=True)
    beta = parametros_pl.C_beta * pc / sigma_y
    beta_c = parametros_pl.C_beta_c * pc / sigma_y
    theta = calcular_theta_D_5_3(K_IH_MPa_sqrt_m, rho_um, pc)["theta"]
    phi_pl = calcular_phi_pl_D_5_9(theta, beta_c)
    elastoplastica = calcular_sigma_th_D_5_2(
        a_mm=a_mm,
        w_mm=w_mm,
        rho_um=rho_um,
        K_IH_MPa_sqrt_m=K_IH_MPa_sqrt_m,
        parametros=parametros_pl,
        pc_MPa=pc,
        beta=beta,
        phi_pl=phi_pl,
    )
    return {
        **elastoplastica,
        "sigma_th_elastica_MPa": elastica["sigma_th_MPa"],
        "limite_fluencia_D_5_8_MPa": limite,
        "se_predice_fluencia": True,
        "comportamiento_usado": "elastoplastico",
        "beta_c": beta_c,
        "referencia_normativa": "CSA N285.8-15 D.5-2 a D.5-11",
    }


def evaluar_sigma_th_tabla_D9_D_5_3_2_1(
    *,
    tipo_falla: str,
    a_mm: float,
    w_mm: float,
    rho_um: float,
    K_IH_MPa_sqrt_m: float,
    sigma_y_MPa: float,
    nu: float,
    pc_MPa: float = P_C_D_5_1_MPA,
) -> dict:
    """Evalúa D.5.3.2.1 cargando automáticamente ambas filas de D.9."""
    tipo = _normalizar_tipo_falla_D9(tipo_falla)
    parametros_el = obtener_parametros_tabla_D_9(tipo, "elastico")
    parametros_pl = obtener_parametros_tabla_D_9(tipo, "elastoplastico")
    resultado = evaluar_sigma_th_elastoplastica_D_5_3_2_1(
        a_mm=a_mm,
        w_mm=w_mm,
        rho_um=rho_um,
        K_IH_MPa_sqrt_m=K_IH_MPa_sqrt_m,
        sigma_y_MPa=sigma_y_MPa,
        nu=nu,
        parametros=parametros_el,
        parametros_elastoplasticos=parametros_pl,
        pc_MPa=pc_MPa,
    )
    return {
        **resultado,
        "tipo_falla_tabla_D9": tipo,
        "parametros_elasticos_D9": parametros_el,
        "parametros_elastoplasticos_D9": parametros_pl,
        "referencia_normativa": "CSA N285.8-15 D.5.3.2 / Tabla D.9",
    }


def validar_limites_D_5_3_2_3(
    *,
    a_mm: float,
    rho_um: float,
    pc_MPa: float,
    sigma_y_MPa: float,
    condicion_no_ratcheting: bool = False,
    H_eq_ppm: float | None = None,
) -> dict:
    """Valida los límites explícitos de D.5.3.2.3."""
    a = _validar_finito_D5("a_mm", a_mm, minimo=0.0)
    rho = _validar_finito_D5("rho_um", rho_um, minimo=0.0)
    pc = _validar_finito_D5("pc_MPa", pc_MPa, minimo=0.0)
    sigma_y = _validar_finito_D5(
        "sigma_y_MPa", sigma_y_MPa, minimo=0.0, estricto=True
    )
    if condicion_no_ratcheting and H_eq_ppm is None:
        raise ValueError(
            "Para condición no-ratcheting debe indicarse H_eq_ppm."
        )
    cumple_H = True
    if H_eq_ppm is not None:
        H_eq = _validar_finito_D5("H_eq_ppm", H_eq_ppm, minimo=0.0)
        cumple_H = (not condicion_no_ratcheting) or H_eq <= 40.0
    else:
        H_eq = None
    criterios = {
        "rho_mayor_o_igual_10_um": rho >= 10.0,
        "a_menor_o_igual_2_mm": a <= 2.0,
        "pc_menor_o_igual_sigma_y": pc <= sigma_y,
        "H_eq_menor_o_igual_40_ppm_si_no_ratcheting": cumple_H,
    }
    return {
        **criterios,
        "cumple_limites_D_5_3_2_3": all(criterios.values()),
        "H_eq_ppm": H_eq,
        "referencia_normativa": "CSA N285.8-15 D.5.3.2.3",
    }


def calcular_cuantil_F_NR_D_5_12(probabilidad: float = 0.5) -> dict:
    """Calcula un cuantil de la distribución lognormal de D.5-12."""
    p = _validar_finito_D5(
        "probabilidad", probabilidad, minimo=0.0, estricto=True
    )
    if p >= 1.0:
        raise ValueError("probabilidad debe ser menor que 1.")
    z = float(norm.ppf(p))
    F_NR = DELTA_F_NR_D_5_12 + math.exp(
        MU_F_NR_D_5_12 + ETA_F_NR_D_5_12 * z
    )
    return {
        "F_NR": F_NR,
        "probabilidad": p,
        "mu": MU_F_NR_D_5_12,
        "eta": ETA_F_NR_D_5_12,
        "delta": DELTA_F_NR_D_5_12,
        "referencia_normativa": "CSA N285.8-15 D.5-12",
    }


def muestrear_F_NR_D_5_12(
    cantidad: int = 1,
    semilla: int | None = None,
) -> np.ndarray:
    """Muestrea la distribución lognormal de tres parámetros D.5-12."""
    cantidad = int(cantidad)
    if cantidad <= 0:
        raise ValueError("cantidad debe ser un entero positivo.")
    rng = np.random.default_rng(semilla)
    return DELTA_F_NR_D_5_12 + np.exp(
        rng.normal(MU_F_NR_D_5_12, ETA_F_NR_D_5_12, cantidad)
    )


def muestrear_F_NR_D_5_13(
    cantidad: int = 1,
    semilla: int | None = None,
    correlacion: float = 0.83,
) -> np.ndarray:
    """Simula D.5-13 con las dos normales correlacionadas indicadas."""
    cantidad = int(cantidad)
    if cantidad <= 0:
        raise ValueError("cantidad debe ser un entero positivo.")
    correlacion = _validar_finito_D5("correlacion", correlacion)
    if not -1.0 <= correlacion <= 1.0:
        raise ValueError("correlacion debe estar entre -1 y 1.")
    medias = np.array([11.6, 2.39])
    desvios = np.array([1.42, 0.272])
    covarianza = np.array(
        [
            [desvios[0] ** 2, correlacion * desvios[0] * desvios[1]],
            [correlacion * desvios[0] * desvios[1], desvios[1] ** 2],
        ]
    )
    muestras = np.random.default_rng(semilla).multivariate_normal(
        medias, covarianza, size=cantidad
    )
    if np.any(np.isclose(muestras[:, 1], 0.0)):
        raise ZeroDivisionError("Una muestra del denominador resultó cero.")
    return np.exp(2.0 - muestras[:, 0] / muestras[:, 1])


def calcular_sigma_th_no_ratcheting_D_5_3_2_2(
    sigma_th_ratcheting_MPa: float,
    F_NR: float,
) -> dict:
    """Multiplica el umbral ratcheting por ``F_NR`` según D.5.3.2.2."""
    sigma = _validar_finito_D5(
        "sigma_th_ratcheting_MPa",
        sigma_th_ratcheting_MPa,
        minimo=0.0,
        estricto=True,
    )
    factor = _validar_finito_D5("F_NR", F_NR, minimo=0.0, estricto=True)
    return {
        "sigma_th_ratcheting_MPa": sigma,
        "F_NR": factor,
        "sigma_th_no_ratcheting_MPa": sigma * factor,
        "referencia_normativa": "CSA N285.8-15 D.5.3.2.2",
    }


def calcular_F_beta_D_5_15(
    k_t: float,
    beta_5: float = PARAMETROS_BETA_D_5_16[4],
) -> float:
    """Calcula ``F_beta = sech((k_t-1)/beta_5²)``."""
    k_t = _validar_finito_D5("k_t", k_t, minimo=0.0, estricto=True)
    beta_5 = _validar_finito_D5(
        "beta_5", beta_5, minimo=0.0, estricto=True
    )
    return 1.0 / math.cosh((k_t - 1.0) / beta_5**2)


def calcular_indice_reduccion_carga_D_5_17(
    sigma_n_prec_app_MPa: float,
    sigma_n_full_app_MPa: float,
    sigma_n_res_MPa: float,
) -> dict:
    """Calcula el índice de reducción de carga ``I_LR`` — D.5-17."""
    sigma_prec = _validar_finito_D5(
        "sigma_n_prec_app_MPa", sigma_n_prec_app_MPa
    )
    sigma_full = _validar_finito_D5(
        "sigma_n_full_app_MPa", sigma_n_full_app_MPa
    )
    sigma_res = _validar_finito_D5("sigma_n_res_MPa", sigma_n_res_MPa)
    denominador = sigma_full + sigma_res
    if math.isclose(denominador, 0.0, abs_tol=1e-15):
        raise ZeroDivisionError(
            "sigma_n_full_app_MPa + sigma_n_res_MPa no puede ser cero."
        )
    I_LR = 1.0 - (sigma_prec + sigma_res) / denominador
    return {
        "I_LR": I_LR,
        "referencia_normativa": "CSA N285.8-15 D.5-17",
    }


def calcular_sigma_ocr_media_D_5_14(
    *,
    sigma_hf_MPa: float,
    k_t: float,
    I_LR: float,
    no_ratcheting: bool,
    N_HF: float,
    sigma_th_MPa: float,
    parametros_beta: tuple[
        float, float, float, float, float, float
    ] = PARAMETROS_BETA_D_5_16,
) -> dict:
    """Calcula la media predicha ``sigma_ocr^M`` — D.5-14 a D.5-16."""
    sigma_hf = _validar_finito_D5(
        "sigma_hf_MPa", sigma_hf_MPa, minimo=0.0, estricto=True
    )
    k_t = _validar_finito_D5("k_t", k_t, minimo=0.0, estricto=True)
    I_LR = _validar_finito_D5("I_LR", I_LR)
    N_HF = _validar_finito_D5("N_HF", N_HF, minimo=0.0, estricto=True)
    sigma_th = _validar_finito_D5(
        "sigma_th_MPa", sigma_th_MPa, minimo=0.0, estricto=True
    )
    if len(parametros_beta) != 6:
        raise ValueError("parametros_beta debe contener beta_1 a beta_6.")
    beta_1, beta_2, beta_3, beta_4, beta_5, beta_6 = (
        _validar_finito_D5(f"beta_{i}", valor)
        for i, valor in enumerate(parametros_beta, start=1)
    )
    if beta_1 <= 0.0 or beta_5 <= 0.0 or beta_6 <= 0.0:
        raise ValueError("beta_1, beta_5 y beta_6 deben ser positivos.")
    I_NR = 1 if no_ratcheting else 0
    F_beta = calcular_F_beta_D_5_15(k_t, beta_5)
    exponente = (
        beta_2**2 / k_t**0.4
        + beta_3 * I_LR
        + beta_4 * I_NR * math.log(N_HF)
    )
    factor_umbral = beta_6**I_NR * sigma_th / sigma_hf
    sigma_M = (
        beta_1
        * sigma_hf
        * math.exp(exponente)
        * factor_umbral**F_beta
    )
    return {
        "sigma_ocr_M_MPa": sigma_M,
        "F_beta": F_beta,
        "I_NR": I_NR,
        "parametros_beta": tuple(parametros_beta),
        "referencia_normativa": "CSA N285.8-15 D.5-14 a D.5-16",
    }


def calcular_PI_sigma_D_5_20(
    CL: float = 0.95,
    DF_sigma: int = DF_SIGMA_D_5_20,
    SE_sigma: float = SE_SIGMA_D_5_20,
) -> dict:
    """Calcula el intervalo de predicción conservador de D.5-20."""
    CL = _validar_finito_D5("CL", CL, minimo=0.0, estricto=True)
    if CL >= 1.0:
        raise ValueError("CL debe ser menor que 1.")
    DF = int(DF_sigma)
    if DF <= 0:
        raise ValueError("DF_sigma debe ser un entero positivo.")
    SE = _validar_finito_D5(
        "SE_sigma", SE_sigma, minimo=0.0, estricto=True
    )
    cuantilo_t = float(student_t.ppf((1.0 + CL) / 2.0, DF))
    PI = 1.42 * SE * cuantilo_t
    return {
        "PI_sigma": PI,
        "CL": CL,
        "DF_sigma": DF,
        "SE_sigma": SE,
        "cuantilo_t": cuantilo_t,
        "referencia_normativa": "CSA N285.8-15 D.5-20",
    }


def calcular_limites_sigma_ocr_D_5_18_D_5_20(
    sigma_ocr_M_MPa: float,
    CL: float = 0.95,
) -> dict:
    """Calcula los límites inferior y superior de D.5-18/D.5-19."""
    sigma_M = _validar_finito_D5(
        "sigma_ocr_M_MPa",
        sigma_ocr_M_MPa,
        minimo=0.0,
        estricto=True,
    )
    intervalo = calcular_PI_sigma_D_5_20(CL)
    PI = intervalo["PI_sigma"]
    return {
        **intervalo,
        "sigma_ocr_M_MPa": sigma_M,
        "sigma_ocr_L_MPa": sigma_M * math.exp(-PI),
        "sigma_ocr_U_MPa": sigma_M * math.exp(PI),
        "referencia_normativa": "CSA N285.8-15 D.5-18 a D.5-20",
    }


def calcular_vector_Vo_D_5_24_D_5_29(
    *,
    sigma_hf_MPa: float,
    k_t: float,
    I_LR: float,
    no_ratcheting: bool,
    sigma_th_MPa: float,
    parametros_beta: tuple[
        float, float, float, float, float, float
    ] = PARAMETROS_BETA_D_5_16,
) -> np.ndarray:
    """Calcula el vector de derivadas ``V_o`` de D.5-24 a D.5-29."""
    sigma_hf = _validar_finito_D5(
        "sigma_hf_MPa", sigma_hf_MPa, minimo=0.0, estricto=True
    )
    k_t = _validar_finito_D5("k_t", k_t, minimo=0.0, estricto=True)
    I_LR = _validar_finito_D5("I_LR", I_LR)
    sigma_th = _validar_finito_D5(
        "sigma_th_MPa", sigma_th_MPa, minimo=0.0, estricto=True
    )
    if len(parametros_beta) != 6:
        raise ValueError("parametros_beta debe contener beta_1 a beta_6.")
    beta_1, beta_2, _, _, beta_5, beta_6 = (
        _validar_finito_D5(f"beta_{i}", valor)
        for i, valor in enumerate(parametros_beta, start=1)
    )
    if beta_1 <= 0.0 or beta_5 <= 0.0 or beta_6 <= 0.0:
        raise ValueError("beta_1, beta_5 y beta_6 deben ser positivos.")
    I_NR = 1 if no_ratcheting else 0
    x = (k_t - 1.0) / beta_5**2
    cosh_x = math.cosh(x)
    termino_log = math.log(sigma_th / sigma_hf) + I_NR * math.log(beta_6)
    V_o_5 = (
        2.0
        * (k_t - 1.0)
        / beta_5**3
        * math.sinh(x)
        * cosh_x**-2
        * termino_log
    )
    return np.array(
        [
            1.0 / beta_1,
            2.0 * beta_2 / k_t**0.4,
            I_LR,
            0.0,
            V_o_5,
            I_NR / beta_6 * cosh_x**-1,
        ],
        dtype=float,
    )


def calcular_PI_o_D_5_23(
    V_o: np.ndarray,
    W_o: np.ndarray | None = None,
    *,
    CL: float = 0.95,
    DF_o: int = DF_SIGMA_D_5_20,
    SE_o: float = SE_SIGMA_D_5_20,
) -> dict:
    """Calcula ``PI_o`` — D.5-23; usa la Tabla D.10 por defecto."""
    V = np.asarray(V_o, dtype=float)
    W = (
        obtener_matriz_W_o_tabla_D_10()
        if W_o is None
        else np.asarray(W_o, dtype=float)
    )
    if V.shape != (6,):
        raise ValueError("V_o debe contener seis componentes.")
    if W.shape != (6, 6):
        raise ValueError("W_o debe ser una matriz 6x6 de la Tabla D.10.")
    if not np.isfinite(V).all() or not np.isfinite(W).all():
        raise ValueError("V_o y W_o deben contener valores finitos.")
    if not np.allclose(W, W.T, rtol=0.0, atol=1e-12):
        raise ValueError("W_o debe ser simétrica.")
    CL = _validar_finito_D5("CL", CL, minimo=0.0, estricto=True)
    if CL >= 1.0:
        raise ValueError("CL debe ser menor que 1.")
    DF = int(DF_o)
    if DF <= 0:
        raise ValueError("DF_o debe ser un entero positivo.")
    SE = _validar_finito_D5("SE_o", SE_o, minimo=0.0, estricto=True)
    termino_varianza = 1.0 + float(V @ W @ V.T)
    if termino_varianza < 0.0:
        raise ValueError("1 + V_o W_o V_o^T no puede ser negativo.")
    cuantilo_t = float(student_t.ppf((1.0 + CL) / 2.0, DF))
    PI_o = SE * cuantilo_t * math.sqrt(termino_varianza)
    return {
        "PI_o": PI_o,
        "CL": CL,
        "DF_o": DF,
        "SE_o": SE,
        "cuantilo_t": cuantilo_t,
        "termino_varianza": termino_varianza,
        "referencia_normativa": "CSA N285.8-15 D.5-23",
    }


def calcular_limites_multivariables_D_5_21_D_5_23(
    sigma_ocr_M_MPa: float,
    V_o: np.ndarray,
    W_o: np.ndarray | None = None,
    *,
    CL: float = 0.95,
) -> dict:
    """Calcula D.5-21/D.5-22 con ``W_o`` de D.10 por defecto."""
    sigma_M = _validar_finito_D5(
        "sigma_ocr_M_MPa",
        sigma_ocr_M_MPa,
        minimo=0.0,
        estricto=True,
    )
    intervalo = calcular_PI_o_D_5_23(V_o, W_o, CL=CL)
    PI_o = intervalo["PI_o"]
    return {
        **intervalo,
        "sigma_ocr_M_MPa": sigma_M,
        "sigma_ocr_L_MPa": sigma_M * math.exp(-PI_o),
        "sigma_ocr_U_MPa": sigma_M * math.exp(PI_o),
        "referencia_normativa": "CSA N285.8-15 D.5-21 a D.5-23",
    }


def evaluar_sigma_ocr_multivariable_D_5_4_3(
    *,
    sigma_hf_MPa: float,
    k_t: float,
    I_LR: float,
    no_ratcheting: bool,
    N_HF: float,
    sigma_th_MPa: float,
    W_o: np.ndarray | None = None,
    CL: float = 0.95,
) -> dict:
    """Integra D.5-14 a D.5-29 con ``W_o`` de D.10 por defecto."""
    media = calcular_sigma_ocr_media_D_5_14(
        sigma_hf_MPa=sigma_hf_MPa,
        k_t=k_t,
        I_LR=I_LR,
        no_ratcheting=no_ratcheting,
        N_HF=N_HF,
        sigma_th_MPa=sigma_th_MPa,
    )
    V_o = calcular_vector_Vo_D_5_24_D_5_29(
        sigma_hf_MPa=sigma_hf_MPa,
        k_t=k_t,
        I_LR=I_LR,
        no_ratcheting=no_ratcheting,
        sigma_th_MPa=sigma_th_MPa,
    )
    limites = calcular_limites_multivariables_D_5_21_D_5_23(
        media["sigma_ocr_M_MPa"],
        V_o,
        W_o,
        CL=CL,
    )
    return {
        "media": media,
        "V_o": V_o,
        **limites,
        "referencia_normativa": "CSA N285.8-15 D.5.4.3",
    }


def normalizar_condiciones_D_5_4_4(
    *,
    rho_um: float,
    I_LR: float,
) -> dict:
    """Aplica los límites de radio e índice de reducción de D.5.4.4."""
    rho = _validar_finito_D5(
        "rho_um", rho_um, minimo=0.0, estricto=True
    )
    if rho < 15.0:
        raise ValueError("D.5.4.4 requiere rho >= 15 µm.")
    I = _validar_finito_D5("I_LR", I_LR, minimo=0.0)
    return {
        "rho_original_um": rho,
        "rho_efectivo_para_k_t_um": min(rho, 300.0),
        "radio_limitado_a_300_um": rho > 300.0,
        "I_LR_original": I,
        "I_LR_efectivo": min(I, 0.2),
        "I_LR_limitado_a_0_2": I > 0.2,
        "referencia_normativa": "CSA N285.8-15 D.5.4.4",
    }


def validar_limites_D_5_4(
    k_t: float,
    sigma_n_hf_MPa: float,
    *,
    rho_um: float | None = None,
    I_LR: float | None = None,
) -> dict:
    """Valida D.5.4 y, si se aportan, normaliza rho e I_LR."""
    k_t = _validar_finito_D5("k_t", k_t, minimo=0.0)
    sigma_n = _validar_finito_D5(
        "sigma_n_hf_MPa", sigma_n_hf_MPa, minimo=0.0
    )
    criterios = {
        "k_t_mayor_o_igual_3": k_t >= 3.0,
        "sigma_n_hf_mayor_o_igual_50_MPa": sigma_n >= 50.0,
    }
    resultado = {
        **criterios,
        "cumple_limites_mostrados_D_5_4": all(criterios.values()),
        "referencia_normativa": "CSA N285.8-15 D.5.4.2 a D.5.4.4",
    }
    if (rho_um is None) != (I_LR is None):
        raise ValueError("rho_um e I_LR deben indicarse juntos.")
    if rho_um is not None:
        resultado["condiciones_D_5_4_4"] = normalizar_condiciones_D_5_4_4(
            rho_um=rho_um,
            I_LR=I_LR,
        )
    return resultado
