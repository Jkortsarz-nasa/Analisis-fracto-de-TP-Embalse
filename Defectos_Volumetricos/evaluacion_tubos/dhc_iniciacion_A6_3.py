"""Iniciación de DHC en defectos volumétricos — CSA N285.8-15 A.6.3.

Esta biblioteca implementa el bloque del procedimiento proporcionado:

- contexto y clasificación general, A.6.3.1.1;
- rutas de evaluación de Nivel A, A.6.3.1.2 y A.6.3.1.3;
- tensión principal pico en la punta, A.6.3.2;
- precipitación en cooldown y disolución en heat-up, A.6.3.3;
- evaluación por tensión umbral, A.6.3.4;
- procedimiento de zona de proceso hasta A.6.3.6 y A.6-102;
- coeficientes y límites normativos de las Tablas A.6 a A.10.

Se mantiene separada de ``dhc.py`` (A.5.3) y de
``iniciacion_hidruros_D5.py`` (propiedades del Anexo D.5).

Convenciones:

- tensiones: MPa;
- ``K_I``: MPa·sqrt(m);
- radio de raíz: mm, convertido internamente a m;
- concentraciones de H/D: ppm;
- temperaturas de entrada: °C.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Mapping

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


R_GASES_J_MOL_K = 8.314
V_H_M3_MOL = 1.67e-6
C_D_TSSD_PPM = 8.19e4
Q_D_TSSD_J_MOL = 34_500.0
TABLA_A_6 = {
    "BPF": (
        (0, 1.1215, 0.60, 1.00, 0.066864, -0.032447, 1.50, 1.00, 1.042060, -1.122258),
        (1, 0.6829, 0.60, 1.00, 0.146199, -0.125525, 1.25, 1.00, 1.073275, -1.177492),
        (2, 0.5255, 0.60, 1.00, -0.032497, 0.103739, 1.25, 1.00, 0.447035, -0.508084),
        (3, 0.4410, 0.60, 1.00, -0.032497, 0.103739, 1.25, 1.00, 0.447035, -0.508084),
    ),
    "V-notch": (
        (0, 1.1215, 0.40, 1.00, -0.772638, 0.991401, 1.25, 1.00, 0.896938, -0.361000),
        (1, 0.6829, 0.40, 1.00, -0.360556, 0.490316, 0.75, 1.00, -0.314825, 0.808435),
        (2, 0.5255, 0.40, 1.00, -0.146811, 0.269742, 0.50, 1.00, -0.265783, 0.646552),
        (3, 0.4410, 0.40, 1.00, -0.146811, 0.269742, 0.50, 1.00, -0.265783, 0.646552),
    ),
}
TABLA_A_7 = {
    "BPF": {
        90.0: (
            (0, 1.04, 1.12),
            (1, 1.02, 1.10),
            (2, 1.02, 1.10),
            (3, 1.02, 1.10),
        ),
    },
    "V-notch": {
        0.0: (
            (0, 1.00, 1.00),
            (1, 1.00, 1.00),
            (2, 1.00, 1.00),
            (3, 1.00, 1.00),
        ),
        45.0: (
            (0, 1.01, 1.02),
            (1, 1.00, 1.01),
            (2, 1.00, 1.01),
            (3, 1.00, 1.01),
        ),
        90.0: (
            (0, 1.04, 1.12),
            (1, 1.02, 1.10),
            (2, 1.02, 1.10),
            (3, 1.02, 1.10),
        ),
        180.0: (
            (0, 1.24, 2.28),
            (1, 1.14, 2.09),
            (2, 1.14, 2.09),
            (3, 1.14, 2.09),
        ),
    },
}
TABLA_A_8 = {
    "V-notch": {
        45.0: (
            -1.566592,
            1.000000,
            1.838763,
            0.5540,
            0.0160,
            0.8580,
            0.5250,
        ),
        67.5: (
            -1.398637,
            1.000000,
            1.654382,
            0.4630,
            0.0210,
            0.8470,
            0.5160,
        ),
        90.0: (
            -1.304849,
            1.000000,
            1.563019,
            0.4140,
            0.0285,
            0.9910,
            0.5040,
        ),
        112.5: (
            -1.459365,
            0.959912,
            1.947094,
            7.0440,
            0.4150,
            0.7600,
            0.4940,
        ),
        135.0: (
            -0.553281,
            0.960384,
            0.721136,
            2.9800,
            0.5740,
            0.4100,
            0.5380,
        ),
        157.5: (
            -3.131819,
            0.609486,
            2.680602,
            1.2100,
            0.0122,
            0.0500,
            0.6500,
        ),
    },
    "Round-bottom BPF": {
        90.0: (
            -1.915289,
            1.000000,
            1.928605,
            2.4280,
            0.0700,
            0.0500,
            0.8350,
        ),
    },
    "Flat-bottom BPF": {
        90.0: (
            -1.974369,
            1.000000,
            1.999370,
            2.5700,
            0.0670,
            0.0500,
            0.8050,
        ),
    },
}
TABLA_A_9 = {
    "Round-bottom BPF": {
        "C1": -0.02970,
        "C2": 0.02330,
        "C3": -0.004362,
        "X1": 0.5175,
        "X2": 0.4297,
        "X3": 0.2764,
        "X4": 0.5716,
    },
    "Flat-bottom BPF": {
        "C1": -0.02550,
        "C2": 0.02100,
        "C3": -0.004146,
        "X1": 0.5356,
        "X2": 0.4969,
        "X3": 0.2666,
        "X4": 0.5491,
    },
}
LIMITES_TABLA_A_10 = {
    "V-notch": {
        "angulo_flancos_2omega_grados": (45.0, 135.0),
        "b_mm": None,
        "a_sobre_w": (0.025, 0.375),
        "rho_sobre_w": (0.0025, 0.125),
        "a_sobre_rho": (1.0, 150.0),
        "s_sobre_w": (0.0, 0.10),
        "s_sobre_a": (0.0, 1.6),
    },
    "BPF": {
        "angulo_flancos_2omega_grados": None,
        "b_mm": (1.5, 1.5),
        "a_sobre_w": (0.025, 0.150),
        "rho_sobre_w": (0.0025, 0.125),
        "a_sobre_rho": (1.0, 60.0),
        "s_sobre_w": (0.0, 0.10),
        "s_sobre_a": (0.0, 2.0),
    },
}


def _validar_finito_A63(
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


def _normalizar_tipo_falla_tablas_A_6_A_7(tipo_falla: str) -> str:
    clave = (
        str(tipo_falla)
        .strip()
        .lower()
        .replace("-", "_")
        .replace(" ", "_")
    )
    aliases = {
        "bpf": "BPF",
        "bearing_pad_fretting": "BPF",
        "bearing_pad_fretting_flaw": "BPF",
        "v_notch": "V-notch",
        "vnotch": "V-notch",
        "debris_fretting": "V-notch",
        "debris_fretting_flaw": "V-notch",
    }
    if clave not in aliases:
        raise ValueError(
            "tipo_falla debe identificar 'BPF' o 'V-notch'."
        )
    return aliases[clave]


def _normalizar_tipo_entalla_tabla_A_8(tipo_entalla: str) -> str:
    clave = (
        str(tipo_entalla)
        .strip()
        .lower()
        .replace("-", "_")
        .replace(" ", "_")
    )
    aliases = {
        "v_notch": "V-notch",
        "vnotch": "V-notch",
        "round_bottom_bpf": "Round-bottom BPF",
        "bpf_round_bottom": "Round-bottom BPF",
        "round_bottom_bearing_pad_fretting": "Round-bottom BPF",
        "flat_bottom_bpf": "Flat-bottom BPF",
        "bpf_flat_bottom": "Flat-bottom BPF",
        "flat_bottom_bearing_pad_fretting": "Flat-bottom BPF",
    }
    if clave not in aliases:
        raise ValueError(
            "tipo_entalla debe ser 'V-notch', 'Round-bottom BPF' "
            "o 'Flat-bottom BPF'. El valor genérico 'BPF' es ambiguo."
        )
    return aliases[clave]


def obtener_tabla_A_6() -> list[dict]:
    """Devuelve una copia tabular de los coeficientes de la Tabla A.6."""
    filas = []
    for tipo_falla, datos in TABLA_A_6.items():
        for (
            j,
            f_j,
            phi_hj,
            xi_hj,
            alpha_hj,
            eta_hj,
            phi_vj,
            xi_vj,
            alpha_vj,
            eta_vj,
        ) in datos:
            filas.append(
                {
                    "tipo_falla": tipo_falla,
                    "j": j,
                    "f_j": f_j,
                    "phi_hj": phi_hj,
                    "xi_hj": xi_hj,
                    "alpha_hj": alpha_hj,
                    "eta_hj": eta_hj,
                    "phi_vj": phi_vj,
                    "xi_vj": xi_vj,
                    "alpha_vj": alpha_vj,
                    "eta_vj": eta_vj,
                }
            )
    return filas


def obtener_coeficientes_tabla_A_6(tipo_falla: str) -> dict:
    """Obtiene los vectores ``j=0..3`` de A.6 para BPF o V-notch."""
    tipo = _normalizar_tipo_falla_tablas_A_6_A_7(tipo_falla)
    datos = TABLA_A_6[tipo]
    matriz = np.asarray([fila[1:] for fila in datos], dtype=float)
    return {
        "tipo_falla": tipo,
        "j": np.asarray([fila[0] for fila in datos], dtype=int),
        "f_j": matriz[:, 0].copy(),
        "phi_hj": matriz[:, 1].copy(),
        "xi_hj": matriz[:, 2].copy(),
        "alpha_hj": matriz[:, 3].copy(),
        "eta_hj": matriz[:, 4].copy(),
        "phi_vj": matriz[:, 5].copy(),
        "xi_vj": matriz[:, 6].copy(),
        "alpha_vj": matriz[:, 7].copy(),
        "eta_vj": matriz[:, 8].copy(),
        "referencia_normativa": "CSA N285.8-15 Tabla A.6",
    }


def obtener_tabla_A_7() -> list[dict]:
    """Devuelve una copia tabular de los factores angulares de A.7."""
    filas = []
    for tipo_falla, por_angulo in TABLA_A_7.items():
        for angulo, datos in por_angulo.items():
            for j, f_kj, f_vj in datos:
                filas.append(
                    {
                        "tipo_falla": tipo_falla,
                        "angulo_flancos_2omega_grados": angulo,
                        "j": j,
                        "f_kj": f_kj,
                        "f_vj": f_vj,
                    }
                )
    return filas


def obtener_factores_angulo_tabla_A_7(
    *,
    tipo_falla: str,
    angulo_flancos_2omega_grados: float,
    interpolar: bool = True,
) -> dict:
    """Obtiene ``f_kj`` y ``f_vj``; interpola ángulos intermedios."""
    tipo = _normalizar_tipo_falla_tablas_A_6_A_7(tipo_falla)
    angulo = _validar_finito_A63(
        "angulo_flancos_2omega_grados",
        angulo_flancos_2omega_grados,
        minimo=0.0,
    )
    if not isinstance(interpolar, bool):
        raise TypeError("interpolar debe ser bool.")
    por_angulo = TABLA_A_7[tipo]
    disponibles = sorted(por_angulo)
    for angulo_tabla in disponibles:
        if math.isclose(angulo, angulo_tabla, abs_tol=1.0e-12):
            datos = por_angulo[angulo_tabla]
            return {
                "tipo_falla": tipo,
                "angulo_flancos_2omega_grados": angulo_tabla,
                "j": np.asarray([fila[0] for fila in datos], dtype=int),
                "f_kj": np.asarray([fila[1] for fila in datos], dtype=float),
                "f_vj": np.asarray([fila[2] for fila in datos], dtype=float),
                "interpolado": False,
                "intervalo_interpolacion_grados": None,
                "referencia_normativa": "CSA N285.8-15 Tabla A.7",
            }

    if not interpolar:
        raise ValueError("El ángulo no coincide con un valor de la Tabla A.7.")
    if len(disponibles) == 1:
        raise ValueError(
            "Para BPF la Tabla A.7 sólo proporciona 2omega = 90 grados."
        )
    if not disponibles[0] < angulo < disponibles[-1]:
        raise ValueError(
            "El ángulo está fuera del intervalo cubierto por la Tabla A.7."
        )
    inferior, superior = next(
        (a, b)
        for a, b in zip(disponibles, disponibles[1:])
        if a < angulo < b
    )
    fraccion = (angulo - inferior) / (superior - inferior)
    datos_inf = np.asarray(por_angulo[inferior], dtype=float)
    datos_sup = np.asarray(por_angulo[superior], dtype=float)
    factores = datos_inf[:, 1:] + fraccion * (
        datos_sup[:, 1:] - datos_inf[:, 1:]
    )
    return {
        "tipo_falla": tipo,
        "angulo_flancos_2omega_grados": angulo,
        "j": datos_inf[:, 0].astype(int),
        "f_kj": factores[:, 0],
        "f_vj": factores[:, 1],
        "interpolado": True,
        "fraccion_interpolacion": fraccion,
        "intervalo_interpolacion_grados": (inferior, superior),
        "referencia_normativa": "CSA N285.8-15 Tabla A.7",
    }


def obtener_tabla_A_8() -> list[dict]:
    """Devuelve una copia de los coeficientes de la Tabla A.8."""
    nombres = (
        "alpha_KP",
        "beta_KP",
        "gamma_coef_KP",
        "phi_KP",
        "eta_KP",
        "varphi_KP",
        "xi_KP",
    )
    filas = []
    for tipo_entalla, por_angulo in TABLA_A_8.items():
        for angulo, valores in por_angulo.items():
            filas.append(
                {
                    "tipo_entalla": tipo_entalla,
                    "angulo_flancos_2omega_grados": angulo,
                    **dict(zip(nombres, valores)),
                }
            )
    return filas


def obtener_coeficientes_tabla_A_8(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
) -> dict:
    """Obtiene una fila exacta de A.8; la norma prohíbe interpolar."""
    tipo = _normalizar_tipo_entalla_tabla_A_8(tipo_entalla)
    angulo = _validar_finito_A63(
        "angulo_flancos_2omega_grados",
        angulo_flancos_2omega_grados,
        minimo=0.0,
    )
    por_angulo = TABLA_A_8[tipo]
    coincidencia = next(
        (
            angulo_tabla
            for angulo_tabla in por_angulo
            if math.isclose(angulo, angulo_tabla, abs_tol=1.0e-12)
        ),
        None,
    )
    if coincidencia is None:
        disponibles = ", ".join(
            f"{valor:g}" for valor in sorted(por_angulo)
        )
        raise ValueError(
            "La Tabla A.8 no permite interpolación. "
            f"Ángulos disponibles para {tipo}: {disponibles} grados."
        )
    (
        alpha_KP,
        beta_KP,
        gamma_coef_KP,
        phi_KP,
        eta_KP,
        varphi_KP,
        xi_KP,
    ) = por_angulo[coincidencia]
    return {
        "tipo_entalla": tipo,
        "angulo_flancos_2omega_grados": coincidencia,
        "alpha_KP": alpha_KP,
        "beta_KP": beta_KP,
        "gamma_coef_KP": gamma_coef_KP,
        "phi_KP": phi_KP,
        "eta_KP": eta_KP,
        "varphi_KP": varphi_KP,
        "xi_KP": xi_KP,
        "interpolado": False,
        "interpolacion_permitida": False,
        "referencia_normativa": "CSA N285.8-15 Tabla A.8",
    }


def obtener_tabla_A_9() -> list[dict]:
    """Devuelve los coeficientes de desplazamiento de la Tabla A.9."""
    return [
        {
            "tipo_entalla": tipo_entalla,
            **coeficientes.copy(),
            "referencia_normativa": "CSA N285.8-15 Tabla A.9",
        }
        for tipo_entalla, coeficientes in TABLA_A_9.items()
    ]


def obtener_coeficientes_tabla_A_9(tipo_entalla: str) -> dict:
    """Selecciona automáticamente la fila BPF de la Tabla A.9."""
    tipo = _normalizar_tipo_entalla_tabla_A_8(tipo_entalla)
    if tipo == "V-notch":
        raise ValueError(
            "La Tabla A.9 no aplica a V-notch; A.6-99 establece phi=0."
        )
    return {
        "tipo_entalla": tipo,
        **TABLA_A_9[tipo].copy(),
        "referencia_normativa": "CSA N285.8-15 Tabla A.9",
    }


def obtener_limites_tabla_A_10(tipo_entalla: str) -> dict:
    """Devuelve los límites aplicables de la Tabla A.10."""
    tipo = _normalizar_tipo_entalla_tabla_A_8(tipo_entalla)
    categoria = "V-notch" if tipo == "V-notch" else "BPF"
    return {
        "tipo_entalla": tipo,
        "categoria_tabla_A_10": categoria,
        **LIMITES_TABLA_A_10[categoria].copy(),
        "referencia_normativa": "CSA N285.8-15 Tabla A.10",
    }


def validar_limites_funciones_peso_tabla_A_10(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
    a_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    b_mm: float | None = None,
) -> dict:
    """Valida todos los cocientes y dimensiones de la Tabla A.10."""
    tipo = _normalizar_tipo_entalla_tabla_A_8(tipo_entalla)
    angulo = _validar_finito_A63(
        "angulo_flancos_2omega_grados",
        angulo_flancos_2omega_grados,
        minimo=0.0,
    )
    a = _validar_finito_A63(
        "a_mm", a_mm, minimo=0.0, estricto=True
    )
    rho = _validar_finito_A63(
        "rho_mm", rho_mm, minimo=0.0, estricto=True
    )
    s = _validar_finito_A63("s_mm", s_mm, minimo=0.0)
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    limites = obtener_limites_tabla_A_10(tipo)

    def dentro(valor: float, intervalo: tuple[float, float]) -> bool:
        minimo, maximo = intervalo
        tolerancia = 1.0e-12 * max(1.0, abs(minimo), abs(maximo))
        return minimo - tolerancia <= valor <= maximo + tolerancia

    valores = {
        "a_sobre_w": a / w,
        "rho_sobre_w": rho / w,
        "a_sobre_rho": a / rho,
        "s_sobre_w": s / w,
        "s_sobre_a": s / a,
    }
    criterios = {
        clave: dentro(valor, limites[clave])
        for clave, valor in valores.items()
    }
    if tipo == "V-notch":
        criterios["angulo_flancos_2omega_grados"] = dentro(
            angulo,
            limites["angulo_flancos_2omega_grados"],
        )
        b = None
        criterios["b_mm"] = True
    else:
        if b_mm is None:
            b = None
            criterios["b_mm"] = False
        else:
            b = _validar_finito_A63(
                "b_mm", b_mm, minimo=0.0, estricto=True
            )
            criterios["b_mm"] = dentro(b, limites["b_mm"])
        criterios["angulo_flancos_2omega_grados"] = True
    incumplidos = [
        nombre for nombre, cumple in criterios.items() if not cumple
    ]
    return {
        "tipo_entalla": tipo,
        "angulo_flancos_2omega_grados": angulo,
        "b_mm": b,
        **valores,
        "criterios": criterios,
        "criterios_incumplidos": incumplidos,
        "cumple_limites_tabla_A_10": not incumplidos,
        "limites_aplicados": limites,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.5.5.5 / Tabla A.10"
        ),
    }


def obtener_angulos_limite_tabla_A_8(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
) -> dict:
    """Obtiene el ángulo exacto o los dos límites de A.8.

    A.6.3.5.5.6 exige interpolar los resultados de ``K_I`` y ``v_T``,
    no los coeficientes de la Tabla A.8.
    """
    tipo = _normalizar_tipo_entalla_tabla_A_8(tipo_entalla)
    angulo = _validar_finito_A63(
        "angulo_flancos_2omega_grados",
        angulo_flancos_2omega_grados,
        minimo=0.0,
    )
    disponibles = sorted(TABLA_A_8[tipo])
    coincidencia = next(
        (
            valor
            for valor in disponibles
            if math.isclose(angulo, valor, abs_tol=1.0e-12)
        ),
        None,
    )
    if coincidencia is not None:
        return {
            "tipo_entalla": tipo,
            "angulo_solicitado_grados": angulo,
            "angulo_inferior_grados": coincidencia,
            "angulo_superior_grados": coincidencia,
            "fraccion_interpolacion": 0.0,
            "requiere_interpolar_resultados": False,
            "referencia_normativa": (
                "CSA N285.8-15 Tabla A.8"
            ),
        }
    if tipo != "V-notch":
        raise ValueError(
            "Los BPF sólo disponen de 2omega=90 grados en A.8."
        )
    if not disponibles[0] < angulo < disponibles[-1]:
        raise ValueError(
            "El ángulo V-notch está fuera del intervalo de A.8."
        )
    inferior, superior = next(
        (a, b)
        for a, b in zip(disponibles, disponibles[1:])
        if a < angulo < b
    )
    return {
        "tipo_entalla": tipo,
        "angulo_solicitado_grados": angulo,
        "angulo_inferior_grados": inferior,
        "angulo_superior_grados": superior,
        "fraccion_interpolacion": (
            (angulo - inferior) / (superior - inferior)
        ),
        "requiere_interpolar_resultados": True,
        "coeficientes_A_8_interpolados": False,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.5.5.6"
        ),
    }


def preparar_coeficientes_tablas_A_6_A_7(
    *,
    tipo_falla: str,
    angulo_flancos_2omega_grados: float,
) -> dict:
    """Agrupa en una sola estructura todos los coeficientes A.6/A.7."""
    tabla_A6 = obtener_coeficientes_tabla_A_6(tipo_falla)
    tabla_A7 = obtener_factores_angulo_tabla_A_7(
        tipo_falla=tipo_falla,
        angulo_flancos_2omega_grados=angulo_flancos_2omega_grados,
    )
    return {
        **tabla_A6,
        "angulo_flancos_2omega_grados": (
            tabla_A7["angulo_flancos_2omega_grados"]
        ),
        "f_kj": tabla_A7["f_kj"],
        "f_vj": tabla_A7["f_vj"],
        "factores_A_7_interpolados": tabla_A7["interpolado"],
        "detalle_tabla_A_7": tabla_A7,
        "referencia_normativa": "CSA N285.8-15 Tablas A.6 y A.7",
    }


def validar_periodo_e_historial_A_6_3_1_1_2_1_3(
    tiempo_formacion: float,
    fin_evaluacion: float,
    historial_transitorios: Iterable[Mapping[str, object]],
    *,
    exigir_cobertura: bool = True,
) -> dict:
    """Valida el período y la cobertura del historial operativo.

    Cada transitorio debe contener ``inicio`` y ``fin`` en la misma unidad
    que ``tiempo_formacion`` y ``fin_evaluacion``.
    """
    inicio_eval = _validar_finito_A63(
        "tiempo_formacion", tiempo_formacion
    )
    fin_eval = _validar_finito_A63("fin_evaluacion", fin_evaluacion)
    if fin_eval < inicio_eval:
        raise ValueError(
            "fin_evaluacion no puede ser anterior a tiempo_formacion."
        )

    intervalos = []
    for indice, transitorio in enumerate(historial_transitorios, start=1):
        if "inicio" not in transitorio or "fin" not in transitorio:
            raise KeyError(
                f"El transitorio {indice} debe contener 'inicio' y 'fin'."
            )
        inicio = _validar_finito_A63(
            f"transitorio_{indice}.inicio", transitorio["inicio"]
        )
        fin = _validar_finito_A63(
            f"transitorio_{indice}.fin", transitorio["fin"]
        )
        if fin < inicio:
            raise ValueError(
                f"El transitorio {indice} termina antes de comenzar."
            )
        intervalos.append(
            {
                "nombre": str(
                    transitorio.get("nombre", f"transitorio_{indice}")
                ),
                "inicio": inicio,
                "fin": fin,
            }
        )
    if not intervalos:
        raise ValueError("Debe proporcionarse al menos un transitorio.")

    inicio_historial = min(item["inicio"] for item in intervalos)
    fin_historial = max(item["fin"] for item in intervalos)
    cubre_inicio = inicio_historial <= inicio_eval
    cubre_fin = fin_historial >= fin_eval
    cubre_periodo = cubre_inicio and cubre_fin
    if exigir_cobertura and not cubre_periodo:
        raise ValueError(
            "El historial no cubre desde la formación de la falla hasta "
            "el fin del período de evaluación."
        )
    return {
        "tiempo_formacion": inicio_eval,
        "fin_evaluacion": fin_eval,
        "duracion_evaluada": fin_eval - inicio_eval,
        "historial": intervalos,
        "inicio_historial": inicio_historial,
        "fin_historial": fin_historial,
        "cubre_inicio": cubre_inicio,
        "cubre_fin": cubre_fin,
        "historial_cubre_periodo": cubre_periodo,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.1.1.2 y A.6.3.1.1.3"
        ),
    }


def evaluar_condicion_caliente_sostenida_A_6_3_1_1_5(
    *,
    duracion_h: float,
    duracion_minima_justificada_h: float,
    temperatura_mantenida_cerca_maxima: bool,
) -> dict:
    """Clasifica una condición caliente sostenida sin inventar tolerancias.

    La norma requiere justificar tanto el número mínimo de horas como qué
    se considera una temperatura cercana a la máxima del ciclo.
    """
    duracion = _validar_finito_A63("duracion_h", duracion_h, minimo=0.0)
    minima = _validar_finito_A63(
        "duracion_minima_justificada_h",
        duracion_minima_justificada_h,
        minimo=0.0,
        estricto=True,
    )
    if not isinstance(temperatura_mantenida_cerca_maxima, bool):
        raise TypeError(
            "temperatura_mantenida_cerca_maxima debe ser bool."
        )
    cumple_duracion = duracion >= minima
    return {
        "duracion_h": duracion,
        "duracion_minima_justificada_h": minima,
        "cumple_duracion": cumple_duracion,
        "temperatura_mantenida_cerca_maxima": (
            temperatura_mantenida_cerca_maxima
        ),
        "es_condicion_caliente_sostenida": (
            cumple_duracion and temperatura_mantenida_cerca_maxima
        ),
        "requiere_justificacion_clasificacion": True,
        "referencia_normativa": "CSA N285.8-15 A.6.3.1.1.5",
    }


def seleccionar_ruta_maxima_presion_A_6_3_1_2(
    *,
    hydride_ratcheting: bool,
) -> dict:
    """Selecciona la ruta de Nivel A a máxima presión — A.6.3.1.2."""
    if not isinstance(hydride_ratcheting, bool):
        raise TypeError("hydride_ratcheting debe ser bool.")
    if hydride_ratcheting:
        return {
            "hydride_ratcheting": True,
            "calcular_p_p": False,
            "calcular_p_d": False,
            "presion_para_evaluacion": (
                "presion_normal_de_operacion_nivel_A"
            ),
            "evaluacion_requerida": (
                "tension_pico_A_6_3_4_o_zona_proceso_A_6_3_5"
            ),
            "requiere_sobrecarga_region_hidrurada_nivel_A": False,
            "referencia_normativa": "CSA N285.8-15 A.6.3.1.2(a),(c)",
        }
    return {
        "hydride_ratcheting": False,
        "calcular_p_p": True,
        "calcular_p_d": True,
        "presion_para_evaluacion": "maxima_presion_p_d",
        "evaluacion_requerida": (
            "tension_pico_A_6_3_4_o_zona_proceso_A_6_3_5"
        ),
        "requiere_sobrecarga_region_hidrurada_nivel_A": False,
        "referencia_normativa": "CSA N285.8-15 A.6.3.1.2(b),(c)",
    }


def seleccionar_ruta_precipitacion_cooldown_A_6_3_1_3(
    *,
    hydride_ratcheting: bool,
    p_d_MPa: float | None = None,
    p_p_MPa: float | None = None,
) -> dict:
    """Selecciona la ruta en la presión de precipitación del cooldown."""
    if not isinstance(hydride_ratcheting, bool):
        raise TypeError("hydride_ratcheting debe ser bool.")
    if hydride_ratcheting:
        return {
            "hydride_ratcheting": True,
            "calcular_p_d": False,
            "calcular_p_p": True,
            "requiere_sobrecarga_region_hidrurada_nivel_A": True,
            "presion_sobrecarga": "presion_normal_de_operacion_nivel_A",
            "referencia_normativa": "CSA N285.8-15 A.6.3.1.3(c)",
        }

    if p_d_MPa is None or p_p_MPa is None:
        raise ValueError(
            "Para condiciones no-ratcheting deben proporcionarse p_d_MPa "
            "y p_p_MPa."
        )
    p_d = _validar_finito_A63("p_d_MPa", p_d_MPa, minimo=0.0)
    p_p = _validar_finito_A63("p_p_MPa", p_p_MPa, minimo=0.0)
    requiere_sobrecarga = p_d > p_p
    return {
        "hydride_ratcheting": False,
        "p_d_MPa": p_d,
        "p_p_MPa": p_p,
        "calcular_p_d": True,
        "calcular_p_p": True,
        "p_d_excede_p_p": requiere_sobrecarga,
        "requiere_sobrecarga_region_hidrurada_nivel_A": requiere_sobrecarga,
        # A.6.3.1.3(d)(iii), p. 116. La sobrecarga se evalúa en la disolución.
        "presion_sobrecarga_MPa": p_d if requiere_sobrecarga else None,
        "referencia_normativa": "CSA N285.8-15 A.6.3.1.3(d)",
    }


def calcular_sigma_p_KI_A_6_14(
    *,
    sigma_n_MPa: float,
    K_I_MPa_sqrt_m: float,
    rho_mm: float,
) -> dict:
    """Calcula ``sigma_p`` mediante el factor de intensidad — A.6-14."""
    sigma_n = _validar_finito_A63("sigma_n_MPa", sigma_n_MPa)
    K_I = _validar_finito_A63(
        "K_I_MPa_sqrt_m", K_I_MPa_sqrt_m, minimo=0.0
    )
    rho = _validar_finito_A63(
        "rho_mm", rho_mm, minimo=0.0, estricto=True
    )
    rho_m = rho / 1000.0
    termino_KI = (2.0 / math.sqrt(math.pi)) * K_I / math.sqrt(rho_m)
    return {
        "sigma_n_MPa": sigma_n,
        "K_I_MPa_sqrt_m": K_I,
        "rho_mm": rho,
        "termino_KI_MPa": termino_KI,
        "sigma_p_MPa": sigma_n + termino_KI,
        "correccion_zona_plastica": False,
        "referencia_normativa": "CSA N285.8-15 A.6-14",
    }


def calcular_sigma_p_kt_A_6_15(
    *,
    sigma_n_MPa: float,
    k_t: float,
) -> dict:
    """Calcula ``sigma_p = k_t·sigma_n`` — A.6-15."""
    sigma_n = _validar_finito_A63("sigma_n_MPa", sigma_n_MPa)
    k_t = _validar_finito_A63("k_t", k_t, minimo=1.0)
    return {
        "sigma_n_MPa": sigma_n,
        "k_t": k_t,
        "sigma_p_MPa": k_t * sigma_n,
        "referencia_normativa": "CSA N285.8-15 A.6-15",
    }


def calcular_sigma_n_2D_A_6_16(
    *,
    sigma_n_MPa: float,
    k_t_3D: float,
    k_t_2D: float,
) -> dict:
    """Calcula la tensión nominal efectiva bidimensional — A.6-16."""
    sigma_n = _validar_finito_A63("sigma_n_MPa", sigma_n_MPa)
    k_3D = _validar_finito_A63(
        "k_t_3D", k_t_3D, minimo=0.0, estricto=True
    )
    k_2D = _validar_finito_A63(
        "k_t_2D", k_t_2D, minimo=0.0, estricto=True
    )
    return {
        "sigma_n_MPa": sigma_n,
        "k_t_3D": k_3D,
        "k_t_2D": k_2D,
        "sigma_n_2D_MPa": (k_3D / k_2D) * sigma_n,
        "referencia_normativa": "CSA N285.8-15 A.6-16",
    }


def calcular_H_eq_A_6_17(
    *,
    H_i_ppm: float,
    D_ppm: float,
) -> dict:
    """Calcula ``H_eq = H_i + D/2`` — A.6-17."""
    H_i = _validar_finito_A63("H_i_ppm", H_i_ppm, minimo=0.0)
    D = _validar_finito_A63("D_ppm", D_ppm, minimo=0.0)
    return {
        "H_i_ppm": H_i,
        "D_ppm": D,
        "H_eq_ppm": H_i + D / 2.0,
        "referencia_normativa": "CSA N285.8-15 A.6-17",
    }


def calcular_sigma_hyd1_A_6_18(
    *,
    sigma_h_MPa: float,
    sigma_a_MPa: float,
    en_region_rolled_joint: bool = False,
) -> dict:
    """Calcula la tensión hidrostática remota — A.6-18."""
    if not isinstance(en_region_rolled_joint, bool):
        raise TypeError("en_region_rolled_joint debe ser bool.")
    sigma_h = _validar_finito_A63("sigma_h_MPa", sigma_h_MPa)
    sigma_a = _validar_finito_A63("sigma_a_MPa", sigma_a_MPa)
    sigma_hyd1 = 0.0 if en_region_rolled_joint else (sigma_h + sigma_a) / 3.0
    return {
        "sigma_h_MPa": sigma_h,
        "sigma_a_MPa": sigma_a,
        "en_region_rolled_joint": en_region_rolled_joint,
        "sigma_hyd1_MPa": sigma_hyd1,
        "referencia_normativa": "CSA N285.8-15 A.6-18",
    }


def calcular_sigma_hyd2_A_6_19(
    *,
    sigma_p_MPa: float,
    nu: float,
) -> dict:
    """Calcula la tensión hidrostática en la punta — A.6-19."""
    sigma_p = _validar_finito_A63("sigma_p_MPa", sigma_p_MPa)
    nu = _validar_finito_A63("nu", nu)
    if not (-1.0 < nu < 0.5):
        raise ValueError("nu debe satisfacer -1 < nu < 0.5.")
    return {
        "sigma_p_MPa": sigma_p,
        "nu": nu,
        "sigma_hyd2_MPa": ((1.0 + nu) * sigma_p) / 3.0,
        "referencia_normativa": "CSA N285.8-15 A.6-19",
    }


def calcular_TSSD_A_6_20(
    *,
    T_C: float,
    C_D_ppm: float = C_D_TSSD_PPM,
    Q_D_J_mol: float = Q_D_TSSD_J_MOL,
    R_J_mol_K: float = R_GASES_J_MOL_K,
) -> dict:
    """Calcula ``TSSD(T) = C_D·exp[-Q_D/(R·T)]`` — A.6-20."""
    T_C = _validar_finito_A63("T_C", T_C)
    T_K = T_C + 273.15
    if T_K <= 0.0:
        raise ValueError("La temperatura absoluta debe ser positiva.")
    C_D = _validar_finito_A63(
        "C_D_ppm", C_D_ppm, minimo=0.0, estricto=True
    )
    Q_D = _validar_finito_A63(
        "Q_D_J_mol", Q_D_J_mol, minimo=0.0, estricto=True
    )
    R = _validar_finito_A63(
        "R_J_mol_K", R_J_mol_K, minimo=0.0, estricto=True
    )
    return {
        "T_C": T_C,
        "T_K": T_K,
        "C_D_ppm": C_D,
        "Q_D_J_mol": Q_D,
        "R_J_mol_K": R,
        "TSSD_ppm": C_D * math.exp(-Q_D / (R * T_K)),
        "referencia_normativa": "CSA N285.8-15 A.6-20",
    }


def calcular_H_th_A_6_21(
    *,
    T_op_C: float,
    sigma_hyd1_MPa: float,
    sigma_hyd2_MPa: float,
    C_D_ppm: float = C_D_TSSD_PPM,
    Q_D_J_mol: float = Q_D_TSSD_J_MOL,
    V_H_m3_mol: float = V_H_M3_MOL,
    R_J_mol_K: float = R_GASES_J_MOL_K,
) -> dict:
    """Calcula el umbral de H equivalente ``H_th`` — A.6-21."""
    tssd = calcular_TSSD_A_6_20(
        T_C=T_op_C,
        C_D_ppm=C_D_ppm,
        Q_D_J_mol=Q_D_J_mol,
        R_J_mol_K=R_J_mol_K,
    )
    sigma_hyd1 = _validar_finito_A63(
        "sigma_hyd1_MPa", sigma_hyd1_MPa
    )
    sigma_hyd2 = _validar_finito_A63(
        "sigma_hyd2_MPa", sigma_hyd2_MPa
    )
    V_H = _validar_finito_A63(
        "V_H_m3_mol", V_H_m3_mol, minimo=0.0, estricto=True
    )
    delta_sigma_Pa = (sigma_hyd2 - sigma_hyd1) * 1.0e6
    exponente = -V_H * delta_sigma_Pa / (
        tssd["R_J_mol_K"] * tssd["T_K"]
    )
    return {
        **tssd,
        "sigma_hyd1_MPa": sigma_hyd1,
        "sigma_hyd2_MPa": sigma_hyd2,
        "delta_sigma_hyd_MPa": sigma_hyd2 - sigma_hyd1,
        "V_H_m3_mol": V_H,
        "exponente_tension": exponente,
        "H_th_ppm": tssd["TSSD_ppm"] * math.exp(exponente),
        "referencia_normativa": "CSA N285.8-15 A.6-21",
    }


def evaluar_hidruro_caliente_sostenido_A_6_3_3_2(
    *,
    H_i_ppm: float,
    D_ppm: float,
    T_op_C: float,
    sigma_h_MPa: float,
    sigma_a_MPa: float,
    sigma_p_MPa: float,
    nu: float,
    en_region_rolled_joint: bool = False,
    C_D_ppm: float = C_D_TSSD_PPM,
    Q_D_J_mol: float = Q_D_TSSD_J_MOL,
) -> dict:
    """Integra A.6-17 a A.6-21 y determina hydride ratcheting."""
    H_eq = calcular_H_eq_A_6_17(H_i_ppm=H_i_ppm, D_ppm=D_ppm)
    hyd1 = calcular_sigma_hyd1_A_6_18(
        sigma_h_MPa=sigma_h_MPa,
        sigma_a_MPa=sigma_a_MPa,
        en_region_rolled_joint=en_region_rolled_joint,
    )
    hyd2 = calcular_sigma_hyd2_A_6_19(
        sigma_p_MPa=sigma_p_MPa,
        nu=nu,
    )
    umbral = calcular_H_th_A_6_21(
        T_op_C=T_op_C,
        sigma_hyd1_MPa=hyd1["sigma_hyd1_MPa"],
        sigma_hyd2_MPa=hyd2["sigma_hyd2_MPa"],
        C_D_ppm=C_D_ppm,
        Q_D_J_mol=Q_D_J_mol,
    )
    excede = H_eq["H_eq_ppm"] > umbral["H_th_ppm"]
    return {
        "H_eq": H_eq,
        "sigma_hyd1": hyd1,
        "sigma_hyd2": hyd2,
        "umbral": umbral,
        "H_eq_excede_H_th": excede,
        "se_predice_hidruro_en_punta": excede,
        "se_asume_flaw_tip_hydride_ratcheting": excede,
        "procedimiento_alternativo_permitido_si_justificado": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.3.2.1 a A.6.3.3.2.3"
        ),
    }


def calcular_H_f_cooldown_A_6_22(
    *,
    H_eq_ppm: float,
    T_max_C: float,
    C_D_ppm: float = C_D_TSSD_PPM,
    Q_D_J_mol: float = Q_D_TSSD_J_MOL,
) -> dict:
    """Calcula ``H_f = min(H_eq, TSSD(T_max))`` — A.6-22."""
    H_eq = _validar_finito_A63("H_eq_ppm", H_eq_ppm, minimo=0.0)
    tssd_max = calcular_TSSD_A_6_20(
        T_C=T_max_C,
        C_D_ppm=C_D_ppm,
        Q_D_J_mol=Q_D_J_mol,
    )
    return {
        "H_eq_ppm": H_eq,
        "T_max_C": float(T_max_C),
        "TSSD_T_max_ppm": tssd_max["TSSD_ppm"],
        "H_f_ppm": min(H_eq, tssd_max["TSSD_ppm"]),
        "limitado_por_TSSD_T_max": H_eq > tssd_max["TSSD_ppm"],
        "referencia_normativa": "CSA N285.8-15 A.6-22",
    }


def calcular_H_tip_A_6_23(
    *,
    H_f_ppm: float,
    T_C: float,
    sigma_hyd1_MPa: float,
    sigma_hyd2_MPa: float,
    V_H_m3_mol: float = V_H_M3_MOL,
    R_J_mol_K: float = R_GASES_J_MOL_K,
) -> dict:
    """Calcula la concentración de equilibrio en la punta — A.6-23."""
    H_f = _validar_finito_A63(
        "H_f_ppm", H_f_ppm, minimo=0.0, estricto=True
    )
    T_C = _validar_finito_A63("T_C", T_C)
    T_K = T_C + 273.15
    if T_K <= 0.0:
        raise ValueError("La temperatura absoluta debe ser positiva.")
    sigma_hyd1 = _validar_finito_A63(
        "sigma_hyd1_MPa", sigma_hyd1_MPa
    )
    sigma_hyd2 = _validar_finito_A63(
        "sigma_hyd2_MPa", sigma_hyd2_MPa
    )
    V_H = _validar_finito_A63(
        "V_H_m3_mol", V_H_m3_mol, minimo=0.0, estricto=True
    )
    R = _validar_finito_A63(
        "R_J_mol_K", R_J_mol_K, minimo=0.0, estricto=True
    )
    delta_sigma_Pa = (sigma_hyd2 - sigma_hyd1) * 1.0e6
    exponente = V_H * delta_sigma_Pa / (R * T_K)
    return {
        "H_f_ppm": H_f,
        "T_C": T_C,
        "T_K": T_K,
        "sigma_hyd1_MPa": sigma_hyd1,
        "sigma_hyd2_MPa": sigma_hyd2,
        "delta_sigma_hyd_MPa": sigma_hyd2 - sigma_hyd1,
        "V_H_m3_mol": V_H,
        "R_J_mol_K": R,
        "exponente_tension": exponente,
        "H_tip_ppm": H_f * math.exp(exponente),
        "referencia_normativa": "CSA N285.8-15 A.6-23",
    }


def calcular_TSSP_A_6_24(
    *,
    T_C: float,
    C_p_ppm: float,
    Q_p_J_mol: float,
    R_J_mol_K: float = R_GASES_J_MOL_K,
) -> dict:
    """Calcula ``TSSP(T) = C_p·exp[-Q_p/(R·T)]`` — A.6-24."""
    T_C = _validar_finito_A63("T_C", T_C)
    T_K = T_C + 273.15
    if T_K <= 0.0:
        raise ValueError("La temperatura absoluta debe ser positiva.")
    C_p = _validar_finito_A63(
        "C_p_ppm", C_p_ppm, minimo=0.0, estricto=True
    )
    Q_p = _validar_finito_A63(
        "Q_p_J_mol", Q_p_J_mol, minimo=0.0, estricto=True
    )
    R = _validar_finito_A63(
        "R_J_mol_K", R_J_mol_K, minimo=0.0, estricto=True
    )
    return {
        "T_C": T_C,
        "T_K": T_K,
        "C_p_ppm": C_p,
        "Q_p_J_mol": Q_p,
        "R_J_mol_K": R,
        "TSSP_ppm": C_p * math.exp(-Q_p / (R * T_K)),
        "referencia_normativa": "CSA N285.8-15 A.6-24",
    }


def calcular_T_p_A_6_25(
    *,
    H_f_ppm: float,
    sigma_hyd1_MPa: float,
    sigma_hyd2_MPa: float,
    C_p_ppm: float,
    Q_p_J_mol: float,
    V_H_m3_mol: float = V_H_M3_MOL,
    R_J_mol_K: float = R_GASES_J_MOL_K,
) -> dict:
    """Calcula la temperatura de precipitación ``T_p`` — A.6-25."""
    H_f = _validar_finito_A63(
        "H_f_ppm", H_f_ppm, minimo=0.0, estricto=True
    )
    sigma_hyd1 = _validar_finito_A63(
        "sigma_hyd1_MPa", sigma_hyd1_MPa
    )
    sigma_hyd2 = _validar_finito_A63(
        "sigma_hyd2_MPa", sigma_hyd2_MPa
    )
    C_p = _validar_finito_A63(
        "C_p_ppm", C_p_ppm, minimo=0.0, estricto=True
    )
    Q_p = _validar_finito_A63(
        "Q_p_J_mol", Q_p_J_mol, minimo=0.0, estricto=True
    )
    V_H = _validar_finito_A63(
        "V_H_m3_mol", V_H_m3_mol, minimo=0.0, estricto=True
    )
    R = _validar_finito_A63(
        "R_J_mol_K", R_J_mol_K, minimo=0.0, estricto=True
    )
    logaritmo = math.log(C_p / H_f)
    if logaritmo <= 0.0:
        raise ValueError("A.6-25 requiere ln(C_p/H_f) > 0.")
    delta_sigma_Pa = (sigma_hyd2 - sigma_hyd1) * 1.0e6
    T_p_K = (V_H * delta_sigma_Pa + Q_p) / (R * logaritmo)
    if T_p_K <= 0.0:
        raise ValueError("La temperatura T_p calculada no es positiva.")
    return {
        "H_f_ppm": H_f,
        "sigma_hyd1_MPa": sigma_hyd1,
        "sigma_hyd2_MPa": sigma_hyd2,
        "C_p_ppm": C_p,
        "Q_p_J_mol": Q_p,
        "V_H_m3_mol": V_H,
        "R_J_mol_K": R,
        "log_C_p_sobre_H_f": logaritmo,
        "T_p_K": T_p_K,
        "T_p_C": T_p_K - 273.15,
        "referencia_normativa": "CSA N285.8-15 A.6-25",
    }


def evaluar_precipitacion_cooldown_A_6_3_3_3_2(
    *,
    H_eq_ppm: float,
    T_max_C: float,
    T_C: float,
    sigma_hyd1_MPa: float,
    sigma_hyd2_MPa: float,
    C_p_ppm: float,
    Q_p_J_mol: float,
    C_D_ppm: float = C_D_TSSD_PPM,
    Q_D_J_mol: float = Q_D_TSSD_J_MOL,
) -> dict:
    """Integra A.6-22 a A.6-25 para un punto del cooldown."""
    H_f = calcular_H_f_cooldown_A_6_22(
        H_eq_ppm=H_eq_ppm,
        T_max_C=T_max_C,
        C_D_ppm=C_D_ppm,
        Q_D_J_mol=Q_D_J_mol,
    )
    H_tip = calcular_H_tip_A_6_23(
        H_f_ppm=H_f["H_f_ppm"],
        T_C=T_C,
        sigma_hyd1_MPa=sigma_hyd1_MPa,
        sigma_hyd2_MPa=sigma_hyd2_MPa,
    )
    tssp = calcular_TSSP_A_6_24(
        T_C=T_C,
        C_p_ppm=C_p_ppm,
        Q_p_J_mol=Q_p_J_mol,
    )
    T_p = calcular_T_p_A_6_25(
        H_f_ppm=H_f["H_f_ppm"],
        sigma_hyd1_MPa=sigma_hyd1_MPa,
        sigma_hyd2_MPa=sigma_hyd2_MPa,
        C_p_ppm=C_p_ppm,
        Q_p_J_mol=Q_p_J_mol,
    )
    por_concentracion = H_tip["H_tip_ppm"] > tssp["TSSP_ppm"]
    por_temperatura = H_tip["T_K"] <= T_p["T_p_K"]
    return {
        "H_f": H_f,
        "H_tip": H_tip,
        "TSSP": tssp,
        "T_p": T_p,
        "H_tip_excede_TSSP": por_concentracion,
        "T_menor_o_igual_T_p": por_temperatura,
        "se_predice_precipitacion_hidruro_punta": por_temperatura,
        "criterios_equivalentes_fuera_de_igualdad": (
            por_concentracion == por_temperatura
        ),
        "procedimiento_alternativo_permitido_si_justificado": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.3.3.1 a A.6.3.3.3.3"
        ),
    }


def calcular_H_f_heatup_A_6_26(
    *,
    H_eq_ppm: float,
    T_C: float,
    C_D_ppm: float = C_D_TSSD_PPM,
    Q_D_J_mol: float = Q_D_TSSD_J_MOL,
) -> dict:
    """Calcula ``H_f = min(H_eq, TSSD(T))`` — A.6-26."""
    H_eq = _validar_finito_A63("H_eq_ppm", H_eq_ppm, minimo=0.0)
    tssd = calcular_TSSD_A_6_20(
        T_C=T_C,
        C_D_ppm=C_D_ppm,
        Q_D_J_mol=Q_D_J_mol,
    )
    return {
        "H_eq_ppm": H_eq,
        "T_C": float(T_C),
        "TSSD_ppm": tssd["TSSD_ppm"],
        "H_f_ppm": min(H_eq, tssd["TSSD_ppm"]),
        "limitado_por_TSSD": H_eq > tssd["TSSD_ppm"],
        "referencia_normativa": "CSA N285.8-15 A.6-26",
    }


def calcular_T_d_A_6_27(
    *,
    H_eq_ppm: float,
    sigma_hyd1_MPa: float,
    sigma_hyd2_MPa: float,
    C_D_ppm: float = C_D_TSSD_PPM,
    Q_D_J_mol: float = Q_D_TSSD_J_MOL,
    V_H_m3_mol: float = V_H_M3_MOL,
    R_J_mol_K: float = R_GASES_J_MOL_K,
) -> dict:
    """Calcula la temperatura de disolución completa ``T_d`` — A.6-27."""
    H_eq = _validar_finito_A63(
        "H_eq_ppm", H_eq_ppm, minimo=0.0, estricto=True
    )
    sigma_hyd1 = _validar_finito_A63(
        "sigma_hyd1_MPa", sigma_hyd1_MPa
    )
    sigma_hyd2 = _validar_finito_A63(
        "sigma_hyd2_MPa", sigma_hyd2_MPa
    )
    C_D = _validar_finito_A63(
        "C_D_ppm", C_D_ppm, minimo=0.0, estricto=True
    )
    Q_D = _validar_finito_A63(
        "Q_D_J_mol", Q_D_J_mol, minimo=0.0, estricto=True
    )
    V_H = _validar_finito_A63(
        "V_H_m3_mol", V_H_m3_mol, minimo=0.0, estricto=True
    )
    R = _validar_finito_A63(
        "R_J_mol_K", R_J_mol_K, minimo=0.0, estricto=True
    )
    logaritmo = math.log(C_D / H_eq)
    if logaritmo <= 0.0:
        raise ValueError("A.6-27 requiere ln(C_D/H_eq) > 0.")
    delta_sigma_Pa = (sigma_hyd2 - sigma_hyd1) * 1.0e6
    T_d_K = (V_H * delta_sigma_Pa + Q_D) / (R * logaritmo)
    if T_d_K <= 0.0:
        raise ValueError("La temperatura T_d calculada no es positiva.")
    return {
        "H_eq_ppm": H_eq,
        "sigma_hyd1_MPa": sigma_hyd1,
        "sigma_hyd2_MPa": sigma_hyd2,
        "C_D_ppm": C_D,
        "Q_D_J_mol": Q_D,
        "V_H_m3_mol": V_H,
        "R_J_mol_K": R,
        "log_C_D_sobre_H_eq": logaritmo,
        "T_d_K": T_d_K,
        "T_d_C": T_d_K - 273.15,
        "referencia_normativa": "CSA N285.8-15 A.6-27",
    }


def evaluar_disolucion_heatup_A_6_3_3_4_2(
    *,
    H_eq_ppm: float,
    T_C: float,
    sigma_hyd1_MPa: float,
    sigma_hyd2_MPa: float,
    C_D_ppm: float = C_D_TSSD_PPM,
    Q_D_J_mol: float = Q_D_TSSD_J_MOL,
) -> dict:
    """Integra A.6-23, A.6-26 y A.6-27 durante el heat-up."""
    H_f = calcular_H_f_heatup_A_6_26(
        H_eq_ppm=H_eq_ppm,
        T_C=T_C,
        C_D_ppm=C_D_ppm,
        Q_D_J_mol=Q_D_J_mol,
    )
    H_tip = calcular_H_tip_A_6_23(
        H_f_ppm=H_f["H_f_ppm"],
        T_C=T_C,
        sigma_hyd1_MPa=sigma_hyd1_MPa,
        sigma_hyd2_MPa=sigma_hyd2_MPa,
    )
    tssd = calcular_TSSD_A_6_20(
        T_C=T_C,
        C_D_ppm=C_D_ppm,
        Q_D_J_mol=Q_D_J_mol,
    )
    T_d = calcular_T_d_A_6_27(
        H_eq_ppm=H_eq_ppm,
        sigma_hyd1_MPa=sigma_hyd1_MPa,
        sigma_hyd2_MPa=sigma_hyd2_MPa,
        C_D_ppm=C_D_ppm,
        Q_D_J_mol=Q_D_J_mol,
    )
    por_concentracion = H_tip["H_tip_ppm"] <= tssd["TSSD_ppm"]
    por_temperatura = H_tip["T_K"] >= T_d["T_d_K"]
    return {
        "H_f": H_f,
        "H_tip": H_tip,
        "TSSD": tssd,
        "T_d": T_d,
        "H_tip_menor_o_igual_TSSD": por_concentracion,
        "T_mayor_o_igual_T_d": por_temperatura,
        "hidruro_punta_completamente_disuelto": por_temperatura,
        "criterios_equivalentes": por_concentracion == por_temperatura,
        "procedimiento_alternativo_permitido_si_justificado": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.3.4.1 a A.6.3.3.4.3"
        ),
    }


def caracterizar_geometria_umbral_A_6_3_4(
    *,
    tipo_falla: str,
    opcion_debris: str | None = None,
) -> dict:
    """Reporta la idealización geométrica requerida por A.6.3.4.2/4.3."""
    tipo = str(tipo_falla).strip().lower().replace("-", "_").replace(" ", "_")
    if tipo in {"bearing_pad", "bearing_pad_fretting", "bpf"}:
        return {
            "tipo_falla": "bearing_pad_fretting",
            "perfil": "U_entalladura",
            "radio_raiz_uniforme": True,
            "referencia_normativa": "CSA N285.8-15 A.6.3.4.2",
        }
    if tipo not in {"debris", "debris_fretting"}:
        raise ValueError(
            "tipo_falla debe ser bearing_pad_fretting o debris_fretting."
        )
    opcion = (
        "u_entalladura_2w"
        if opcion_debris is None
        else str(opcion_debris).strip().lower().replace("-", "_")
    )
    opciones = {
        "v_entalladura_2w": {
            "perfil": "V_entalladura",
            "angulo_incluido_grados": 90.0,
            "longitud_total": "2w",
            "radio_raiz_uniforme": True,
        },
        "u_entalladura_2rho": {
            "perfil": "U_entalladura",
            "flancos_paralelos": True,
            "ancho_falla": "2rho",
            "radio_raiz_uniforme": True,
        },
        "semi_eliptica": {
            "perfil": "semi_eliptico",
            "radio_raiz_uniforme": False,
        },
    }
    if opcion not in opciones:
        raise ValueError(
            "opcion_debris debe ser 'v_entalladura_2w', "
            "'u_entalladura_2rho' o 'semi_eliptica'."
        )
    return {
        "tipo_falla": "debris_fretting",
        "opcion": opcion,
        **opciones[opcion],
        "referencia_normativa": "CSA N285.8-15 A.6.3.4.3",
    }


def evaluar_criterio_tension_umbral_A_6_28_A_6_29(
    *,
    sigma_p_MPa: float,
    sigma_th_MPa: float,
    hydride_ratcheting: bool,
    F_NR_el: float = 1.2,
) -> dict:
    """Evalúa la prevención de DHC por tensión umbral."""
    sigma_p = _validar_finito_A63("sigma_p_MPa", sigma_p_MPa)
    sigma_th = _validar_finito_A63(
        "sigma_th_MPa", sigma_th_MPa, minimo=0.0, estricto=True
    )
    if not isinstance(hydride_ratcheting, bool):
        raise TypeError("hydride_ratcheting debe ser bool.")
    F_NR = _validar_finito_A63(
        "F_NR_el", F_NR_el, minimo=0.0, estricto=True
    )
    umbral = sigma_th if hydride_ratcheting else F_NR * sigma_th
    ecuacion = "A.6-28" if hydride_ratcheting else "A.6-29"
    return {
        "sigma_p_MPa": sigma_p,
        "sigma_th_MPa": sigma_th,
        "hydride_ratcheting": hydride_ratcheting,
        "F_NR_el": None if hydride_ratcheting else F_NR,
        "umbral_aplicable_MPa": umbral,
        "margen_MPa": umbral - sigma_p,
        "cumple_prevencion_iniciacion_DHC": sigma_p < umbral,
        "criterio_estricto": "sigma_p < umbral_aplicable",
        "sin_limite_numero_ciclos_heatup_cooldown": True,
        "referencia_normativa": f"CSA N285.8-15 {ecuacion}",
    }


def normalizar_aplicabilidad_zona_proceso_A_6_3_5_1(
    *,
    rho_um: float,
    angulo_orientacion_grados: float,
    hydride_ratcheting: bool,
    evaluacion_proyectada_radial_axial: bool = False,
    justificacion_F_NR: bool = False,
) -> dict:
    """Aplica las restricciones para fallas oblicuas de A.6.3.5.1(f)."""
    rho = _validar_finito_A63(
        "rho_um", rho_um, minimo=0.0, estricto=True
    )
    angulo = abs(
        _validar_finito_A63(
            "angulo_orientacion_grados", angulo_orientacion_grados
        )
    )
    if angulo > 90.0:
        raise ValueError(
            "angulo_orientacion_grados debe estar entre -90 y 90."
        )
    if not isinstance(hydride_ratcheting, bool):
        raise TypeError("hydride_ratcheting debe ser bool.")
    if not isinstance(evaluacion_proyectada_radial_axial, bool):
        raise TypeError("evaluacion_proyectada_radial_axial debe ser bool.")
    if not isinstance(justificacion_F_NR, bool):
        raise TypeError("justificacion_F_NR debe ser bool.")

    if evaluacion_proyectada_radial_axial:
        return {
            "rho_original_um": rho,
            "rho_efectivo_um": rho,
            "angulo_original_grados": angulo,
            "angulo_efectivo_grados": angulo,
            "evaluacion_proyectada_radial_axial": True,
            "restricciones_radio_angulo_aplicables": False,
            "requiere_justificacion_F_NR": False,
            "evaluacion_permitida": True,
            "referencia_normativa": "CSA N285.8-15 A.6.3.5.1",
        }

    requiere_F_NR = not hydride_ratcheting
    return {
        "rho_original_um": rho,
        "rho_efectivo_um": min(rho, 30.0),
        "radio_asumido_30_um": rho > 30.0,
        "angulo_original_grados": angulo,
        "angulo_efectivo_grados": min(angulo, 45.0),
        "angulo_asumido_45_grados": angulo > 45.0,
        "evaluacion_proyectada_radial_axial": False,
        "restricciones_radio_angulo_aplicables": True,
        "requiere_justificacion_F_NR": requiere_F_NR,
        "justificacion_F_NR": justificacion_F_NR,
        "evaluacion_permitida": (
            not requiere_F_NR or justificacion_F_NR
        ),
        "referencia_normativa": "CSA N285.8-15 A.6.3.5.1(f)",
    }


def obtener_C_v_A_6_3_5_3_1(
    *,
    metodo_tensiones: str,
    C_v_justificado: float | None = None,
) -> dict:
    """Selecciona el factor de desplazamiento de zona de proceso ``C_v``."""
    metodo = (
        str(metodo_tensiones)
        .strip()
        .lower()
        .replace("-", "_")
        .replace(" ", "_")
    )
    if metodo in {"elastico_lineal", "lineal_elastico"}:
        C_v = 1.0
        origen = "A.6.3.5.3.1(j)(i)"
    elif metodo in {
        "cubica_con_plasticidad",
        "cubica_con_creep",
        "cubica_elastoplastica",
    }:
        C_v = 1.15
        origen = "A.6.3.5.3.1(j)(ii)"
    elif metodo in {"explicito_otro", "otro"}:
        if C_v_justificado is None:
            raise ValueError(
                "Para un análisis explícito alternativo debe indicarse "
                "C_v_justificado."
            )
        C_v = _validar_finito_A63(
            "C_v_justificado",
            C_v_justificado,
            minimo=1.0,
        )
        origen = "A.6.3.5.3.1(j)(iii)"
    else:
        raise ValueError(
            "metodo_tensiones no reconocido para seleccionar C_v."
        )
    return {
        "metodo_tensiones": metodo,
        "C_v": C_v,
        "requiere_justificacion": metodo in {"explicito_otro", "otro"},
        "referencia_normativa": f"CSA N285.8-15 {origen}",
    }


def calcular_x_N_A_6_31(
    *,
    w_mm: float,
    a_mm: float,
    sigma_b_MPa: float,
    sigma_m_MPa: float,
) -> dict:
    """Calcula la posición del eje neutro ``x_N`` — A.6-31."""
    w = _validar_finito_A63("w_mm", w_mm, minimo=0.0, estricto=True)
    a = _validar_finito_A63("a_mm", a_mm, minimo=0.0)
    if a >= w:
        raise ValueError("A.6-31 requiere a < w.")
    sigma_b = _validar_finito_A63("sigma_b_MPa", sigma_b_MPa)
    sigma_m = _validar_finito_A63("sigma_m_MPa", sigma_m_MPa)
    if math.isclose(sigma_m, 0.0, rel_tol=0.0, abs_tol=1e-15):
        raise ValueError("sigma_m_MPa no puede ser cero en A.6-31.")
    a_w = a / w
    denominador = sigma_b / sigma_m + 3.0 * a_w
    if math.isclose(denominador, 0.0, rel_tol=0.0, abs_tol=1e-15):
        raise ValueError("El denominador de A.6-31 no puede ser cero.")
    x_N = (w - a) / 2.0 * (1.0 + (1.0 - a_w) / denominador)
    if x_N <= 0.0:
        raise ValueError("A.6-31 produjo x_N no positivo.")
    return {
        "w_mm": w,
        "a_mm": a,
        "a_sobre_w": a_w,
        "sigma_b_MPa": sigma_b,
        "sigma_m_MPa": sigma_m,
        "x_N_mm": x_N,
        "referencia_normativa": "CSA N285.8-15 A.6-31",
    }


def calcular_sigma_G_A_6_30(
    x_mm: float | Iterable[float],
    *,
    sigma_p_MPa: float,
    rho_mm: float,
    x_N_mm: float,
    exigir_limite_3rho: bool = True,
) -> float | np.ndarray:
    """Calcula la distribución elástica genérica ``sigma_G(x)``."""
    sigma_p = _validar_finito_A63("sigma_p_MPa", sigma_p_MPa)
    rho = _validar_finito_A63(
        "rho_mm", rho_mm, minimo=0.0, estricto=True
    )
    x_N = _validar_finito_A63(
        "x_N_mm", x_N_mm, minimo=0.0, estricto=True
    )
    x = np.asarray(x_mm, dtype=float)
    if not np.isfinite(x).all() or np.any(x < 0.0):
        raise ValueError("x_mm debe contener distancias finitas no negativas.")
    if exigir_limite_3rho and np.any(x > 3.0 * rho):
        raise ValueError("La validez de A.6-30 está limitada a x <= 3rho.")
    z = x / rho
    perfil = (
        1.0
        - 2.330 * z
        + 2.590 * z**1.5
        - 0.907 * z**2
        + 0.037 * z**3
    )
    sigma = sigma_p * perfil * (1.0 - x / x_N)
    return float(sigma) if sigma.ndim == 0 else sigma


def calcular_v_c_A_6_32(
    *,
    K_IH_MPa_sqrt_m: float,
    E_MPa: float,
    nu: float,
    p_c_MPa: float,
) -> dict:
    """Calcula el desplazamiento crítico de zona de proceso — A.6-32."""
    K_IH = _validar_finito_A63(
        "K_IH_MPa_sqrt_m",
        K_IH_MPa_sqrt_m,
        minimo=0.0,
        estricto=True,
    )
    E = _validar_finito_A63("E_MPa", E_MPa, minimo=0.0, estricto=True)
    nu = _validar_finito_A63("nu", nu)
    if not (-1.0 < nu < 0.5):
        raise ValueError("nu debe satisfacer -1 < nu < 0.5.")
    p_c = _validar_finito_A63(
        "p_c_MPa", p_c_MPa, minimo=0.0, estricto=True
    )
    E_prima = E / (1.0 - nu**2)
    v_c_m = K_IH**2 / (E_prima * p_c)
    return {
        "K_IH_MPa_sqrt_m": K_IH,
        "E_MPa": E,
        "nu": nu,
        "E_prima_MPa": E_prima,
        "p_c_MPa": p_c,
        "v_c_m": v_c_m,
        "v_c_mm": 1000.0 * v_c_m,
        "referencia_normativa": "CSA N285.8-15 A.6-32",
    }


def evaluar_criterio_zona_proceso_A_6_33(
    *,
    v_T_m: float,
    v_c_m: float,
    C_v: float = 1.0,
) -> dict:
    """Evalúa ``C_v·v_T < v_c`` — A.6-33."""
    v_T = _validar_finito_A63("v_T_m", v_T_m, minimo=0.0)
    v_c = _validar_finito_A63(
        "v_c_m", v_c_m, minimo=0.0, estricto=True
    )
    C_v = _validar_finito_A63("C_v", C_v, minimo=1.0)
    demanda = C_v * v_T
    return {
        "v_T_m": v_T,
        "v_c_m": v_c,
        "C_v": C_v,
        "demanda_Cv_vT_m": demanda,
        "margen_m": v_c - demanda,
        "cumple_prevencion_iniciacion_DHC": demanda < v_c,
        "sin_limite_numero_ciclos_heatup_cooldown": True,
        "referencia_normativa": "CSA N285.8-15 A.6-33",
    }


def calcular_sigma_a_cubica_A_6_34(
    x: float | Iterable[float],
    *,
    A_0: float,
    A_1: float,
    A_2: float,
    A_3: float,
    x_0: float,
) -> float | np.ndarray:
    """Evalúa la representación cúbica de tensión — A.6-34."""
    x_0 = _validar_finito_A63("x_0", x_0, minimo=0.0, estricto=True)
    coeficientes = [
        _validar_finito_A63(nombre, valor)
        for nombre, valor in zip(
            ("A_0", "A_1", "A_2", "A_3"),
            (A_0, A_1, A_2, A_3),
        )
    ]
    valores_x = np.asarray(x, dtype=float)
    if not np.isfinite(valores_x).all():
        raise ValueError("x debe contener valores finitos.")
    y = valores_x / x_0
    sigma = (
        coeficientes[0]
        + coeficientes[1] * y
        + coeficientes[2] * y**2
        + coeficientes[3] * y**3
    )
    return float(sigma) if sigma.ndim == 0 else sigma


def calcular_H_1_H_2_H_3_A_6_40_A_6_42(
    *,
    rho_mm: float,
    x_0_mm: float,
    x_N_mm: float,
) -> dict:
    """Calcula los momentos analíticos H1, H2 y H3 de A.6-40–A.6-42."""
    rho = _validar_finito_A63(
        "rho_mm", rho_mm, minimo=0.0, estricto=True
    )
    x_0 = _validar_finito_A63(
        "x_0_mm", x_0_mm, minimo=0.0, estricto=True
    )
    x_N = _validar_finito_A63(
        "x_N_mm", x_N_mm, minimo=0.0, estricto=True
    )
    if x_0 > 3.0 * rho:
        raise ValueError(
            "La distribución A.6-30 usada en A.6-40–A.6-42 "
            "requiere x_0 <= 3rho."
        )
    r = x_0 / rho
    q = x_0 / x_N
    C1, C2, C3, C4 = 2.330, 2.590, 0.907, 0.037
    H1 = (
        1.0
        - 2.0 * q / 3.0
        - C1 * r * (2.0 / 3.0 - q / 2.0)
        + 4.0 * C2 * r**1.5 * (1.0 / 7.0 - q / 9.0)
        - C3 * r**2 * (1.0 / 2.0 - 2.0 * q / 5.0)
        + C4 * r**3 * (2.0 / 5.0 - q / 3.0)
    )
    H2 = (
        2.0 / 3.0
        - q / 2.0
        - C1 * r * (1.0 / 2.0 - 2.0 * q / 5.0)
        + 4.0 * C2 * r**1.5 * (1.0 / 9.0 - q / 11.0)
        - C3 * r**2 * (2.0 / 5.0 - q / 3.0)
        + C4 * r**3 * (1.0 / 3.0 - 2.0 * q / 7.0)
    )
    H3 = (
        1.0 / 2.0
        - 2.0 * q / 5.0
        - C1 * r * (2.0 / 5.0 - q / 3.0)
        + 4.0 * C2 * r**1.5 * (1.0 / 11.0 - q / 13.0)
        - C3 * r**2 * (1.0 / 3.0 - 2.0 * q / 7.0)
        + C4 * r**3 * (2.0 / 7.0 - q / 4.0)
    )
    return {
        "rho_mm": rho,
        "x_0_mm": x_0,
        "x_N_mm": x_N,
        "H_1": H1,
        "H_2": H2,
        "H_3": H3,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-40 a A.6-42"
        ),
    }


def calcular_coeficientes_cubicos_genericos_A_6_36_A_6_42(
    *,
    sigma_p_MPa: float,
    rho_mm: float,
    x_0_mm: float,
    x_N_mm: float,
) -> dict:
    """Obtiene A0–A3 para la distribución genérica A.6-30."""
    sigma_p = _validar_finito_A63("sigma_p_MPa", sigma_p_MPa)
    H = calcular_H_1_H_2_H_3_A_6_40_A_6_42(
        rho_mm=rho_mm,
        x_0_mm=x_0_mm,
        x_N_mm=x_N_mm,
    )
    H1, H2, H3 = H["H_1"], H["H_2"], H["H_3"]
    A0 = sigma_p
    A1 = 3150.0 * sigma_p * (
        -(1.0 - H1) / 21.0
        + (2.0 / 3.0 - H2) / 7.0
        - (1.0 / 2.0 - H3) / 10.0
    )
    A2 = 3150.0 * sigma_p * (
        (1.0 - H1) / 7.0
        - 16.0 * (2.0 / 3.0 - H2) / 35.0
        + (1.0 / 2.0 - H3) / 3.0
    )
    A3 = 3150.0 * sigma_p * (
        -(1.0 - H1) / 10.0
        + (2.0 / 3.0 - H2) / 3.0
        - (1.0 / 2.0 - H3) / 4.0
    )
    return {
        **H,
        "sigma_p_MPa": sigma_p,
        "A_0_MPa": A0,
        "A_1_MPa": A1,
        "A_2_MPa": A2,
        "A_3_MPa": A3,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-36 a A.6-42"
        ),
    }


def ajustar_cubica_discreta_A_6_43(
    *,
    x: Iterable[float],
    sigma: Iterable[float],
    x_0: float,
) -> dict:
    """Ajusta A0–A3 por mínimos cuadrados discretos — A.6-43."""
    valores_x = np.asarray(list(x), dtype=float)
    valores_sigma = np.asarray(list(sigma), dtype=float)
    x_0 = _validar_finito_A63("x_0", x_0, minimo=0.0, estricto=True)
    if valores_x.ndim != 1 or valores_sigma.ndim != 1:
        raise ValueError("x y sigma deben ser secuencias unidimensionales.")
    if valores_x.size != valores_sigma.size or valores_x.size < 4:
        raise ValueError(
            "x y sigma deben tener igual longitud y al menos cuatro puntos."
        )
    if not np.isfinite(valores_x).all() or not np.isfinite(valores_sigma).all():
        raise ValueError("x y sigma deben contener valores finitos.")
    y = valores_x / x_0
    matriz = np.column_stack((np.ones_like(y), y, y**2, y**3))
    coeficientes, residuos, rango, valores_singulares = np.linalg.lstsq(
        matriz,
        valores_sigma,
        rcond=None,
    )
    ajuste = matriz @ coeficientes
    return {
        "x_0": x_0,
        "A_0": float(coeficientes[0]),
        "A_1": float(coeficientes[1]),
        "A_2": float(coeficientes[2]),
        "A_3": float(coeficientes[3]),
        "sigma_ajustada": ajuste,
        "residuos": valores_sigma - ajuste,
        "suma_cuadrados_residuos": float(
            np.sum((valores_sigma - ajuste) ** 2)
        ),
        "rango_matriz": int(rango),
        "valores_singulares": valores_singulares,
        "referencia_normativa": "CSA N285.8-15 A.6-43",
    }


def _vector4_A63(
    nombre: str,
    valores: Mapping[int | str, float] | Iterable[float],
    *,
    no_cero: bool = False,
) -> np.ndarray:
    """Normaliza coeficientes indexados j=0,1,2,3."""
    if isinstance(valores, Mapping):
        faltantes = [
            j for j in range(4)
            if j not in valores and str(j) not in valores
        ]
        if faltantes:
            raise KeyError(
                f"{nombre} debe contener los índices 0, 1, 2 y 3; "
                f"faltan {faltantes}."
            )
        datos = [
            valores[j] if j in valores else valores[str(j)]
            for j in range(4)
        ]
    else:
        datos = list(valores)
        if len(datos) != 4:
            raise ValueError(f"{nombre} debe contener cuatro valores.")
    vector = np.asarray(datos, dtype=float)
    if vector.shape != (4,) or not np.isfinite(vector).all():
        raise ValueError(f"{nombre} debe contener cuatro valores finitos.")
    if no_cero and np.any(np.isclose(vector, 0.0)):
        raise ValueError(f"{nombre} no puede contener valores nulos.")
    return vector


def _buscar_raiz_positiva_A63(
    funcion,
    *,
    minimo: float,
    maximo: float,
    puntos: int = 600,
) -> tuple[float, tuple[float, float]]:
    """Busca un cambio de signo y refina la raíz mediante Brent."""
    minimo = _validar_finito_A63(
        "minimo", minimo, minimo=0.0, estricto=True
    )
    maximo = _validar_finito_A63(
        "maximo", maximo, minimo=minimo, estricto=True
    )
    if puntos < 20:
        raise ValueError("puntos debe ser al menos 20.")
    minimo_log = max(minimo, maximo * 1.0e-10)
    malla = np.unique(
        np.concatenate(
            (
                np.geomspace(minimo_log, maximo, puntos // 2),
                np.linspace(minimo, maximo, puntos // 2),
            )
        )
    )
    x_anterior = None
    f_anterior = None
    for x_actual in malla:
        try:
            f_actual = float(funcion(float(x_actual)))
        except (ValueError, ZeroDivisionError, OverflowError):
            continue
        if not math.isfinite(f_actual):
            continue
        if math.isclose(f_actual, 0.0, rel_tol=0.0, abs_tol=1.0e-12):
            return float(x_actual), (float(x_actual), float(x_actual))
        if (
            x_anterior is not None
            and f_anterior is not None
            and f_anterior * f_actual < 0.0
        ):
            raiz = brentq(
                funcion,
                float(x_anterior),
                float(x_actual),
                xtol=1.0e-12,
                rtol=1.0e-12,
                maxiter=300,
            )
            return float(raiz), (
                float(x_anterior),
                float(x_actual),
            )
        x_anterior = float(x_actual)
        f_anterior = f_actual
    raise ValueError(
        "No se encontró una raíz positiva con cambio de signo dentro "
        "del intervalo indicado."
    )


def calcular_mu_lambda_A_6_46_A_6_51(
    *,
    a_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
) -> dict:
    """Calcula ``lambda=s/(rho+s)`` y ``mu=s/(a+s)``."""
    a = _validar_finito_A63("a_mm", a_mm, minimo=0.0)
    rho = _validar_finito_A63(
        "rho_mm", rho_mm, minimo=0.0, estricto=True
    )
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    if a + s >= w:
        raise ValueError("El procedimiento requiere a + s < w.")
    return {
        "a_mm": a,
        "rho_mm": rho,
        "s_mm": s,
        "w_mm": w,
        "a_mas_s_sobre_w": (a + s) / w,
        "lambda": s / (rho + s),
        "mu": s / (a + s),
        "referencia_normativa": (
            "CSA N285.8-15 A.6-46, A.6-51, A.6-84 y A.6-85"
        ),
    }


def calcular_F_m_F_b_F_1A_A_6_52_A_6_55(
    *,
    a_mm: float,
    s_mm: float,
    w_mm: float,
    f_1: float,
) -> dict:
    """Calcula ``F_m``, ``F_b`` y ``F_1A`` con su límite inferior."""
    a = _validar_finito_A63("a_mm", a_mm, minimo=0.0)
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    f_1 = _validar_finito_A63(
        "f_1", f_1, minimo=0.0, estricto=True
    )
    z = (a + s) / w
    if not 0.0 < z < 1.0:
        raise ValueError("A.6-52 a A.6-55 requieren 0 < (a+s)/w < 1.")
    F_m = (
        1.122
        - 0.231 * z
        + 10.55 * z**2
        - 21.71 * z**3
        + 30.382 * z**4
    )
    F_b = (
        1.122
        - 1.40 * z
        + 7.33 * z**2
        - 13.08 * z**3
        + 14.0 * z**4
    )
    F_1A_bruto = (w / (2.0 * (a + s))) * (F_m - F_b)
    F_1A = max(F_1A_bruto, f_1)
    return {
        "a_mas_s_sobre_w": z,
        "F_m": F_m,
        "F_b": F_b,
        "F_1A_bruto": F_1A_bruto,
        "F_1A": F_1A,
        "limite_inferior_f_1_aplicado": F_1A_bruto < f_1,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-52 a A.6-55"
        ),
    }


def calcular_gamma_k_A_6_47_A_6_50(
    *,
    a_mm: float,
    s_mm: float,
    w_mm: float,
    f_j: Mapping[int | str, float] | Iterable[float],
    f_kj: Mapping[int | str, float] | Iterable[float],
) -> dict:
    """Calcula las cuatro funciones ``gamma_kj``."""
    f = _vector4_A63("f_j", f_j, no_cero=True)
    f_k = _vector4_A63("f_kj", f_kj)
    a = _validar_finito_A63("a_mm", a_mm, minimo=0.0)
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    if a + s >= w:
        raise ValueError("A.6-47 a A.6-50 requieren a+s < w.")
    mu = s / (a + s)
    F = calcular_F_m_F_b_F_1A_A_6_52_A_6_55(
        a_mm=a,
        s_mm=s,
        w_mm=w,
        f_1=f[1],
    )
    raiz2 = math.sqrt(2.0)
    gamma = np.array(
        [
            (
                2.0 * raiz2 / math.pi
                * (f_k[0] / f[0])
                * (1.0 - mu)
                + (F["F_m"] / f[0]) * mu
            ),
            (
                4.0 * raiz2 / (3.0 * math.pi)
                * (f_k[1] / f[1])
                * (1.0 - mu)
                + (F["F_1A"] / f[1]) * mu
            ),
            (
                16.0 * raiz2 / (15.0 * math.pi)
                * (f_k[2] / f[2])
                * (1.0 - mu)
                + (F["F_1A"] / f[1]) * mu
            ),
            (
                32.0 * raiz2 / (35.0 * math.pi)
                * (f_k[3] / f[3])
                * (1.0 - mu)
                + (F["F_1A"] / f[1]) * mu
            ),
        ],
        dtype=float,
    )
    return {
        "mu": mu,
        "gamma_k": gamma,
        "F": F,
        "requiere_factores_angulo_tabla_A_7": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-47 a A.6-55"
        ),
    }


def calcular_g_j_A_6_45(
    *,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    gamma_kj: Mapping[int | str, float] | Iterable[float],
    phi_kj: Mapping[int | str, float] | Iterable[float],
    xi_kj: Mapping[int | str, float] | Iterable[float],
    alpha_kj: Mapping[int | str, float] | Iterable[float],
    eta_kj: Mapping[int | str, float] | Iterable[float],
) -> dict:
    """Calcula los coeficientes de intensidad ``g_j`` — A.6-45."""
    rho = _validar_finito_A63(
        "rho_mm", rho_mm, minimo=0.0, estricto=True
    )
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    if rho >= w:
        raise ValueError("A.6-45 requiere rho < w.")
    gamma = _vector4_A63("gamma_kj", gamma_kj)
    phi = _vector4_A63("phi_kj", phi_kj)
    xi = _vector4_A63("xi_kj", xi_kj)
    alpha = _vector4_A63("alpha_kj", alpha_kj)
    eta = _vector4_A63("eta_kj", eta_kj)
    lam = s / (rho + s)
    r = 1.0 - rho / w
    exponente = phi * (1.0 - lam) + (eta - 1.0) * lam**xi
    g = 1.0 - alpha * (r + gamma * r**2) * lam**exponente
    if not np.isfinite(g).all():
        raise ValueError("A.6-45 produjo valores g_j no finitos.")
    return {
        "lambda": lam,
        "g_j": g,
        "exponente_lambda": exponente,
        "requiere_coeficientes_tabla_A_6": True,
        "referencia_normativa": "CSA N285.8-15 A.6-45 y A.6-46",
    }


def evaluar_ecuacion_longitud_A_6_44(
    *,
    s_mm: float,
    a_mm: float,
    rho_mm: float,
    w_mm: float,
    x_0_mm: float,
    p_H_MPa: float,
    A_j_MPa: Mapping[int | str, float] | Iterable[float],
    f_j: Mapping[int | str, float] | Iterable[float],
    f_kj: Mapping[int | str, float] | Iterable[float],
    phi_kj: Mapping[int | str, float] | Iterable[float],
    xi_kj: Mapping[int | str, float] | Iterable[float],
    alpha_kj: Mapping[int | str, float] | Iterable[float],
    eta_kj: Mapping[int | str, float] | Iterable[float],
) -> dict:
    """Evalúa el miembro izquierdo de A.6-44 para una longitud ``s``."""
    x_0 = _validar_finito_A63(
        "x_0_mm", x_0_mm, minimo=0.0, estricto=True
    )
    p_H = _validar_finito_A63("p_H_MPa", p_H_MPa)
    A = _vector4_A63("A_j_MPa", A_j_MPa)
    f = _vector4_A63("f_j", f_j, no_cero=True)
    gamma = calcular_gamma_k_A_6_47_A_6_50(
        a_mm=a_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        f_j=f,
        f_kj=f_kj,
    )
    g = calcular_g_j_A_6_45(
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        gamma_kj=gamma["gamma_k"],
        phi_kj=phi_kj,
        xi_kj=xi_kj,
        alpha_kj=alpha_kj,
        eta_kj=eta_kj,
    )
    y = float(s_mm) / x_0
    terminos = np.array(
        [
            g["g_j"][0] * f[0] * (A[0] - p_H),
            g["g_j"][1] * f[1] * A[1] * y,
            g["g_j"][2] * f[2] * A[2] * y**2,
            g["g_j"][3] * f[3] * A[3] * y**3,
        ],
        dtype=float,
    )
    return {
        "s_mm": float(s_mm),
        "s_sobre_x_0": y,
        "g_j": g["g_j"],
        "gamma_k": gamma["gamma_k"],
        "terminos_MPa": terminos,
        "residuo_MPa": float(np.sum(terminos)),
        "referencia_normativa": "CSA N285.8-15 A.6-44",
    }


def resolver_longitud_zona_proceso_A_6_44(
    *,
    a_mm: float,
    rho_mm: float,
    w_mm: float,
    x_0_mm: float,
    p_H_MPa: float,
    A_j_MPa: Mapping[int | str, float] | Iterable[float],
    f_j: Mapping[int | str, float] | Iterable[float],
    f_kj: Mapping[int | str, float] | Iterable[float],
    phi_kj: Mapping[int | str, float] | Iterable[float],
    xi_kj: Mapping[int | str, float] | Iterable[float],
    alpha_kj: Mapping[int | str, float] | Iterable[float],
    eta_kj: Mapping[int | str, float] | Iterable[float],
    s_min_mm: float | None = None,
    s_max_mm: float | None = None,
) -> dict:
    """Resuelve A.6-44 para la primera raíz positiva encontrada."""
    a = _validar_finito_A63("a_mm", a_mm, minimo=0.0)
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    if a >= w:
        raise ValueError("Se requiere a < w.")
    minimo = (
        max(w * 1.0e-10, 1.0e-12)
        if s_min_mm is None
        else float(s_min_mm)
    )
    maximo_fisico = (w - a) * (1.0 - 1.0e-10)
    maximo = maximo_fisico if s_max_mm is None else float(s_max_mm)
    if maximo > maximo_fisico:
        raise ValueError("s_max_mm debe satisfacer a+s_max_mm < w.")

    def residuo(s):
        return evaluar_ecuacion_longitud_A_6_44(
            s_mm=s,
            a_mm=a,
            rho_mm=rho_mm,
            w_mm=w,
            x_0_mm=x_0_mm,
            p_H_MPa=p_H_MPa,
            A_j_MPa=A_j_MPa,
            f_j=f_j,
            f_kj=f_kj,
            phi_kj=phi_kj,
            xi_kj=xi_kj,
            alpha_kj=alpha_kj,
            eta_kj=eta_kj,
        )["residuo_MPa"]

    raiz, intervalo = _buscar_raiz_positiva_A63(
        residuo,
        minimo=minimo,
        maximo=maximo,
    )
    detalle = evaluar_ecuacion_longitud_A_6_44(
        s_mm=raiz,
        a_mm=a,
        rho_mm=rho_mm,
        w_mm=w,
        x_0_mm=x_0_mm,
        p_H_MPa=p_H_MPa,
        A_j_MPa=A_j_MPa,
        f_j=f_j,
        f_kj=f_kj,
        phi_kj=phi_kj,
        xi_kj=xi_kj,
        alpha_kj=alpha_kj,
        eta_kj=eta_kj,
    )
    return {
        **detalle,
        "intervalo_raiz_mm": intervalo,
        "convergencia": True,
    }


def calcular_V_m_V_b_V_1A_A_6_62_A_6_65(
    *,
    a_mm: float,
    s_mm: float,
    w_mm: float,
    f_1: float,
) -> dict:
    """Calcula ``V_m``, ``V_b`` y el ``V_1A`` limitado."""
    a = _validar_finito_A63("a_mm", a_mm, minimo=0.0)
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    f_1 = _validar_finito_A63(
        "f_1", f_1, minimo=0.0, estricto=True
    )
    z = (a + s) / w
    if not 0.0 < z < 1.0:
        raise ValueError("A.6-62 a A.6-65 requieren 0 < (a+s)/w < 1.")
    coseno = math.cos((math.pi / 2.0) * z)
    if math.isclose(coseno, 0.0, abs_tol=1.0e-14):
        raise ValueError("El denominador de A.6-62 es nulo.")
    V_m = (
        1.46 + 3.42 * (1.0 - coseno)
    ) / coseno**2
    V_b = (
        0.8
        - 1.7 * z
        + 2.4 * z**2
        + 0.66 / (1.0 - z) ** 2
    )
    V_1A_bruto = (w / (2.0 * (a + s))) * (V_m - V_b)
    limite = 5.1869 * f_1 / 8.0
    V_1A = max(V_1A_bruto, limite)
    return {
        "a_mas_s_sobre_w": z,
        "V_m": V_m,
        "V_b": V_b,
        "V_1A_bruto": V_1A_bruto,
        "limite_inferior_V_1A": limite,
        "V_1A": V_1A,
        "limite_inferior_aplicado": V_1A_bruto < limite,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-62 a A.6-65"
        ),
    }


def calcular_gamma_v_A_6_58_A_6_61(
    *,
    a_mm: float,
    s_mm: float,
    w_mm: float,
    f_j: Mapping[int | str, float] | Iterable[float],
    f_vj: Mapping[int | str, float] | Iterable[float],
) -> dict:
    """Calcula las funciones ``gamma_vj`` de desplazamiento."""
    f = _vector4_A63("f_j", f_j, no_cero=True)
    f_v = _vector4_A63("f_vj", f_vj)
    a = _validar_finito_A63("a_mm", a_mm, minimo=0.0)
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    if a + s >= w:
        raise ValueError("A.6-58 a A.6-61 requieren a+s < w.")
    mu = s / (a + s)
    V = calcular_V_m_V_b_V_1A_A_6_62_A_6_65(
        a_mm=a,
        s_mm=s,
        w_mm=w,
        f_1=f[1],
    )
    gamma = np.array(
        [
            4.0
            / (5.1869 * f[0])
            * (
                (2.0 / math.pi) * f_v[0] * (1.0 - mu)
                + V["V_m"] * mu
            ),
            8.0
            / (5.1869 * f[1])
            * (
                (2.0 / (3.0 * math.pi))
                * f_v[1]
                * (1.0 - mu)
                + V["V_1A"] * mu
            ),
            8.0
            / 5.1869
            * (
                (8.0 / (15.0 * math.pi))
                * (f_v[2] / f[2])
                * (1.0 - mu)
                + (V["V_1A"] / f[1]) * mu
            ),
            8.0
            / 5.1869
            * (
                (16.0 / (35.0 * math.pi))
                * (f_v[3] / f[3])
                * (1.0 - mu)
                + (V["V_1A"] / f[1]) * mu
            ),
        ],
        dtype=float,
    )
    return {
        "mu": mu,
        "gamma_v": gamma,
        "V": V,
        "requiere_coeficientes_tabla_A_7": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-58 a A.6-65"
        ),
    }


def calcular_h_j_A_6_57(
    *,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    gamma_vj: Mapping[int | str, float] | Iterable[float],
    phi_vj: Mapping[int | str, float] | Iterable[float],
    xi_vj: Mapping[int | str, float] | Iterable[float],
    alpha_vj: Mapping[int | str, float] | Iterable[float],
    eta_vj: Mapping[int | str, float] | Iterable[float],
) -> dict:
    """Calcula los coeficientes de desplazamiento ``h_j``."""
    resultado = calcular_g_j_A_6_45(
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        gamma_kj=gamma_vj,
        phi_kj=phi_vj,
        xi_kj=xi_vj,
        alpha_kj=alpha_vj,
        eta_kj=eta_vj,
    )
    return {
        "lambda": resultado["lambda"],
        "h_j": resultado["g_j"],
        "exponente_lambda": resultado["exponente_lambda"],
        "requiere_coeficientes_tabla_A_6": True,
        "referencia_normativa": "CSA N285.8-15 A.6-57",
    }


def calcular_g_h_desde_tablas_A_6_A_7(
    *,
    tipo_falla: str,
    angulo_flancos_2omega_grados: float,
    a_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
) -> dict:
    """Calcula ``g_j`` y ``h_j`` usando directamente A.6 y A.7."""
    coef = preparar_coeficientes_tablas_A_6_A_7(
        tipo_falla=tipo_falla,
        angulo_flancos_2omega_grados=angulo_flancos_2omega_grados,
    )
    gamma_k = calcular_gamma_k_A_6_47_A_6_50(
        a_mm=a_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        f_j=coef["f_j"],
        f_kj=coef["f_kj"],
    )
    g = calcular_g_j_A_6_45(
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        gamma_kj=gamma_k["gamma_k"],
        phi_kj=coef["phi_hj"],
        xi_kj=coef["xi_hj"],
        alpha_kj=coef["alpha_hj"],
        eta_kj=coef["eta_hj"],
    )
    gamma_v = calcular_gamma_v_A_6_58_A_6_61(
        a_mm=a_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        f_j=coef["f_j"],
        f_vj=coef["f_vj"],
    )
    h = calcular_h_j_A_6_57(
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        gamma_vj=gamma_v["gamma_v"],
        phi_vj=coef["phi_vj"],
        xi_vj=coef["xi_vj"],
        alpha_vj=coef["alpha_vj"],
        eta_vj=coef["eta_vj"],
    )
    return {
        "coeficientes": coef,
        "gamma_k": gamma_k["gamma_k"],
        "gamma_v": gamma_v["gamma_v"],
        "g_j": g["g_j"],
        "h_j": h["h_j"],
        "referencia_normativa": (
            "CSA N285.8-15 Tablas A.6/A.7 y A.6-45 a A.6-65"
        ),
    }


def calcular_v_T_A_6_56(
    *,
    s_mm: float,
    x_0_mm: float,
    E_prima_MPa: float,
    A_j_MPa: Mapping[int | str, float] | Iterable[float],
    f_j: Mapping[int | str, float] | Iterable[float],
    g_j: Mapping[int | str, float] | Iterable[float],
    h_j: Mapping[int | str, float] | Iterable[float],
) -> dict:
    """Calcula el desplazamiento de zona de proceso ``v_T``."""
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    x_0 = _validar_finito_A63(
        "x_0_mm", x_0_mm, minimo=0.0, estricto=True
    )
    E_prima = _validar_finito_A63(
        "E_prima_MPa", E_prima_MPa, minimo=0.0, estricto=True
    )
    A = _vector4_A63("A_j_MPa", A_j_MPa)
    f = _vector4_A63("f_j", f_j, no_cero=True)
    g = _vector4_A63("g_j", g_j)
    h = _vector4_A63("h_j", h_j)
    if math.isclose(g[0], 0.0, abs_tol=1.0e-15):
        raise ValueError("g_0 no puede ser cero en A.6-56.")
    y = s / x_0
    componentes = np.array(
        [
            f[1] * A[1] * (h[1] / 2.0 - g[1] * h[0] / g[0]),
            (
                f[2]
                * A[2]
                * (h[2] / 3.0 - g[2] * h[0] / g[0])
                * y
            ),
            (
                f[3]
                * A[3]
                * (h[3] / 4.0 - g[3] * h[0] / g[0])
                * y**2
            ),
        ],
        dtype=float,
    )
    v_T = 5.1869 * s / E_prima * float(np.sum(componentes))
    return {
        "s_mm": s,
        "x_0_mm": x_0,
        "E_prima_MPa": E_prima,
        "componentes_MPa": componentes,
        "v_T_mm": v_T,
        "v_T_m": v_T / 1000.0,
        "v_T_no_negativo": v_T >= 0.0,
        "referencia_normativa": "CSA N285.8-15 A.6-56",
    }


def calcular_q_j_A_6_66_A_6_69(
    *,
    A_j_MPa: Mapping[int | str, float] | Iterable[float],
    sigma_p_MPa: float,
) -> dict:
    """Normaliza ``A_j`` respecto de ``sigma_p``."""
    A = _vector4_A63("A_j_MPa", A_j_MPa)
    sigma_p = _validar_finito_A63(
        "sigma_p_MPa", sigma_p_MPa, minimo=0.0, estricto=True
    )
    return {
        "A_j_MPa": A,
        "sigma_p_MPa": sigma_p,
        "q_j": A / sigma_p,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-66 a A.6-69"
        ),
    }


def evaluar_ecuacion_longitud_mejorada_A_6_70(
    *,
    s_mm: float,
    x_0_mm: float,
    v_c_mm: float,
    p_c_MPa: float,
    E_prima_MPa: float,
    q_j: Mapping[int | str, float] | Iterable[float],
    f_j: Mapping[int | str, float] | Iterable[float],
    g_j: Mapping[int | str, float] | Iterable[float],
    h_j: Mapping[int | str, float] | Iterable[float],
) -> dict:
    """Evalúa ambos miembros de la ecuación iterativa A.6-70."""
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    x_0 = _validar_finito_A63(
        "x_0_mm", x_0_mm, minimo=0.0, estricto=True
    )
    v_c = _validar_finito_A63(
        "v_c_mm", v_c_mm, minimo=0.0, estricto=True
    )
    p_c = _validar_finito_A63(
        "p_c_MPa", p_c_MPa, minimo=0.0, estricto=True
    )
    E_prima = _validar_finito_A63(
        "E_prima_MPa", E_prima_MPa, minimo=0.0, estricto=True
    )
    q = _vector4_A63("q_j", q_j)
    f = _vector4_A63("f_j", f_j, no_cero=True)
    g = _vector4_A63("g_j", g_j)
    h = _vector4_A63("h_j", h_j)
    if math.isclose(g[0], 0.0, abs_tol=1.0e-15):
        raise ValueError("g_0 no puede ser cero en A.6-70.")
    y = s / x_0
    numerador = (
        f[1] * q[1] * (h[1] / 2.0 - g[1] * h[0] / g[0])
        + f[2]
        * q[2]
        * (h[2] / 3.0 - g[2] * h[0] / g[0])
        * y
        + f[3]
        * q[3]
        * (h[3] / 4.0 - g[3] * h[0] / g[0])
        * y**2
    )
    denominador = (
        g[0] * f[0] * q[0]
        + g[1] * f[1] * q[1] * y
        + g[2] * f[2] * q[2] * y**2
        + g[3] * f[3] * q[3] * y**3
    )
    if math.isclose(denominador, 0.0, abs_tol=1.0e-15):
        raise ValueError("El denominador de A.6-70 no puede ser cero.")
    miembro_izquierdo = v_c / x_0
    miembro_derecho = (
        5.1869
        * (p_c / E_prima)
        * g[0]
        * f[0]
        * numerador
        / denominador
    )
    return {
        "s_mm": s,
        "s_sobre_x_0": y,
        "numerador": numerador,
        "denominador": denominador,
        "miembro_izquierdo": miembro_izquierdo,
        "miembro_derecho": miembro_derecho,
        "residuo": miembro_izquierdo - miembro_derecho,
        "referencia_normativa": "CSA N285.8-15 A.6-70",
    }


def resolver_longitud_mejorada_A_6_70(
    *,
    x_0_mm: float,
    v_c_mm: float,
    p_c_MPa: float,
    E_prima_MPa: float,
    q_j: Mapping[int | str, float] | Iterable[float],
    f_j: Mapping[int | str, float] | Iterable[float],
    g_h_para_s,
    s_min_mm: float,
    s_max_mm: float,
) -> dict:
    """Resuelve A.6-70 usando una función que actualiza ``g_j`` y ``h_j``.

    ``g_h_para_s(s)`` debe devolver un par ``(g_j, h_j)`` o un mapeo con
    esas dos claves. Esto mantiene explícita la dependencia con las
    Tablas A.6 y A.7.
    """
    if not callable(g_h_para_s):
        raise TypeError("g_h_para_s debe ser una función.")

    def obtener(s):
        valores = g_h_para_s(float(s))
        if isinstance(valores, Mapping):
            return valores["g_j"], valores["h_j"]
        g, h = valores
        return g, h

    def residuo(s):
        g, h = obtener(s)
        return evaluar_ecuacion_longitud_mejorada_A_6_70(
            s_mm=s,
            x_0_mm=x_0_mm,
            v_c_mm=v_c_mm,
            p_c_MPa=p_c_MPa,
            E_prima_MPa=E_prima_MPa,
            q_j=q_j,
            f_j=f_j,
            g_j=g,
            h_j=h,
        )["residuo"]

    raiz, intervalo = _buscar_raiz_positiva_A63(
        residuo,
        minimo=s_min_mm,
        maximo=s_max_mm,
    )
    g, h = obtener(raiz)
    detalle = evaluar_ecuacion_longitud_mejorada_A_6_70(
        s_mm=raiz,
        x_0_mm=x_0_mm,
        v_c_mm=v_c_mm,
        p_c_MPa=p_c_MPa,
        E_prima_MPa=E_prima_MPa,
        q_j=q_j,
        f_j=f_j,
        g_j=g,
        h_j=h,
    )
    return {
        **detalle,
        "g_j": _vector4_A63("g_j", g),
        "h_j": _vector4_A63("h_j", h),
        "intervalo_raiz_mm": intervalo,
        "convergencia": True,
    }


def calcular_sigma_th_A_6_71(
    *,
    s_mm: float,
    x_0_mm: float,
    p_c_MPa: float,
    q_j: Mapping[int | str, float] | Iterable[float],
    f_j: Mapping[int | str, float] | Iterable[float],
    g_j: Mapping[int | str, float] | Iterable[float],
) -> dict:
    """Calcula la tensión pico umbral convergida — A.6-71."""
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    x_0 = _validar_finito_A63(
        "x_0_mm", x_0_mm, minimo=0.0, estricto=True
    )
    p_c = _validar_finito_A63(
        "p_c_MPa", p_c_MPa, minimo=0.0, estricto=True
    )
    q = _vector4_A63("q_j", q_j)
    f = _vector4_A63("f_j", f_j, no_cero=True)
    g = _vector4_A63("g_j", g_j)
    y = s / x_0
    denominador = (
        g[0] * f[0] * q[0]
        + g[1] * f[1] * q[1] * y
        + g[2] * f[2] * q[2] * y**2
        + g[3] * f[3] * q[3] * y**3
    )
    if math.isclose(denominador, 0.0, abs_tol=1.0e-15):
        raise ValueError("El denominador de A.6-71 no puede ser cero.")
    sigma_th = g[0] * f[0] * p_c / denominador
    return {
        "s_mm": s,
        "x_0_mm": x_0,
        "denominador": denominador,
        "sigma_th_MPa": sigma_th,
        "referencia_normativa": "CSA N285.8-15 A.6-71",
    }


def escalar_tensiones_no_ratcheting_A_6_3_5_3_5(
    tensiones_MPa: float | Iterable[float],
    *,
    F_NR: float,
) -> float | np.ndarray:
    """Divide la tensión aplicada por ``F_NR`` para no-ratcheting."""
    F_NR = _validar_finito_A63(
        "F_NR", F_NR, minimo=1.0
    )
    tensiones = np.asarray(tensiones_MPa, dtype=float)
    if not np.isfinite(tensiones).all():
        raise ValueError("tensiones_MPa debe contener valores finitos.")
    escaladas = tensiones / F_NR
    return float(escaladas) if escaladas.ndim == 0 else escaladas


def calcular_C_v_peso_A_6_72_A_6_73(
    *,
    K_IH_MPa_sqrt_m: float,
    p_c_MPa: float,
    sigma_y_MPa: float,
    incluir_plasticidad: bool,
    incluir_creep: bool = False,
    C_v_creep_justificado: float | None = None,
) -> dict:
    """Selecciona/calcula ``C_v`` para el procedimiento con pesos."""
    K_IH = _validar_finito_A63(
        "K_IH_MPa_sqrt_m",
        K_IH_MPa_sqrt_m,
        minimo=0.0,
        estricto=True,
    )
    p_c = _validar_finito_A63(
        "p_c_MPa", p_c_MPa, minimo=0.0, estricto=True
    )
    sigma_y = _validar_finito_A63(
        "sigma_y_MPa", sigma_y_MPa, minimo=0.0, estricto=True
    )
    if not isinstance(incluir_plasticidad, bool):
        raise TypeError("incluir_plasticidad debe ser bool.")
    if not isinstance(incluir_creep, bool):
        raise TypeError("incluir_creep debe ser bool.")
    alpha_c = (
        1.8477
        + 0.0098 * K_IH
        - 0.000306 * p_c
        - 0.00012725 * sigma_y
    )
    if incluir_creep:
        if C_v_creep_justificado is None:
            raise ValueError(
                "Cuando se incluye relajación por creep, C_v debe "
                "proporcionarse y justificarse."
            )
        C_v = _validar_finito_A63(
            "C_v_creep_justificado",
            C_v_creep_justificado,
            minimo=0.0,
            estricto=True,
        )
        denominador = None
    elif not incluir_plasticidad:
        C_v = 1.0
        denominador = None
    elif (
        math.isclose(K_IH, 4.5, abs_tol=1.0e-12)
        and math.isclose(p_c, 450.0, abs_tol=1.0e-12)
    ):
        C_v = 1.15
        denominador = None
    else:
        if not (
            4.5 <= K_IH <= 10.0
            and 450.0 <= p_c <= 650.0
            and 500.0 <= sigma_y <= 1100.0
        ):
            raise ValueError(
                "A.6-72/A.6-73 requieren 4.5<=K_IH<=10, "
                "450<=p_c<=650 y 500<=sigma_y<=1100."
            )
        if alpha_c <= 0.0:
            raise ValueError("A.6-73 produjo alpha_c no positivo.")
        radicando = p_c / (3.0 * alpha_c * sigma_y)
        if not 0.0 <= radicando < 1.0:
            raise ValueError("El radicando de A.6-72 debe estar en [0,1).")
        denominador = 1.0 - math.sqrt(radicando)
        C_v = 0.90 / denominador
    return {
        "K_IH_MPa_sqrt_m": K_IH,
        "p_c_MPa": p_c,
        "sigma_y_MPa": sigma_y,
        "incluir_plasticidad": incluir_plasticidad,
        "incluir_creep": incluir_creep,
        "alpha_c": alpha_c,
        "denominador_A_6_72": denominador,
        "C_v": C_v,
        "creep_requiere_justificacion_adicional": incluir_creep,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-72 y A.6-73"
        ),
    }


def calcular_G_p_A_6_87_A_6_92(
    *,
    a_mm: float,
    s_mm: float,
    w_mm: float,
) -> dict:
    """Calcula la función geométrica ``G_p(a/d,d/w)``."""
    a = _validar_finito_A63(
        "a_mm", a_mm, minimo=0.0, estricto=True
    )
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    d = a + s
    if d >= w:
        raise ValueError("A.6-87 requiere d=a+s < w.")
    a_d = a / d
    d_w = d / w
    uno_menos = 1.0 - d_w
    termino_mixto = d_w**2 * uno_menos**2
    G_1 = (
        0.46
        + 3.06 * d_w
        - 0.84 * uno_menos**5
        + 0.66 * termino_mixto
    )
    G_2 = -3.52 * d_w**2
    G_3 = (
        6.17
        - 28.22 * d_w
        + 34.54 * d_w**2
        - 14.39 * d_w**3
        - uno_menos**1.5
        - 5.88 * uno_menos**5
        - 2.64 * termino_mixto
    )
    G_4 = (
        -6.63
        + 25.16 * d_w
        - 31.04 * d_w**2
        + 14.41 * d_w**3
        + 2.0 * uno_menos**1.5
        + 5.04 * uno_menos**5
        + 1.98 * termino_mixto
    )
    G_p = (
        G_1
        + G_2 * a_d
        + G_3 * a_d**2
        + G_4 * a_d**3
    )
    if not math.isfinite(G_p):
        raise ValueError("A.6-88 produjo G_p no finito.")
    return {
        "a_mm": a,
        "s_mm": s,
        "d_mm": d,
        "w_mm": w,
        "a_sobre_d": a_d,
        "d_sobre_w": d_w,
        "G_1": G_1,
        "G_2": G_2,
        "G_3": G_3,
        "G_4": G_4,
        "G_p": G_p,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-87 a A.6-92"
        ),
    }


def calcular_gamma_KP_A_6_86(
    *,
    a_mm: float,
    d_mm: float,
    s_mm: float,
    w_mm: float,
    G_p: float | None = None,
) -> dict:
    """Calcula ``gamma_KP`` con ``G_p`` de A.6-87 a A.6-92."""
    a = _validar_finito_A63(
        "a_mm", a_mm, minimo=0.0, estricto=True
    )
    d = _validar_finito_A63(
        "d_mm", d_mm, minimo=0.0, estricto=True
    )
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    d_calculado = a + s
    if not math.isclose(d, d_calculado, rel_tol=1.0e-10, abs_tol=1.0e-12):
        raise ValueError("A.6-87 requiere d_mm = a_mm + s_mm.")
    geometria = calcular_G_p_A_6_87_A_6_92(
        a_mm=a,
        s_mm=s,
        w_mm=w,
    )
    G_p_calculado = geometria["G_p"]
    if G_p is not None:
        G_p_suministrado = _validar_finito_A63("G_p", G_p)
        if not math.isclose(
            G_p_suministrado,
            G_p_calculado,
            rel_tol=1.0e-8,
            abs_tol=1.0e-10,
        ):
            raise ValueError(
                "G_p suministrado no coincide con A.6-87 a A.6-92."
            )
    else:
        G_p_suministrado = None
    G_p = G_p_calculado
    denominador = (
        (1.0 - d / w) ** 1.5
        * math.sqrt(1.0 - (a / d) ** 2)
    )
    gamma_KP = (
        (1.0 / 1.3)
        * math.sqrt(s / a)
        * G_p
        / denominador
    )
    return {
        "a_sobre_d": a / d,
        "d_sobre_w": d / w,
        "G_p": G_p,
        "G_p_suministrado": G_p_suministrado,
        "G_p_calculado_normativamente": True,
        "gamma_KP": gamma_KP,
        "coeficientes_G": {
            clave: geometria[clave]
            for clave in ("G_1", "G_2", "G_3", "G_4")
        },
        "referencia_normativa": (
            "CSA N285.8-15 A.6-86 a A.6-92"
        ),
    }


def calcular_g_p_A_6_83_A_6_86(
    *,
    a_mm: float,
    d_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    G_p: float | None = None,
    alpha_KP: float,
    beta_KP: float,
    gamma_coef_KP: float,
    phi_KP: float,
    eta_KP: float,
    varphi_KP: float,
    xi_KP: float,
) -> dict:
    """Calcula ``g_p`` con constantes de la Tabla A.8."""
    geom = calcular_mu_lambda_A_6_46_A_6_51(
        a_mm=a_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
    )
    gamma = calcular_gamma_KP_A_6_86(
        a_mm=a_mm,
        d_mm=d_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        G_p=G_p,
    )
    coeficientes = {
        nombre: _validar_finito_A63(nombre, valor)
        for nombre, valor in (
            ("alpha_KP", alpha_KP),
            ("beta_KP", beta_KP),
            ("gamma_coef_KP", gamma_coef_KP),
            ("phi_KP", phi_KP),
            ("eta_KP", eta_KP),
            ("varphi_KP", varphi_KP),
            ("xi_KP", xi_KP),
        )
    }
    lam = geom["lambda"]
    mu = geom["mu"]
    r = 1.0 - float(rho_mm) / float(w_mm)
    bracket = (
        coeficientes["alpha_KP"] * r
        + coeficientes["gamma_coef_KP"]
        * mu ** coeficientes["eta_KP"]
        * r**2
    )
    exponente = (
        coeficientes["phi_KP"]
        * (1.0 - lam) ** coeficientes["varphi_KP"]
        + (
            coeficientes["beta_KP"] * gamma["gamma_KP"] - 1.0
        )
        * lam ** coeficientes["xi_KP"]
    )
    g_p = 1.0 - bracket * lam**exponente
    if not math.isfinite(g_p):
        raise ValueError("A.6-83 produjo g_p no finito.")
    return {
        **geom,
        **gamma,
        "g_p": g_p,
        "exponente_lambda": exponente,
        "requiere_coeficientes_tabla_A_8": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-83 a A.6-86"
        ),
    }


def calcular_g_p_desde_tabla_A_8(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
    a_mm: float,
    d_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    G_p: float | None = None,
) -> dict:
    """Calcula ``g_p`` seleccionando automáticamente la fila de A.8."""
    coef = obtener_coeficientes_tabla_A_8(
        tipo_entalla=tipo_entalla,
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
    )
    resultado = calcular_g_p_A_6_83_A_6_86(
        a_mm=a_mm,
        d_mm=d_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        G_p=G_p,
        alpha_KP=coef["alpha_KP"],
        beta_KP=coef["beta_KP"],
        gamma_coef_KP=coef["gamma_coef_KP"],
        phi_KP=coef["phi_KP"],
        eta_KP=coef["eta_KP"],
        varphi_KP=coef["varphi_KP"],
        xi_KP=coef["xi_KP"],
    )
    return {
        **resultado,
        "coeficientes_tabla_A_8": coef,
        "seleccion_tabla_A_8_automatica": True,
        "referencia_normativa": (
            "CSA N285.8-15 Tabla A.8 y A.6-83 a A.6-86"
        ),
    }


def calcular_B_M_w_A_6_75_A_6_82(
    *,
    f_j: Mapping[int | str, float] | Iterable[float],
    g_j: Mapping[int | str, float] | Iterable[float],
    g_p: float,
) -> dict:
    """Calcula ``B1``–``B4`` y ``M_w1``–``M_w4``."""
    f = _vector4_A63("f_j", f_j, no_cero=True)
    g = _vector4_A63("g_j", g_j)
    g_p = _validar_finito_A63("g_p", g_p)
    raiz2 = math.sqrt(2.0)
    B = np.array(
        [
            math.pi * g[0] * f[0] / raiz2 - 2.0,
            math.pi * g[1] * f[1] / raiz2 - 4.0 / 3.0,
            math.pi * g[2] * f[2] / raiz2 - 16.0 / 15.0,
            2.6 * g_p / raiz2 - 1.0,
        ],
        dtype=float,
    )
    M_w = np.array(
        [
            72.0 * B[0] - 294.0 * B[1] + 252.0 * B[2] - 8.0 * B[3],
            (
                -446.25 * B[0]
                + 1732.5 * B[1]
                - 1417.5 * B[2]
                + 52.5 * B[3]
            ),
            768.0 * B[0] - 2856.0 * B[1] + 2268.0 * B[2] - 96.0 * B[3],
            (
                -393.75 * B[0]
                + 1417.5 * B[1]
                - 1102.5 * B[2]
                + 52.5 * B[3]
            ),
        ],
        dtype=float,
    )
    return {
        "B": B,
        "M_w": M_w,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-75 a A.6-82"
        ),
    }


def calcular_funcion_peso_m_A_6_74(
    x_mm: float | Iterable[float],
    *,
    s_mm: float,
    M_w: Mapping[int | str, float] | Iterable[float],
) -> float | np.ndarray:
    """Evalúa la función universal de peso para ``0 <= x < s``."""
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    M = _vector4_A63("M_w", M_w)
    x = np.asarray(x_mm, dtype=float)
    if not np.isfinite(x).all() or np.any(x < 0.0) or np.any(x >= s):
        raise ValueError("A.6-74 requiere valores 0 <= x < s.")
    uno_menos = 1.0 - x / s
    polinomio = (
        1.0
        + M[0] * uno_menos**0.5
        + M[1] * uno_menos
        + M[2] * uno_menos**1.5
        + M[3] * uno_menos**2
    )
    m = (
        2.0
        / (math.sqrt(2.0 * math.pi) * np.sqrt(s - x))
        * polinomio
    )
    return float(m) if m.ndim == 0 else m


def calcular_coeficientes_funcion_peso_desde_tablas_A_6_A_8(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
    a_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
) -> dict:
    """Construye ``M_w`` para un ángulo tabulado en A.8."""
    tipo = _normalizar_tipo_entalla_tabla_A_8(tipo_entalla)
    tipo_A6 = "V-notch" if tipo == "V-notch" else "BPF"
    angulo_A7 = (
        angulo_flancos_2omega_grados
        if tipo == "V-notch"
        else 90.0
    )
    g_h = calcular_g_h_desde_tablas_A_6_A_7(
        tipo_falla=tipo_A6,
        angulo_flancos_2omega_grados=angulo_A7,
        a_mm=a_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
    )
    d_mm = float(a_mm) + float(s_mm)
    g_p = calcular_g_p_desde_tabla_A_8(
        tipo_entalla=tipo,
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
        a_mm=a_mm,
        d_mm=d_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
    )
    B_M = calcular_B_M_w_A_6_75_A_6_82(
        f_j=g_h["coeficientes"]["f_j"],
        g_j=g_h["g_j"],
        g_p=g_p["g_p"],
    )
    return {
        "tipo_entalla": tipo,
        "angulo_flancos_2omega_grados": (
            float(angulo_flancos_2omega_grados)
        ),
        "d_mm": d_mm,
        "f_j": g_h["coeficientes"]["f_j"],
        "g_j": g_h["g_j"],
        "g_p": g_p["g_p"],
        "G_p": g_p["G_p"],
        "B": B_M["B"],
        "M_w": B_M["M_w"],
        "detalle_g_h": g_h,
        "detalle_g_p": g_p,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-74 a A.6-92"
        ),
    }


def _integrar_funcion_peso_A63(
    *,
    s_mm: float,
    M_w: Mapping[int | str, float] | Iterable[float],
    funcion: Callable[[float], float],
) -> tuple[float, float]:
    """Integra ``m(x,s)·funcion(x)`` removiendo la singularidad."""
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    M = _vector4_A63("M_w", M_w)
    constante = 4.0 * math.sqrt(s) / math.sqrt(2.0 * math.pi)

    def integrando(u: float) -> float:
        x = s * (1.0 - u**2)
        polinomio = (
            1.0
            + M[0] * u
            + M[1] * u**2
            + M[2] * u**3
            + M[3] * u**4
        )
        valor = float(funcion(float(x)))
        if not math.isfinite(valor):
            raise ValueError("La función integrada produjo un valor no finito.")
        return constante * polinomio * valor

    valor, error = quad(
        integrando,
        0.0,
        1.0,
        epsabs=1.0e-10,
        epsrel=1.0e-9,
        limit=250,
    )
    return float(valor), float(error)


def _calcular_KI_funcion_peso_angulo_exacto_A63(
    *,
    tipo_entalla: str,
    angulo_tabla_grados: float,
    a_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    sigma_x_MPa: Callable[[float], float],
    p_H_MPa: float,
    F_NR: float,
) -> dict:
    """Evalúa A.6-94/A.6-95 para una fila exacta de A.8."""
    p_H = _validar_finito_A63(
        "p_H_MPa", p_H_MPa, minimo=0.0, estricto=True
    )
    factor = _validar_finito_A63(
        "F_NR", F_NR, minimo=0.0, estricto=True
    )
    coef = calcular_coeficientes_funcion_peso_desde_tablas_A_6_A_8(
        tipo_entalla=tipo_entalla,
        angulo_flancos_2omega_grados=angulo_tabla_grados,
        a_mm=a_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
    )
    integral_sigma, error_sigma = _integrar_funcion_peso_A63(
        s_mm=s_mm,
        M_w=coef["M_w"],
        funcion=lambda x: float(sigma_x_MPa(x)) / factor,
    )
    integral_m, error_m = _integrar_funcion_peso_A63(
        s_mm=s_mm,
        M_w=coef["M_w"],
        funcion=lambda _x: 1.0,
    )
    KI_sigma_mm = integral_sigma
    KI_pH_mm = -p_H * integral_m
    conversion = math.sqrt(1000.0)
    return {
        "angulo_tabla_grados": float(angulo_tabla_grados),
        "s_mm": float(s_mm),
        "F_NR": factor,
        "KI_sigma_MPa_sqrt_mm": KI_sigma_mm,
        "KI_pH_MPa_sqrt_mm": KI_pH_mm,
        "residuo_KI_MPa_sqrt_mm": KI_sigma_mm + KI_pH_mm,
        "KI_sigma_MPa_sqrt_m": KI_sigma_mm / conversion,
        "KI_pH_MPa_sqrt_m": KI_pH_mm / conversion,
        "residuo_KI_MPa_sqrt_m": (
            (KI_sigma_mm + KI_pH_mm) / conversion
        ),
        "error_integracion_sigma": error_sigma,
        "error_integracion_m": error_m,
        "coeficientes_funcion_peso": coef,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-93 a A.6-95"
        ),
    }


def calcular_KI_funciones_peso_A_6_93_A_6_95(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
    a_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    b_mm: float | None = None,
    sigma_x_MPa: Callable[[float], float],
    p_H_MPa: float,
    F_NR: float = 1.0,
) -> dict:
    """Calcula ambos ``K_I`` dentro de los límites de la Tabla A.10."""
    if not callable(sigma_x_MPa):
        raise TypeError("sigma_x_MPa debe ser una función de x_mm.")
    limites = obtener_angulos_limite_tabla_A_8(
        tipo_entalla=tipo_entalla,
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
    )
    aplicabilidad = validar_limites_funciones_peso_tabla_A_10(
        tipo_entalla=limites["tipo_entalla"],
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
        a_mm=a_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        b_mm=b_mm,
    )
    if not aplicabilidad["cumple_limites_tabla_A_10"]:
        raise ValueError(
            "La geometría está fuera de la Tabla A.10: "
            f"{aplicabilidad['criterios_incumplidos']}."
        )
    inferior = _calcular_KI_funcion_peso_angulo_exacto_A63(
        tipo_entalla=limites["tipo_entalla"],
        angulo_tabla_grados=limites["angulo_inferior_grados"],
        a_mm=a_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        sigma_x_MPa=sigma_x_MPa,
        p_H_MPa=p_H_MPa,
        F_NR=F_NR,
    )
    if not limites["requiere_interpolar_resultados"]:
        return {
            **inferior,
            "detalle_angular": limites,
            "resultados_interpolados": False,
            "validacion_tabla_A_10": aplicabilidad,
        }
    superior = _calcular_KI_funcion_peso_angulo_exacto_A63(
        tipo_entalla=limites["tipo_entalla"],
        angulo_tabla_grados=limites["angulo_superior_grados"],
        a_mm=a_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        sigma_x_MPa=sigma_x_MPa,
        p_H_MPa=p_H_MPa,
        F_NR=F_NR,
    )
    fraccion = limites["fraccion_interpolacion"]

    def interpolar(clave: str) -> float:
        return (
            inferior[clave]
            + fraccion * (superior[clave] - inferior[clave])
        )

    return {
        "s_mm": float(s_mm),
        "F_NR": float(F_NR),
        "KI_sigma_MPa_sqrt_mm": interpolar(
            "KI_sigma_MPa_sqrt_mm"
        ),
        "KI_pH_MPa_sqrt_mm": interpolar(
            "KI_pH_MPa_sqrt_mm"
        ),
        "residuo_KI_MPa_sqrt_mm": interpolar(
            "residuo_KI_MPa_sqrt_mm"
        ),
        "KI_sigma_MPa_sqrt_m": interpolar(
            "KI_sigma_MPa_sqrt_m"
        ),
        "KI_pH_MPa_sqrt_m": interpolar(
            "KI_pH_MPa_sqrt_m"
        ),
        "residuo_KI_MPa_sqrt_m": interpolar(
            "residuo_KI_MPa_sqrt_m"
        ),
        "detalle_angular": limites,
        "resultado_angulo_inferior": inferior,
        "resultado_angulo_superior": superior,
        "resultados_interpolados": True,
        "coeficientes_A_8_interpolados": False,
        "validacion_tabla_A_10": aplicabilidad,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-93 a A.6-95 "
            "y A.6.3.5.5.6"
        ),
    }


def resolver_longitud_funciones_peso_A_6_93_A_6_95(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
    a_mm: float,
    rho_mm: float,
    w_mm: float,
    b_mm: float | None = None,
    sigma_x_MPa: Callable[[float], float],
    p_H_MPa: float,
    F_NR: float = 1.0,
    s_min_mm: float | None = None,
    s_max_mm: float | None = None,
) -> dict:
    """Resuelve ``K_I(s,sigma)+K_I(s,p_H)=0`` por Brent."""
    a = _validar_finito_A63(
        "a_mm", a_mm, minimo=0.0, estricto=True
    )
    w = _validar_finito_A63(
        "w_mm", w_mm, minimo=0.0, estricto=True
    )
    if a >= w:
        raise ValueError("Se requiere a < w.")
    tipo = _normalizar_tipo_entalla_tabla_A_8(tipo_entalla)
    categoria = "V-notch" if tipo == "V-notch" else "BPF"
    limites_A10 = LIMITES_TABLA_A_10[categoria]
    aplicabilidad_base = validar_limites_funciones_peso_tabla_A_10(
        tipo_entalla=tipo,
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
        a_mm=a,
        rho_mm=rho_mm,
        s_mm=0.0,
        w_mm=w,
        b_mm=b_mm,
    )
    if not aplicabilidad_base["cumple_limites_tabla_A_10"]:
        raise ValueError(
            "La geometría base está fuera de la Tabla A.10: "
            f"{aplicabilidad_base['criterios_incumplidos']}."
        )
    minimo = (
        max(w * 1.0e-9, 1.0e-10)
        if s_min_mm is None
        else float(s_min_mm)
    )
    maximo_fisico = (w - a) * (1.0 - 1.0e-9)
    maximo_normativo = min(
        maximo_fisico,
        limites_A10["s_sobre_w"][1] * w,
        limites_A10["s_sobre_a"][1] * a,
    )
    maximo = (
        maximo_normativo
        if s_max_mm is None
        else min(float(s_max_mm), maximo_normativo)
    )
    if minimo >= maximo:
        raise ValueError(
            "El intervalo de s es vacío dentro de la Tabla A.10."
        )
    if maximo > maximo_fisico:
        raise ValueError("A.6-87 requiere a+s_max_mm < w.")

    def residuo(s: float) -> float:
        return calcular_KI_funciones_peso_A_6_93_A_6_95(
            tipo_entalla=tipo_entalla,
            angulo_flancos_2omega_grados=(
                angulo_flancos_2omega_grados
            ),
            a_mm=a,
            rho_mm=rho_mm,
            s_mm=s,
            w_mm=w,
            b_mm=b_mm,
            sigma_x_MPa=sigma_x_MPa,
            p_H_MPa=p_H_MPa,
            F_NR=F_NR,
        )["residuo_KI_MPa_sqrt_m"]

    raiz, intervalo = _buscar_raiz_positiva_A63(
        residuo,
        minimo=minimo,
        maximo=maximo,
        puntos=180,
    )
    detalle = calcular_KI_funciones_peso_A_6_93_A_6_95(
        tipo_entalla=tipo_entalla,
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
        a_mm=a,
        rho_mm=rho_mm,
        s_mm=raiz,
        w_mm=w,
        b_mm=b_mm,
        sigma_x_MPa=sigma_x_MPa,
        p_H_MPa=p_H_MPa,
        F_NR=F_NR,
    )
    return {
        **detalle,
        "intervalo_raiz_mm": intervalo,
        "s_maximo_normativo_mm": maximo_normativo,
        "intervalo_limitado_por_tabla_A_10": (
            maximo_normativo < maximo_fisico
        ),
        "convergencia": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.5.5.3 / A.6-93 a A.6-95"
        ),
    }


def calcular_phi_desplazamiento_A_6_99_A_6_100(
    *,
    tipo_entalla: str,
    a_mm: float,
    rho_mm: float,
    s_prima_mm: float,
    coeficientes_tabla_A_9: Mapping[str, float] | None = None,
) -> dict:
    """Calcula ``phi(0,s')`` con selección automática de la Tabla A.9."""
    tipo = _normalizar_tipo_entalla_tabla_A_8(tipo_entalla)
    s_prima = _validar_finito_A63(
        "s_prima_mm", s_prima_mm, minimo=0.0
    )
    if tipo == "V-notch":
        return {
            "phi": 0.0,
            "tipo_entalla": tipo,
            "requiere_tabla_A_9": False,
            "referencia_normativa": "CSA N285.8-15 A.6-99",
        }
    coeficientes_normativos = obtener_coeficientes_tabla_A_9(tipo)
    if coeficientes_tabla_A_9 is None:
        coeficientes_tabla_A_9 = coeficientes_normativos
        seleccion_automatica = True
    else:
        seleccion_automatica = False
    requeridos = ("C1", "C2", "C3", "X1", "X2", "X3", "X4")
    faltantes = [
        clave for clave in requeridos
        if clave not in coeficientes_tabla_A_9
    ]
    if faltantes:
        raise KeyError(
            f"Faltan coeficientes de la Tabla A.9: {faltantes}."
        )
    valores = {
        clave: _validar_finito_A63(
            f"tabla_A_9.{clave}",
            coeficientes_tabla_A_9[clave],
        )
        for clave in requeridos
    }
    discrepancias = [
        clave
        for clave in requeridos
        if not math.isclose(
            valores[clave],
            coeficientes_normativos[clave],
            rel_tol=1.0e-12,
            abs_tol=1.0e-12,
        )
    ]
    if discrepancias:
        raise ValueError(
            "Los coeficientes suministrados no coinciden con la "
            f"Tabla A.9 para {tipo}: {discrepancias}."
        )
    a = _validar_finito_A63(
        "a_mm", a_mm, minimo=0.0, estricto=True
    )
    rho = _validar_finito_A63(
        "rho_mm", rho_mm, minimo=0.0, estricto=True
    )
    phi = (
        (a / rho) ** valores["X1"]
        * (s_prima / rho) ** valores["X2"]
        * (
            valores["C1"]
            + valores["C2"]
            * (s_prima / rho) ** valores["X3"]
            + valores["C3"]
            * (s_prima / rho) ** valores["X4"]
        )
    )
    return {
        "phi": phi,
        "tipo_entalla": tipo,
        "coeficientes_tabla_A_9": valores,
        "requiere_tabla_A_9": True,
        "seleccion_tabla_A_9_automatica": seleccion_automatica,
        "referencia_normativa": "CSA N285.8-15 A.6-100",
    }


def _calcular_vT_funcion_peso_angulo_exacto_A63(
    *,
    tipo_entalla: str,
    angulo_tabla_grados: float,
    a_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    sigma_x_MPa: Callable[[float], float],
    p_H_MPa: float,
    E_prima_MPa: float,
    F_NR: float,
    coeficientes_tabla_A_9: Mapping[str, float] | None,
) -> dict:
    """Integra A.6-97/A.6-98 para un ángulo exacto de A.8."""
    s = _validar_finito_A63(
        "s_mm", s_mm, minimo=0.0, estricto=True
    )
    E_prima = _validar_finito_A63(
        "E_prima_MPa",
        E_prima_MPa,
        minimo=0.0,
        estricto=True,
    )

    def integrar(componente: str) -> tuple[float, float]:
        def integrando(t: float) -> float:
            if t <= 1.0e-14:
                return 0.0
            s_prima = s * t**2
            detalle_KI = _calcular_KI_funcion_peso_angulo_exacto_A63(
                tipo_entalla=tipo_entalla,
                angulo_tabla_grados=angulo_tabla_grados,
                a_mm=a_mm,
                rho_mm=rho_mm,
                s_mm=s_prima,
                w_mm=w_mm,
                sigma_x_MPa=sigma_x_MPa,
                p_H_MPa=p_H_MPa,
                F_NR=F_NR,
            )
            M_w = detalle_KI[
                "coeficientes_funcion_peso"
            ]["M_w"]
            m_0 = calcular_funcion_peso_m_A_6_74(
                0.0,
                s_mm=s_prima,
                M_w=M_w,
            )
            phi = calcular_phi_desplazamiento_A_6_99_A_6_100(
                tipo_entalla=tipo_entalla,
                a_mm=a_mm,
                rho_mm=rho_mm,
                s_prima_mm=s_prima,
                coeficientes_tabla_A_9=coeficientes_tabla_A_9,
            )["phi"]
            KI = detalle_KI[componente]
            ds_dt = 2.0 * s * t
            return m_0 * KI * (1.0 + phi) * ds_dt

        return quad(
            integrando,
            0.0,
            1.0,
            epsabs=1.0e-9,
            epsrel=2.0e-7,
            limit=160,
        )

    integral_sigma, error_sigma = integrar(
        "KI_sigma_MPa_sqrt_mm"
    )
    integral_pH, error_pH = integrar(
        "KI_pH_MPa_sqrt_mm"
    )
    v_sigma_mm = 2.0 * integral_sigma / E_prima
    v_pH_mm = 2.0 * integral_pH / E_prima
    return {
        "angulo_tabla_grados": float(angulo_tabla_grados),
        "s_mm": s,
        "v_T_sigma_mm": v_sigma_mm,
        "v_T_pH_mm": v_pH_mm,
        "v_T_mm": v_sigma_mm + v_pH_mm,
        "error_integracion_v_sigma": error_sigma,
        "error_integracion_v_pH": error_pH,
        "referencia_normativa": (
            "CSA N285.8-15 A.6-96 a A.6-100"
        ),
    }


def calcular_desplazamiento_funciones_peso_A_6_96_A_6_100(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
    a_mm: float,
    rho_mm: float,
    s_mm: float,
    w_mm: float,
    b_mm: float | None = None,
    sigma_x_MPa: Callable[[float], float],
    p_H_MPa: float,
    E_prima_MPa: float,
    F_NR: float = 1.0,
    coeficientes_tabla_A_9: Mapping[str, float] | None = None,
) -> dict:
    """Calcula ``v_T`` e interpola desplazamientos, no coeficientes."""
    limites = obtener_angulos_limite_tabla_A_8(
        tipo_entalla=tipo_entalla,
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
    )
    aplicabilidad = validar_limites_funciones_peso_tabla_A_10(
        tipo_entalla=limites["tipo_entalla"],
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
        a_mm=a_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        b_mm=b_mm,
    )
    if not aplicabilidad["cumple_limites_tabla_A_10"]:
        raise ValueError(
            "La geometría está fuera de la Tabla A.10: "
            f"{aplicabilidad['criterios_incumplidos']}."
        )
    inferior = _calcular_vT_funcion_peso_angulo_exacto_A63(
        tipo_entalla=limites["tipo_entalla"],
        angulo_tabla_grados=limites["angulo_inferior_grados"],
        a_mm=a_mm,
        rho_mm=rho_mm,
        s_mm=s_mm,
        w_mm=w_mm,
        sigma_x_MPa=sigma_x_MPa,
        p_H_MPa=p_H_MPa,
        E_prima_MPa=E_prima_MPa,
        F_NR=F_NR,
        coeficientes_tabla_A_9=coeficientes_tabla_A_9,
    )
    if not limites["requiere_interpolar_resultados"]:
        resultado = inferior
        superior = None
        interpolado = False
    else:
        superior = _calcular_vT_funcion_peso_angulo_exacto_A63(
            tipo_entalla=limites["tipo_entalla"],
            angulo_tabla_grados=limites["angulo_superior_grados"],
            a_mm=a_mm,
            rho_mm=rho_mm,
            s_mm=s_mm,
            w_mm=w_mm,
            sigma_x_MPa=sigma_x_MPa,
            p_H_MPa=p_H_MPa,
            E_prima_MPa=E_prima_MPa,
            F_NR=F_NR,
            coeficientes_tabla_A_9=coeficientes_tabla_A_9,
        )
        f = limites["fraccion_interpolacion"]
        resultado = {
            clave: inferior[clave] + f * (
                superior[clave] - inferior[clave]
            )
            for clave in ("v_T_sigma_mm", "v_T_pH_mm", "v_T_mm")
        }
        resultado["s_mm"] = float(s_mm)
        interpolado = True
    v_T_mm = resultado["v_T_mm"]
    return {
        **resultado,
        "v_T_m": v_T_mm / 1000.0,
        "v_T_um": v_T_mm * 1000.0,
        "detalle_angular": limites,
        "resultado_angulo_inferior": inferior,
        "resultado_angulo_superior": superior,
        "resultados_interpolados": interpolado,
        "coeficientes_A_8_interpolados": False,
        "validacion_tabla_A_10": aplicabilidad,
        "tabla_A_9_integrada": True,
        "requiere_tabla_A_9_para_BPF": False,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.5.5.4 / A.6-96 a A.6-100"
        ),
    }


def evaluar_zona_proceso_funciones_peso_A_6_3_5_5(
    *,
    tipo_entalla: str,
    angulo_flancos_2omega_grados: float,
    a_mm: float,
    rho_mm: float,
    w_mm: float,
    b_mm: float | None = None,
    sigma_x_MPa: Callable[[float], float],
    p_H_MPa: float,
    E_MPa: float,
    nu: float,
    K_IH_MPa_sqrt_m: float,
    sigma_y_MPa: float,
    incluir_plasticidad: bool = False,
    incluir_creep: bool = False,
    F_NR: float = 1.0,
    coeficientes_tabla_A_9: Mapping[str, float] | None = None,
    s_min_mm: float | None = None,
    s_max_mm: float | None = None,
) -> dict:
    """Integra longitud, desplazamiento y aceptación de A.6.3.5.5."""
    E = _validar_finito_A63(
        "E_MPa", E_MPa, minimo=0.0, estricto=True
    )
    nu_val = _validar_finito_A63("nu", nu)
    if not -1.0 < nu_val < 0.5:
        raise ValueError("nu debe satisfacer -1 < nu < 0.5.")
    longitud = resolver_longitud_funciones_peso_A_6_93_A_6_95(
        tipo_entalla=tipo_entalla,
        angulo_flancos_2omega_grados=(
            angulo_flancos_2omega_grados
        ),
        a_mm=a_mm,
        rho_mm=rho_mm,
        w_mm=w_mm,
        b_mm=b_mm,
        sigma_x_MPa=sigma_x_MPa,
        p_H_MPa=p_H_MPa,
        F_NR=F_NR,
        s_min_mm=s_min_mm,
        s_max_mm=s_max_mm,
    )
    E_prima = E / (1.0 - nu_val**2)
    desplazamiento = (
        calcular_desplazamiento_funciones_peso_A_6_96_A_6_100(
            tipo_entalla=tipo_entalla,
            angulo_flancos_2omega_grados=(
                angulo_flancos_2omega_grados
            ),
            a_mm=a_mm,
            rho_mm=rho_mm,
            s_mm=longitud["s_mm"],
            w_mm=w_mm,
            b_mm=b_mm,
            sigma_x_MPa=sigma_x_MPa,
            p_H_MPa=p_H_MPa,
            E_prima_MPa=E_prima,
            F_NR=F_NR,
            coeficientes_tabla_A_9=coeficientes_tabla_A_9,
        )
    )
    C_v = calcular_C_v_peso_A_6_72_A_6_73(
        K_IH_MPa_sqrt_m=K_IH_MPa_sqrt_m,
        p_c_MPa=p_H_MPa,
        sigma_y_MPa=sigma_y_MPa,
        incluir_plasticidad=incluir_plasticidad,
        incluir_creep=incluir_creep,
    )
    v_c = calcular_v_c_A_6_32(
        K_IH_MPa_sqrt_m=K_IH_MPa_sqrt_m,
        E_MPa=E,
        nu=nu_val,
        p_c_MPa=p_H_MPa,
    )
    criterio = evaluar_criterio_zona_proceso_A_6_33(
        v_T_m=desplazamiento["v_T_m"],
        v_c_m=v_c["v_c_m"],
        C_v=C_v["C_v"],
    )
    return {
        "longitud_zona_proceso": longitud,
        "desplazamiento_zona_proceso": desplazamiento,
        "factor_desplazamiento": C_v,
        "desplazamiento_critico": v_c,
        "criterio_aceptacion": criterio,
        "F_NR": float(F_NR),
        "condicion_no_ratcheting": not math.isclose(F_NR, 1.0),
        "requiere_justificar_creep": incluir_creep,
        "validacion_tabla_A_10": (
            desplazamiento["validacion_tabla_A_10"]
        ),
        "requiere_verificar_limites_tabla_A_10": False,
        "limites_tabla_A_10_verificados": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.5.5"
        ),
    }


def evaluar_significancia_falla_secundaria_A_6_101(
    *,
    sigma_nth_NF_MPa: float,
    sigma_nth_F_MPa: float,
    profundidad_local_minima_mm: float | None = None,
    limite_reduccion: float = 0.05,
) -> dict:
    """Evalúa la reducción de tensión umbral por una falla secundaria."""
    sigma_NF = _validar_finito_A63(
        "sigma_nth_NF_MPa",
        sigma_nth_NF_MPa,
        minimo=0.0,
        estricto=True,
    )
    sigma_F = _validar_finito_A63(
        "sigma_nth_F_MPa",
        sigma_nth_F_MPa,
        minimo=0.0,
        estricto=True,
    )
    limite = _validar_finito_A63(
        "limite_reduccion",
        limite_reduccion,
        minimo=0.0,
        estricto=True,
    )
    reduccion = (sigma_NF - sigma_F) / sigma_NF
    significativa = reduccion >= limite
    if profundidad_local_minima_mm is not None:
        d_s = _validar_finito_A63(
            "profundidad_local_minima_mm",
            profundidad_local_minima_mm,
            minimo=0.0,
        )
    else:
        d_s = None
    return {
        "sigma_nth_NF_MPa": sigma_NF,
        "sigma_nth_F_MPa": sigma_F,
        "reduccion_fraccional": reduccion,
        "reduccion_porcentual": 100.0 * reduccion,
        "limite_reduccion": limite,
        "falla_secundaria_significativa": significativa,
        "d_s_mm": d_s if significativa else None,
        "requiere_d_s_si_significativa": significativa and d_s is None,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.5.6 / A.6-101"
        ),
    }


def evaluar_sobrecarga_region_hidrurada_A_6_102(
    *,
    sigma_oy_MPa: float,
    sigma_ocr_MPa: float,
    justificacion_no_fractura_region_hidrurada: bool = False,
) -> dict:
    """Evalúa ``sigma_oy < sigma_ocr`` para una sobrecarga hidrurada."""
    sigma_oy = _validar_finito_A63(
        "sigma_oy_MPa", sigma_oy_MPa, minimo=0.0
    )
    sigma_ocr = _validar_finito_A63(
        "sigma_ocr_MPa",
        sigma_ocr_MPa,
        minimo=0.0,
        estricto=True,
    )
    if not isinstance(justificacion_no_fractura_region_hidrurada, bool):
        raise TypeError(
            "justificacion_no_fractura_region_hidrurada debe ser bool."
        )
    cumple_tension = sigma_oy < sigma_ocr
    return {
        "sigma_oy_MPa": sigma_oy,
        "sigma_ocr_MPa": sigma_ocr,
        "margen_MPa": sigma_ocr - sigma_oy,
        "cumple_desigualdad_A_6_102": cumple_tension,
        "justificacion_no_fractura_region_hidrurada": (
            justificacion_no_fractura_region_hidrurada
        ),
        "cumple_prevencion_iniciacion_sobrecarga": (
            cumple_tension
            and justificacion_no_fractura_region_hidrurada
        ),
        "sigma_ocr_debe_calcularse_segun_D_5_4": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.3.6 / A.6-102"
        ),
    }
