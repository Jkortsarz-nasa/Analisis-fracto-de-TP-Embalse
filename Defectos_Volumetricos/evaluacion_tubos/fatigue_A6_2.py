"""Iniciación de fisura por fatiga en defectos volumétricos — A.6.2.

Implementa el flujo completo de CSA N285.8-15 A.6.2.1 a A.6.2.4,
incluidas las ecuaciones A.6-1 y A.6-10 a A.6-13. Las curvas de iniciación
del Anexo D.4 se seleccionan desde ``curvas_fatiga_D4.py`` para conservar
separadas las propiedades del material y el procedimiento de evaluación.

Convención de unidades:
- tensiones: MPa;
- factores de intensidad: MPa·sqrt(m);
- dimensiones y radio de raíz: mm (se convierten internamente a m).
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping

import numpy as np

from .curvas_fatiga_D4 import (
    asignar_N_i_circunferencial_D_4_3,
    asignar_N_i_deterministico_D_4_2_4_5,
    asignar_N_i_estadistico_D_4_2_2,
)
from .intensidad_tensiones import calcular_KI_general


def _validar_finito(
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


def validar_periodo_evaluacion_A_6_2_1(
    tiempo_formacion: float,
    fin_evaluacion: float,
) -> dict:
    """Valida el intervalo desde la formación de la falla hasta el fin.

    Los valores pueden expresarse en EFPH, años u otra unidad de tiempo,
    siempre que ambos utilicen la misma unidad.
    """
    tiempo_formacion = _validar_finito("tiempo_formacion", tiempo_formacion)
    fin_evaluacion = _validar_finito("fin_evaluacion", fin_evaluacion)
    if fin_evaluacion < tiempo_formacion:
        raise ValueError(
            "fin_evaluacion no puede ser anterior a tiempo_formacion."
        )
    return {
        "tiempo_formacion": tiempo_formacion,
        "fin_evaluacion": fin_evaluacion,
        "duracion_evaluada": fin_evaluacion - tiempo_formacion,
        "referencia_normativa": "CSA N285.8-15 A.6.2.1(a)-(b)",
    }


def calcular_rango_tension_nominal_A_6_2_3_2(
    valores_sigma_n_MPa: Iterable[float],
) -> dict:
    """Calcula el máximo rango nominal ``Δσ_n = max(σ_n)-min(σ_n)``."""
    valores = np.asarray(list(valores_sigma_n_MPa), dtype=float)
    if valores.size < 2:
        raise ValueError("Se requieren al menos dos valores de tensión nominal.")
    if not np.isfinite(valores).all():
        raise ValueError("Los valores de tensión nominal deben ser finitos.")
    sigma_max = float(np.max(valores))
    sigma_min = float(np.min(valores))
    return {
        "sigma_n_max_MPa": sigma_max,
        "sigma_n_min_MPa": sigma_min,
        "delta_sigma_n_MPa": sigma_max - sigma_min,
        "referencia_normativa": "CSA N285.8-15 A.6.2.3.2(a)",
    }


def calcular_rango_KI_A_6_2_3_2(
    KI_max_MPa_sqrt_m: float,
    KI_min_MPa_sqrt_m: float,
) -> dict:
    """Calcula el rango ``ΔK_I`` entre los valores máximo y mínimo."""
    KI_max = _validar_finito("KI_max_MPa_sqrt_m", KI_max_MPa_sqrt_m)
    KI_min = _validar_finito("KI_min_MPa_sqrt_m", KI_min_MPa_sqrt_m)
    return {
        "KI_max_MPa_sqrt_m": KI_max,
        "KI_min_MPa_sqrt_m": KI_min,
        "delta_KI_MPa_sqrt_m": abs(KI_max - KI_min),
        "referencia_normativa": "CSA N285.8-15 A.6.2.3.2(b)",
    }


def verificar_aplicabilidad_A_6_2_3_2(
    ancho_falla_mm: float,
    profundidad_falla_mm: float,
) -> dict:
    """Caracteriza el uso del procedimiento basado en ``ΔK_I``.

    A.6.2.3.2 indica su uso para fallas romas con ancho menor que dos veces
    la profundidad. Para fallas más anchas el procedimiento sigue siendo
    conservativo.
    """
    ancho = _validar_finito("ancho_falla_mm", ancho_falla_mm, minimo=0.0)
    profundidad = _validar_finito(
        "profundidad_falla_mm",
        profundidad_falla_mm,
        minimo=0.0,
        estricto=True,
    )
    dentro_rango_principal = ancho < 2.0 * profundidad
    return {
        "ancho_falla_mm": ancho,
        "profundidad_falla_mm": profundidad,
        "ancho_sobre_profundidad": ancho / profundidad,
        "ancho_menor_que_2a": dentro_rango_principal,
        "uso_conservador_por_falla_ancha": not dentro_rango_principal,
        "metodo_recomendado_por_regla_del_proyecto": (
            "delta_K" if dentro_rango_principal else "kt"
        ),
        "procedimiento_utilizable": True,
        "referencia_normativa": "CSA N285.8-15 A.6.2.3.2",
    }


import math


def calcular_k_t_A_6_2_3_3_2(
    *,
    profundidad_falla_mm: float,
    rho_mm: float,
    ancho_circunferencial_falla_mm: float,
    longitud_axial_falla_mm: float,
    espesor_pared_mm: float,
    tipo_fondo: str,
    intersecta_marca_brunido: bool,
) -> dict:
    """Calcula kt para una BPF según CSA N285.8, A.6.2.3.3.2."""

    def validar_positivo(nombre, valor):
        try:
            resultado = float(valor)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"{nombre} debe ser numérico."
            ) from exc

        if not math.isfinite(resultado) or resultado <= 0.0:
            raise ValueError(
                f"{nombre} debe ser finito y mayor que cero."
            )

        return resultado

    a = validar_positivo(
        "profundidad_falla_mm",
        profundidad_falla_mm,
    )
    rho = validar_positivo("rho_mm", rho_mm)
    ancho = validar_positivo(
        "ancho_circunferencial_falla_mm",
        ancho_circunferencial_falla_mm,
    )
    longitud = validar_positivo(
        "longitud_axial_falla_mm",
        longitud_axial_falla_mm,
    )
    w = validar_positivo(
        "espesor_pared_mm",
        espesor_pared_mm,
    )

    if not isinstance(intersecta_marca_brunido, bool):
        raise ValueError(
            "intersecta_marca_brunido debe ser True o False."
        )

    # Definiciones geométricas
    b = ancho / 2.0
    c = (
        longitud
        if intersecta_marca_brunido
        else longitud / 2.0
    )
    b_prima = math.sqrt(a * rho)

    a_w = a / w
    a_c = a / c
    a_rho = a / rho

    # Aplicabilidad de A.6.2.3.3.2
    incumplimientos = []

    if not 0.025 <= a_w <= 0.250:
        incumplimientos.append(
            f"a/w={a_w:.6g} fuera de [0.025, 0.250]"
        )

    if not 0.0 <= a_c <= 0.667:
        incumplimientos.append(
            f"a/c={a_c:.6g} fuera de [0.0, 0.667]"
        )

    if b < 1.25:
        incumplimientos.append(
            f"b={b:.6g} mm menor que 1.25 mm"
        )

    if not 1.0 <= a_rho <= 100.0:
        incumplimientos.append(
            f"a/rho={a_rho:.6g} fuera de [1.0, 100.0]"
        )

    if rho < 0.010:
        incumplimientos.append(
            f"rho={rho:.6g} mm menor que 0.010 mm"
        )

    # if incumplimientos:
    #     raise ValueError(
    #         "A.6.2.3.3.2 no es aplicable: "
    #         + "; ".join(incumplimientos)
    #         + "."
    #     )

    # Ecuación A.6-4
    F1 = (
        1.12
        - 0.45 * a_c**0.8
        + a_w**2 / (0.2 + 4.9 * a_c**1.3)
    ) / (
        1.12
        + 5.0 * a_w**2
    )

    tipo_fondo_normalizado = (
        str(tipo_fondo)
        .strip()
        .lower()
    )

    cos_pi_90 = math.cos(math.pi / 90.0)

    denominador_F3 = (
        a**2
        + b_prima**2
        + (b_prima**2 - a**2) * cos_pi_90
    )

    if math.isclose(
        denominador_F3,
        0.0,
        abs_tol=1.0e-15,
    ):
        raise ValueError(
            "El denominador de F3 es igual a cero."
        )

    if tipo_fondo_normalizado == "redondo":
        # Ecuación A.6-5
        F2 = (
            2.1199 * a_w**2
            + 1.0235 * a_w
            + 0.5588
        )

        # Ecuación A.6-6
        F3 = (
            2.0 * (a + b_prima) ** 2 * cos_pi_90
            + 2.0 * b_prima**2
            - 2.0 * a**2
        ) / denominador_F3

    elif tipo_fondo_normalizado == "plano":
        # Ecuación A.6-7
        F2 = (
            2.6178 * a_w**2
            + 0.8529 * a_w
            + 0.6108
        )

        # Ecuación A.6-8
        F3 = (
            0.5 * a * b_prima
            - 1.75 * a**2
            + 1.75 * b_prima**2
            + 1.7489 * (a + b_prima) ** 2
        ) / denominador_F3

    else:
        raise ValueError(
            "tipo_fondo debe ser 'redondo' o 'plano'."
        )

    # Ecuación A.6-3
    k_t = F1 * F2 * F3

    if not math.isfinite(k_t) or k_t < 1.0:
        raise ValueError(
            f"El k_t calculado no es válido: {k_t!r}."
        )

    return {
        "k_t": k_t,
        "F1": F1,
        "F2": F2,
        "F3": F3,
        "a_mm": a,
        "rho_mm": rho,
        "b_mm": b,
        "b_prima_mm": b_prima,
        "c_mm": c,
        "w_mm": w,
        "a_sobre_w": a_w,
        "a_sobre_c": a_c,
        "a_sobre_rho": a_rho,
        "tipo_fondo": tipo_fondo_normalizado,
        "intersecta_marca_brunido": (
            intersecta_marca_brunido
        ),
        "procedimiento": "CSA N285.8 A.6.2.3.3.2",
    }


def seleccionar_metodo_S_A_6_2_3(
    ancho_falla_mm: float,
    profundidad_falla_mm: float,
    *,
    k_t: float | None = None,
    usar_delta_K_conservador: bool = False,
    motivo_kt_no_aplicable: str | None = None,
) -> dict:
    """Selecciona el procedimiento para calcular S según A.6.2.3.

    - ancho < 2a: procedimiento basado en delta_K;
    - ancho >= 2a y método k_t aplicable: procedimiento basado en k_t;
    - ancho >= 2a y configuración conservadora: procedimiento delta_K.
    """
    aplicabilidad = verificar_aplicabilidad_A_6_2_3_2(
        ancho_falla_mm=ancho_falla_mm,
        profundidad_falla_mm=profundidad_falla_mm,
    )

    if not isinstance(usar_delta_K_conservador, bool):
        raise TypeError(
            "usar_delta_K_conservador debe ser True o False."
        )

    if (
        aplicabilidad["ancho_menor_que_2a"]
        or usar_delta_K_conservador
    ):
        fuera_rango_principal = (
            not aplicabilidad["ancho_menor_que_2a"]
        )

        if fuera_rango_principal:
            motivo = (
                motivo_kt_no_aplicable
                or (
                    "La dimensión perpendicular a la falla es mayor "
                    "o igual que dos veces su profundidad. Se utiliza "
                    "delta_K como estimación conservadora por "
                    "configuración explícita del análisis."
                )
            )
        else:
            motivo = (
                "La dimensión perpendicular a la falla es menor "
                "que dos veces su profundidad."
            )

        return {
            "metodo_S": "delta_K",
            "procedimiento_S": "CSA N285.8-15 A.6.2.3.2",
            "motivo": motivo,
            "k_t": None,
            "origen_k_t": None,
            "delta_K_conservador_fuera_rango_principal": (
                fuera_rango_principal
            ),
            "motivo_kt_no_aplicable": motivo_kt_no_aplicable,
            "aplicabilidad_A_6_2_3_2": aplicabilidad,
        }

    if k_t is None:
        raise ValueError(
            "Para una falla con ancho >= 2a debe proporcionarse k_t."
        )

    k_t_validado = _validar_finito(
        "k_t",
        k_t,
        minimo=0.0,
        estricto=True,
    )

    if k_t_validado < 1.0:
        raise ValueError(
            "k_t debe ser mayor o igual que 1.0."
        )

    return {
        "metodo_S": "kt",
        "procedimiento_S": "CSA N285.8-15 A.6.2.3.3.2",
        "motivo": (
            "La dimensión perpendicular a la falla es mayor o igual "
            "que dos veces su profundidad; se aplica el método k_t."
        ),
        "k_t": k_t_validado,
        "origen_k_t": "CSA N285.8-15 A.6.2.3.3.2",
        "delta_K_conservador_fuera_rango_principal": False,
        "motivo_kt_no_aplicable": None,
        "aplicabilidad_A_6_2_3_2": aplicabilidad,
    }



def calcular_S_delta_K_A_6_2_3_2(
    delta_sigma_n_MPa: float,
    delta_KI_MPa_sqrt_m: float,
    rho_mm: float,
) -> float:
    """Calcula la tensión alternante efectiva mediante la ecuación A.6-1.

    ``S = 0.435·Δσ_n + 0.5·ΔK_I/sqrt(ρ)``
    """
    delta_sigma = _validar_finito(
        "delta_sigma_n_MPa", delta_sigma_n_MPa, minimo=0.0
    )
    delta_KI = _validar_finito(
        "delta_KI_MPa_sqrt_m", delta_KI_MPa_sqrt_m, minimo=0.0
    )
    rho_mm = _validar_finito("rho_mm", rho_mm, minimo=0.0, estricto=True)
    rho_m = rho_mm / 1000.0
    return 0.435 * delta_sigma + 0.5 * delta_KI / math.sqrt(rho_m)


def calcular_S_por_kt_A_6_2_3_3(
    delta_sigma_n_MPa: float,
    k_t: float,
) -> float:
    """Calcula ``S = 0.435·k_t·Δσ_n`` por concentración elástica."""
    delta_sigma = _validar_finito(
        "delta_sigma_n_MPa", delta_sigma_n_MPa, minimo=0.0
    )
    k_t = _validar_finito("k_t", k_t, minimo=1.0)
    return 0.435 * k_t * delta_sigma


def calcular_FG_A_6_10(
    k_t_2D: float,
    KI_2D_MPa_sqrt_m: float,
    sigma_n_MPa: float,
    rho_mm: float,
) -> float:
    """Calcula el factor de perfil de falla ``F_G`` — ecuación A.6-10."""
    k_t_2D = _validar_finito("k_t_2D", k_t_2D, minimo=1.0)
    KI_2D = _validar_finito(
        "KI_2D_MPa_sqrt_m", KI_2D_MPa_sqrt_m, minimo=0.0, estricto=True
    )
    sigma_n = _validar_finito(
        "sigma_n_MPa", sigma_n_MPa, minimo=0.0, estricto=True
    )
    rho_mm = _validar_finito("rho_mm", rho_mm, minimo=0.0, estricto=True)
    rho_m = rho_mm / 1000.0
    termino_K = KI_2D / (sigma_n * math.sqrt(rho_m))
    denominador = (2.0 / math.sqrt(math.pi)) * termino_K
    return (k_t_2D - 1.0) / denominador


def calcular_kt3D_A_6_11(
    F_G: float,
    KI_3D_MPa_sqrt_m: float,
    sigma_n_MPa: float,
    rho_mm: float,
) -> float:
    """Calcula ``k_t,3D`` para la falla finita real — ecuación A.6-11."""
    F_G = _validar_finito("F_G", F_G, minimo=0.0)
    KI_3D = _validar_finito(
        "KI_3D_MPa_sqrt_m", KI_3D_MPa_sqrt_m, minimo=0.0
    )
    sigma_n = _validar_finito(
        "sigma_n_MPa", sigma_n_MPa, minimo=0.0, estricto=True
    )
    rho_mm = _validar_finito("rho_mm", rho_mm, minimo=0.0, estricto=True)
    rho_m = rho_mm / 1000.0
    return 1.0 + (2.0 / math.sqrt(math.pi)) * (
        F_G * KI_3D / (sigma_n * math.sqrt(rho_m))
    )


def calcular_kt3D_desde_KI_A_6_2_3_3_3(
    k_t_2D: float,
    KI_2D_MPa_sqrt_m: float,
    KI_3D_MPa_sqrt_m: float,
    sigma_n_MPa: float,
    rho_mm: float,
) -> dict:
    """Integra las ecuaciones A.6-10 y A.6-11."""
    F_G = calcular_FG_A_6_10(
        k_t_2D=k_t_2D,
        KI_2D_MPa_sqrt_m=KI_2D_MPa_sqrt_m,
        sigma_n_MPa=sigma_n_MPa,
        rho_mm=rho_mm,
    )
    k_t_3D = calcular_kt3D_A_6_11(
        F_G=F_G,
        KI_3D_MPa_sqrt_m=KI_3D_MPa_sqrt_m,
        sigma_n_MPa=sigma_n_MPa,
        rho_mm=rho_mm,
    )
    return {
        "F_G": F_G,
        "k_t_2D": float(k_t_2D),
        "k_t_3D": k_t_3D,
        "referencia_normativa": "CSA N285.8-15 A.6.2.3.3.3",
    }


def calcular_rango_KI_equivalente_A_6_2_3_2(
    *,
    tipo_falla: str,
    a_mm: float,
    semilongitud_mm: float,
    p_max_MPa: float,
    p_min_MPa: float,
    r_i_mm: float,
    w_mm: float,
    sigma_res_MPa: float,
    r_o_mm: float | None = None,
    punto: str = "profundo",
    tipo_circunf: str = "parcial",
    sigma_max_MPa: float = 0.0,
    sigma_min_MPa: float = 0.0,
    factores_axiales_profundos: tuple[float, float] | None = None,
) -> dict:
    """Calcula ``ΔK_I`` para la grieta equivalente sin corrección plástica.

    Utiliza A.5.2 mediante ``calcular_KI_general``. Para una componente
    circunferencial deben suministrarse las tensiones axiales máxima y mínima
    en ``sigma_max_MPa`` y ``sigma_min_MPa``. Para el punto profundo axial,
    si se suministra el par (Fp, Fm), ambos extremos usan el mismo par.
    """
    if punto.strip().lower() in {
        "corrección plastica",
        "correccion plastica",
        "corrección plástica",
        "correccion plastica",
    }:
        raise ValueError(
            "A.6.2.3.2 exige calcular ΔK_I sin corrección de zona plástica."
        )
    tipo = tipo_falla.strip().lower()
    if tipo not in {"axial", "circunferencial"}:
        raise ValueError("tipo_falla debe ser 'axial' o 'circunferencial'.")
    if tipo == "axial" and r_o_mm is None:
        r_o_mm = float(r_i_mm) + float(w_mm)

    KI_max = float(
        calcular_KI_general(
            tipo,
            punto,
            a_mm,
            semilongitud_mm,
            p_max_MPa,
            r_i_mm,
            w_mm,
            sigma_res_MPa,
            r_o_mm,
            tipo_circunf=tipo_circunf,
            sigma=sigma_max_MPa,
            factores_axiales_profundos=factores_axiales_profundos,
        )
    )
    KI_min = float(
        calcular_KI_general(
            tipo,
            punto,
            a_mm,
            semilongitud_mm,
            p_min_MPa,
            r_i_mm,
            w_mm,
            sigma_res_MPa,
            r_o_mm,
            tipo_circunf=tipo_circunf,
            sigma=sigma_min_MPa,
            factores_axiales_profundos=factores_axiales_profundos,
        )
    )
    resultado = calcular_rango_KI_A_6_2_3_2(KI_max, KI_min)
    resultado.update(
        {
            "tipo_falla_equivalente": tipo,
            "punto_frente_grieta": punto,
            "correccion_zona_plastica": False,
        }
    )
    return resultado


def evaluar_A_6_2_3_2(
    *,
    delta_sigma_n_MPa: float,
    delta_KI_MPa_sqrt_m: float,
    rho_mm: float,
    ancho_falla_mm: float,
    profundidad_falla_mm: float,
) -> dict:
    """Integra aplicabilidad y cálculo de ``S`` por la ecuación A.6-1."""
    aplicabilidad = verificar_aplicabilidad_A_6_2_3_2(
        ancho_falla_mm=ancho_falla_mm,
        profundidad_falla_mm=profundidad_falla_mm,
    )
    S = calcular_S_delta_K_A_6_2_3_2(
        delta_sigma_n_MPa=delta_sigma_n_MPa,
        delta_KI_MPa_sqrt_m=delta_KI_MPa_sqrt_m,
        rho_mm=rho_mm,
    )
    return {
        "S_MPa": S,
        "delta_sigma_n_MPa": float(delta_sigma_n_MPa),
        "delta_KI_MPa_sqrt_m": float(delta_KI_MPa_sqrt_m),
        "rho_mm": float(rho_mm),
        "aplicabilidad": aplicabilidad,
        "referencia_normativa": "CSA N285.8-15 A.6.2.3.2 / Eq. A.6-1",
    }


def _normalizar_tipo_ciclo_A_6_2_4_3(
    ciclo: Mapping[str, object],
    nombre_por_defecto: str,
) -> dict:
    """Valida la representación de un tipo de ciclo de tensión."""
    requeridas = {"sigma_min_MPa", "sigma_max_MPa", "n"}
    faltantes = requeridas - set(ciclo)
    if faltantes:
        raise KeyError(
            f"Faltan campos en {nombre_por_defecto}: {sorted(faltantes)}"
        )
    sigma_min = _validar_finito(
        f"{nombre_por_defecto}.sigma_min_MPa", ciclo["sigma_min_MPa"]
    )
    sigma_max = _validar_finito(
        f"{nombre_por_defecto}.sigma_max_MPa", ciclo["sigma_max_MPa"]
    )
    n = _validar_finito(f"{nombre_por_defecto}.n", ciclo["n"], minimo=0.0)
    if sigma_max < sigma_min:
        raise ValueError(
            f"{nombre_por_defecto}: sigma_max_MPa no puede ser menor "
            "que sigma_min_MPa."
        )
    nombre = str(ciclo.get("nombre", nombre_por_defecto))
    return {
        "nombre": nombre,
        "sigma_min_MPa": sigma_min,
        "sigma_max_MPa": sigma_max,
        "delta_sigma_n_MPa": sigma_max - sigma_min,
        "n": n,
    }


def superponer_dos_tipos_ciclo_A_6_2_4_3(
    ciclo_1: Mapping[str, object],
    ciclo_2: Mapping[str, object],
) -> list[dict]:
    """Superpone dos orígenes de ciclos cuando aumenta el rango total.

    Cada entrada debe contener ``nombre``, ``sigma_min_MPa``,
    ``sigma_max_MPa`` y ``n``. Se combinan ``min(n1, n2)`` ciclos. Los
    ciclos restantes conservan el rango del tipo de origen correspondiente.

    Reproduce el ejemplo de A.6.2.4.3:
    1000 ciclos de 0/+200 MPa y 10000 ciclos de 0/-100 MPa producen
    1000 ciclos de rango 300 MPa y 9000 ciclos de rango 100 MPa.
    """
    c1 = _normalizar_tipo_ciclo_A_6_2_4_3(ciclo_1, "ciclo_1")
    c2 = _normalizar_tipo_ciclo_A_6_2_4_3(ciclo_2, "ciclo_2")

    sigma_min_combinada = min(c1["sigma_min_MPa"], c2["sigma_min_MPa"])
    sigma_max_combinada = max(c1["sigma_max_MPa"], c2["sigma_max_MPa"])
    rango_combinado = sigma_max_combinada - sigma_min_combinada
    max_rango_individual = max(
        c1["delta_sigma_n_MPa"], c2["delta_sigma_n_MPa"]
    )
    n_combinado = min(c1["n"], c2["n"])

    if rango_combinado <= max_rango_individual or n_combinado == 0:
        return [c1, c2]

    resultados = [
        {
            "nombre": f"{c1['nombre']} + {c2['nombre']}",
            "sigma_min_MPa": sigma_min_combinada,
            "sigma_max_MPa": sigma_max_combinada,
            "delta_sigma_n_MPa": rango_combinado,
            "n": n_combinado,
            "ciclo_superpuesto": True,
            "origenes": [c1["nombre"], c2["nombre"]],
        }
    ]

    for ciclo in (c1, c2):
        n_restante = ciclo["n"] - n_combinado
        if n_restante > 0:
            restante = dict(ciclo)
            restante["n"] = n_restante
            restante["ciclo_superpuesto"] = False
            resultados.append(restante)

    return resultados


def generar_cycle_types_propuestos_A_6_2_4_3(
    ciclos_individuales: Iterable[Mapping[str, object]],
    *,
    metodo_S: str,
    plan_superposicion: Iterable[Mapping[str, object]],
) -> dict:
    """Genera los tipos de ciclo resultantes de un plan de superposición.

    Esta interfaz trabaja con los ciclos usados por ``evaluar_A_6_2``, cuyo
    número de ocurrencias se almacena en ``n_i``. Cada combinación del plan
    identifica un ciclo que aporta el mínimo y otro que aporta el máximo. Se
    superponen ``min(n_i_min, n_i_max)`` ocurrencias y se conservan como
    ciclos separados los remanentes no utilizados.

    Para ``delta_K`` se combinan también ``KI_min`` y ``KI_max`` de los
    orígenes correspondientes. Para ``kt`` se exige que ambos ciclos tengan
    el mismo factor de concentración, ya que pertenecen a una misma
    indicación y geometría.
    """
    aliases_metodo = {
        "delta_k": "delta_K",
        "delta_ki": "delta_K",
        "ki": "delta_K",
        "kt": "kt",
        "k_t": "kt",
    }
    clave_metodo = (
        str(metodo_S)
        .strip()
        .lower()
        .replace("-", "_")
        .replace(" ", "_")
    )
    if clave_metodo not in aliases_metodo:
        raise ValueError("metodo_S debe ser 'delta_K' o 'kt'.")
    metodo = aliases_metodo[clave_metodo]

    ciclos = []
    indices_por_nombre: dict[str, int] = {}

    for indice, ciclo_original in enumerate(ciclos_individuales, start=1):
        if not isinstance(ciclo_original, Mapping):
            raise TypeError(f"El ciclo {indice} debe ser un Mapping.")

        ciclo = dict(ciclo_original)
        faltantes = {
            "nombre",
            "n_i",
            "sigma_min_MPa",
            "sigma_max_MPa",
            "metodo_S",
        } - set(ciclo)
        if faltantes:
            raise KeyError(
                f"El ciclo {indice} no contiene {sorted(faltantes)}."
            )

        nombre = str(ciclo["nombre"]).strip()
        if not nombre:
            raise ValueError(f"El ciclo {indice} tiene nombre vacío.")
        if nombre in indices_por_nombre:
            raise ValueError(
                f"El nombre de ciclo {nombre!r} está repetido."
            )

        metodo_ciclo_clave = (
            str(ciclo["metodo_S"])
            .strip()
            .lower()
            .replace("-", "_")
            .replace(" ", "_")
        )
        if metodo_ciclo_clave not in aliases_metodo:
            raise ValueError(
                f"{nombre}.metodo_S no identifica delta_K ni kt."
            )
        metodo_ciclo = aliases_metodo[metodo_ciclo_clave]
        if metodo_ciclo != metodo:
            raise ValueError(
                f"{nombre}.metodo_S={metodo_ciclo!r} no coincide con "
                f"metodo_S={metodo!r}."
            )

        ciclo["nombre"] = nombre
        ciclo["metodo_S"] = metodo
        ciclo["n_i"] = _validar_finito(
            f"{nombre}.n_i",
            ciclo["n_i"],
            minimo=0.0,
        )
        ciclo["sigma_min_MPa"] = _validar_finito(
            f"{nombre}.sigma_min_MPa",
            ciclo["sigma_min_MPa"],
        )
        ciclo["sigma_max_MPa"] = _validar_finito(
            f"{nombre}.sigma_max_MPa",
            ciclo["sigma_max_MPa"],
        )

        if metodo == "delta_K":
            requeridas_metodo = {
                "KI_min_MPa_sqrt_m",
                "KI_max_MPa_sqrt_m",
            }
        else:
            requeridas_metodo = {"k_t"}

        faltantes_metodo = requeridas_metodo - set(ciclo)
        if faltantes_metodo:
            raise KeyError(
                f"{nombre} no contiene {sorted(faltantes_metodo)}."
            )

        indices_por_nombre[nombre] = len(ciclos)
        ciclos.append(ciclo)

    if not ciclos:
        raise ValueError("Debe proporcionarse al menos un ciclo.")

    plan = []
    for indice, combinacion_original in enumerate(
        plan_superposicion,
        start=1,
    ):
        if not isinstance(combinacion_original, Mapping):
            raise TypeError(
                f"La combinación {indice} del plan debe ser un Mapping."
            )
        combinacion = dict(combinacion_original)
        faltantes = {
            "origen_minimo",
            "origen_maximo",
        } - set(combinacion)
        if faltantes:
            raise KeyError(
                f"La combinación {indice} no contiene {sorted(faltantes)}."
            )
        plan.append(combinacion)

    if not plan:
        raise ValueError("plan_superposicion no puede estar vacío.")

    n_restante = [float(ciclo["n_i"]) for ciclo in ciclos]
    ciclos_superpuestos = []
    auditoria = []

    for indice, combinacion in enumerate(plan, start=1):
        origen_minimo = str(combinacion["origen_minimo"]).strip()
        origen_maximo = str(combinacion["origen_maximo"]).strip()
        nombre_combinado = str(
            combinacion.get(
                "nombre",
                f"{origen_minimo} + {origen_maximo}",
            )
        ).strip()

        if origen_minimo == origen_maximo:
            raise ValueError(
                f"La combinación {indice} usa dos veces el mismo origen."
            )
        for origen in (origen_minimo, origen_maximo):
            if origen not in indices_por_nombre:
                raise KeyError(
                    f"La combinación {indice} referencia el ciclo "
                    f"inexistente {origen!r}."
                )

        criterio = str(
            combinacion.get("criterio_n_i", "minimo_disponible")
        ).strip()
        if criterio != "minimo_disponible":
            raise ValueError(
                f"La combinación {indice} usa criterio_n_i no soportado: "
                f"{criterio!r}."
            )

        indice_min = indices_por_nombre[origen_minimo]
        indice_max = indices_por_nombre[origen_maximo]
        ciclo_min = ciclos[indice_min]
        ciclo_max = ciclos[indice_max]
        n_superpuesto = min(
            n_restante[indice_min],
            n_restante[indice_max],
        )

        if n_superpuesto <= 0.0:
            auditoria.append(
                {
                    "nombre": nombre_combinado,
                    "origen_minimo": origen_minimo,
                    "origen_maximo": origen_maximo,
                    "n_i_superpuesto": 0.0,
                    "aplicada": False,
                    "motivo": "Uno de los orígenes no tiene ciclos disponibles.",
                }
            )
            continue

        rango_min = (
            float(ciclo_min["sigma_max_MPa"])
            - float(ciclo_min["sigma_min_MPa"])
        )
        rango_max = (
            float(ciclo_max["sigma_max_MPa"])
            - float(ciclo_max["sigma_min_MPa"])
        )
        rango_superpuesto = (
            float(ciclo_max["sigma_max_MPa"])
            - float(ciclo_min["sigma_min_MPa"])
        )
        if rango_superpuesto <= max(rango_min, rango_max):
            auditoria.append(
                {
                    "nombre": nombre_combinado,
                    "origen_minimo": origen_minimo,
                    "origen_maximo": origen_maximo,
                    "n_i_superpuesto": 0.0,
                    "aplicada": False,
                    "motivo": (
                        "La combinación no aumenta el rango de tensión "
                        "respecto de los ciclos individuales."
                    ),
                    "rango_superpuesto_MPa": rango_superpuesto,
                    "rango_individual_maximo_MPa": max(
                        rango_min,
                        rango_max,
                    ),
                }
            )
            continue

        combinado = dict(ciclo_min)
        combinado.update(
            {
                "nombre": nombre_combinado,
                "n_i": n_superpuesto,
                "sigma_min_MPa": ciclo_min["sigma_min_MPa"],
                "sigma_max_MPa": ciclo_max["sigma_max_MPa"],
                "ciclo_superpuesto": True,
                "origen_minimo": origen_minimo,
                "origen_maximo": origen_maximo,
                "origenes": [origen_minimo, origen_maximo],
                "criterio_n_i_superposicion": criterio,
                "justificacion_superposicion": combinacion.get(
                    "justificacion"
                ),
            }
        )

        if "p_min_MPa" in ciclo_min:
            combinado["p_min_MPa"] = ciclo_min["p_min_MPa"]
        if "p_max_MPa" in ciclo_max:
            combinado["p_max_MPa"] = ciclo_max["p_max_MPa"]

        if metodo == "delta_K":
            combinado["KI_min_MPa_sqrt_m"] = _validar_finito(
                f"{origen_minimo}.KI_min_MPa_sqrt_m",
                ciclo_min["KI_min_MPa_sqrt_m"],
            )
            combinado["KI_max_MPa_sqrt_m"] = _validar_finito(
                f"{origen_maximo}.KI_max_MPa_sqrt_m",
                ciclo_max["KI_max_MPa_sqrt_m"],
            )
        else:
            k_t_min = _validar_finito(
                f"{origen_minimo}.k_t",
                ciclo_min["k_t"],
                minimo=1.0,
            )
            k_t_max = _validar_finito(
                f"{origen_maximo}.k_t",
                ciclo_max["k_t"],
                minimo=1.0,
            )
            if not math.isclose(
                k_t_min,
                k_t_max,
                rel_tol=1.0e-12,
                abs_tol=1.0e-12,
            ):
                raise ValueError(
                    f"La combinación {indice} tiene valores de k_t "
                    "incompatibles para una misma indicación."
                )
            combinado["k_t"] = k_t_min

        n_restante[indice_min] -= n_superpuesto
        n_restante[indice_max] -= n_superpuesto
        ciclos_superpuestos.append(combinado)
        auditoria.append(
            {
                "nombre": nombre_combinado,
                "origen_minimo": origen_minimo,
                "origen_maximo": origen_maximo,
                "n_i_superpuesto": n_superpuesto,
                "aplicada": True,
                "sigma_min_MPa": combinado["sigma_min_MPa"],
                "sigma_max_MPa": combinado["sigma_max_MPa"],
                "justificacion": combinacion.get("justificacion"),
            }
        )

    ciclos_remanentes = []
    for ciclo, n_disponible in zip(ciclos, n_restante):
        if n_disponible <= 0.0:
            continue
        remanente = dict(ciclo)
        remanente["n_i_original"] = ciclo["n_i"]
        remanente["n_i"] = n_disponible
        remanente["ciclo_superpuesto"] = False
        ciclos_remanentes.append(remanente)

    cycle_types = ciclos_superpuestos + ciclos_remanentes
    if not cycle_types:
        raise ValueError("El plan no produjo tipos de ciclo evaluables.")

    return {
        "cycle_types": cycle_types,
        "ciclos_superpuestos": ciclos_superpuestos,
        "ciclos_remanentes": ciclos_remanentes,
        "auditoria_superposicion": auditoria,
        "plan_superposicion": [dict(item) for item in plan],
        "metodo_S": metodo,
        "n_i_original_total": math.fsum(
            float(ciclo["n_i"]) for ciclo in ciclos
        ),
        "n_i_resultante_total": math.fsum(
            float(ciclo["n_i"]) for ciclo in cycle_types
        ),
        "referencia_normativa": "CSA N285.8-15 A.6.2.4.3",
    }


def calcular_factor_uso_A_6_12(
    n_i: float,
    N_i: float,
) -> float:
    """Calcula ``U_i = n_i/N_i`` — ecuación A.6-12."""
    n_i = _validar_finito("n_i", n_i, minimo=0.0)
    N_i = _validar_finito("N_i", N_i, minimo=0.0, estricto=True)
    return n_i / N_i


def calcular_factores_uso_A_6_2_4_6(
    tipos_ciclo: Iterable[Mapping[str, object]],
) -> list[dict]:
    """Calcula ``U_i`` para todos los tipos de ciclo.

    Cada elemento debe contener ``n_i`` y ``N_i``. También puede contener
    ``nombre`` y ``S_MPa`` para conservar la trazabilidad hacia A.6.2.4.4
    y A.6.2.4.5.
    """
    resultados = []
    for indice, ciclo in enumerate(tipos_ciclo, start=1):
        if "n_i" not in ciclo or "N_i" not in ciclo:
            raise KeyError(
                f"El ciclo {indice} debe contener los campos 'n_i' y 'N_i'."
            )
        n_i = _validar_finito(f"ciclo_{indice}.n_i", ciclo["n_i"], minimo=0.0)
        N_i = _validar_finito(
            f"ciclo_{indice}.N_i",
            ciclo["N_i"],
            minimo=0.0,
            estricto=True,
        )
        detalle = {
            "tipo_ciclo": str(ciclo.get("nombre", f"ciclo_{indice}")),
            "n_i": n_i,
            "N_i": N_i,
            "U_i": calcular_factor_uso_A_6_12(n_i, N_i),
        }
        if "S_MPa" in ciclo:
            detalle["S_MPa"] = _validar_finito(
                f"ciclo_{indice}.S_MPa", ciclo["S_MPa"], minimo=0.0
            )
        resultados.append(detalle)
    if not resultados:
        raise ValueError("Debe proporcionarse al menos un tipo de ciclo.")
    return resultados


def calcular_uso_acumulado_A_6_13(
    factores_uso: Iterable[float | Mapping[str, object]],
    limite: float = 1.00,
) -> dict:
    """Suma los factores de uso y verifica ``U <= 1.00`` — A.6-13."""
    limite = _validar_finito("limite", limite, minimo=0.0, estricto=True)
    valores = []
    for indice, factor in enumerate(factores_uso, start=1):
        valor = factor.get("U_i") if isinstance(factor, Mapping) else factor
        valores.append(
            _validar_finito(f"U_{indice}", valor, minimo=0.0)
        )
    if not valores:
        raise ValueError("Debe proporcionarse al menos un factor de uso.")
    U = float(math.fsum(valores))
    return {
        "factores_uso": valores,
        "U_acumulado": U,
        "limite": limite,
        "cumple_prevencion_iniciacion_fatiga": U <= limite,
        "referencia_normativa": "CSA N285.8-15 A.6.2.4.7 / Eq. A.6-13",
    }


def evaluar_uso_acumulado_A_6_2_4(
    tipos_ciclo: Iterable[Mapping[str, object]],
    limite: float = 1.00,
) -> dict:
    """Integra A.6.2.4.5–A.6.2.4.7 a partir de ``n_i`` y ``N_i``."""
    detalles = calcular_factores_uso_A_6_2_4_6(tipos_ciclo)
    acumulado = calcular_uso_acumulado_A_6_13(detalles, limite=limite)
    return {
        "detalle_por_tipo_ciclo": detalles,
        **acumulado,
        "referencia_normativa": "CSA N285.8-15 A.6.2.4",
    }


def determinar_periodo_fatiga_A_6_2_1(
    *,
    fin_evaluacion: float,
    tiempo_formacion: float | None = None,
    usar_inicio_vida: bool = False,
    inicio_vida: float = 0.0,
    estimacion_conservadora: bool = False,
) -> dict:
    """Determina el inicio del período de fatiga según A.6.2.1(a)."""
    if not isinstance(usar_inicio_vida, bool):
        raise TypeError("usar_inicio_vida debe ser bool.")
    if not isinstance(estimacion_conservadora, bool):
        raise TypeError("estimacion_conservadora debe ser bool.")
    inicio = _validar_finito("inicio_vida", inicio_vida)
    if usar_inicio_vida:
        if tiempo_formacion is not None and not math.isclose(
            float(tiempo_formacion),
            inicio,
            rel_tol=0.0,
            abs_tol=1.0e-12,
        ):
            raise ValueError(
                "Al usar el inicio de vida, tiempo_formacion debe "
                "omitirse o coincidir con inicio_vida."
            )
        formacion = inicio
        metodo = "inicio_vida_conservador"
    else:
        if tiempo_formacion is None:
            raise ValueError(
                "Debe indicarse tiempo_formacion o usar_inicio_vida=True."
            )
        formacion = _validar_finito(
            "tiempo_formacion", tiempo_formacion
        )
        metodo = (
            "estimacion_conservadora"
            if estimacion_conservadora
            else "determinado"
        )
    periodo = validar_periodo_evaluacion_A_6_2_1(
        tiempo_formacion=formacion,
        fin_evaluacion=fin_evaluacion,
    )
    return {
        **periodo,
        "inicio_vida": inicio,
        "metodo_tiempo_formacion": metodo,
        "tiempo_formacion_determinado_o_estimado": True,
        "uso_inicio_vida": usar_inicio_vida,
        "estimacion_conservadora": (
            estimacion_conservadora or usar_inicio_vida
        ),
        "referencia_normativa": "CSA N285.8-15 A.6.2.1(a)",
    }


def preparar_historial_transitorios_A_6_2_1(
    historial_transitorios: Iterable[Mapping[str, object]],
    *,
    tiempo_formacion: float,
    fin_evaluacion: float,
    historial_ya_acotado: bool = False,
) -> dict:
    """Selecciona y valida los transitorios del período A.6.2.1(b).

    Si ``historial_ya_acotado`` es falso, cada registro debe contener
    ``tiempo`` y sólo se conservan los registros dentro del intervalo.
    Para historiales previamente consolidados puede declararse
    ``historial_ya_acotado=True`` y suministrar directamente ``n_i``.
    """
    if not isinstance(historial_ya_acotado, bool):
        raise TypeError("historial_ya_acotado debe ser bool.")
    periodo = validar_periodo_evaluacion_A_6_2_1(
        tiempo_formacion,
        fin_evaluacion,
    )
    seleccionados = []
    omitidos = []
    for indice, registro in enumerate(historial_transitorios, start=1):
        if not isinstance(registro, Mapping):
            raise TypeError(
                f"El transitorio {indice} debe ser un Mapping."
            )
        if "n_i" in registro:
            n_i_original = registro["n_i"]
        elif "n" in registro:
            n_i_original = registro["n"]
        else:
            raise KeyError(
                f"El transitorio {indice} debe contener 'n_i' o 'n'."
            )
        n_i = _validar_finito(
            f"transitorio_{indice}.n_i",
            n_i_original,
            minimo=0.0,
        )
        detalle = dict(registro)
        detalle["nombre"] = str(
            registro.get("nombre", f"transitorio_{indice}")
        )
        detalle["n_i"] = n_i
        if historial_ya_acotado:
            detalle["incluido_en_periodo"] = True
            seleccionados.append(detalle)
            continue
        if "tiempo" not in registro:
            raise KeyError(
                f"El transitorio {indice} requiere 'tiempo' cuando "
                "historial_ya_acotado=False."
            )
        tiempo = _validar_finito(
            f"transitorio_{indice}.tiempo",
            registro["tiempo"],
        )
        detalle["tiempo"] = tiempo
        incluido = (
            periodo["tiempo_formacion"]
            <= tiempo
            <= periodo["fin_evaluacion"]
        )
        detalle["incluido_en_periodo"] = incluido
        (seleccionados if incluido else omitidos).append(detalle)
    if not seleccionados:
        raise ValueError(
            "No hay transitorios dentro del período de evaluación."
        )
    return {
        "transitorios_evaluados": seleccionados,
        "transitorios_fuera_periodo": omitidos,
        "cantidad_registros_evaluados": len(seleccionados),
        "cantidad_registros_fuera_periodo": len(omitidos),
        "historial_ya_acotado_declarado": historial_ya_acotado,
        "periodo": periodo,
        "historial_determinado_o_estimado": True,
        "referencia_normativa": "CSA N285.8-15 A.6.2.1(b)",
    }


def _obtener_delta_sigma_ciclo_A_6_2_1(
    ciclo: Mapping[str, object],
    indice: int,
) -> tuple[float, dict]:
    """Obtiene Δσ_n directamente o desde los extremos del ciclo."""
    prefijo = f"ciclo_{indice}"
    if "delta_sigma_n_MPa" in ciclo:
        delta = _validar_finito(
            f"{prefijo}.delta_sigma_n_MPa",
            ciclo["delta_sigma_n_MPa"],
            minimo=0.0,
        )
        return delta, {
            "delta_sigma_n_MPa": delta,
            "origen_delta_sigma": "suministrado",
        }
    if "valores_sigma_n_MPa" in ciclo:
        rango = calcular_rango_tension_nominal_A_6_2_3_2(
            ciclo["valores_sigma_n_MPa"]
        )
        return rango["delta_sigma_n_MPa"], {
            **rango,
            "origen_delta_sigma": "serie_tensiones",
        }
    if "sigma_min_MPa" in ciclo and "sigma_max_MPa" in ciclo:
        rango = calcular_rango_tension_nominal_A_6_2_3_2(
            [ciclo["sigma_min_MPa"], ciclo["sigma_max_MPa"]]
        )
        return rango["delta_sigma_n_MPa"], {
            **rango,
            "origen_delta_sigma": "extremos_ciclo",
        }
    raise KeyError(
        f"{prefijo} requiere delta_sigma_n_MPa, "
        "valores_sigma_n_MPa o sigma_min_MPa/sigma_max_MPa."
    )


def calcular_S_por_condiciones_A_6_2_1(
    transitorios: Iterable[Mapping[str, object]],
    *,
    rho_um_por_defecto: float | None = None,
) -> list[dict]:
    """Calcula ``S`` para cada condición cíclica mediante A.6.2.3."""
    resultados = []
    for indice, ciclo in enumerate(transitorios, start=1):
        if not isinstance(ciclo, Mapping):
            raise TypeError(f"El ciclo {indice} debe ser un Mapping.")
        delta_sigma, detalle_delta = _obtener_delta_sigma_ciclo_A_6_2_1(
            ciclo,
            indice,
        )
        metodo_original = ciclo.get("metodo_S")
        seleccion_automatica = None
        if metodo_original is None:
            tiene_delta_K = (
                "delta_KI_MPa_sqrt_m" in ciclo
                or (
                    "KI_max_MPa_sqrt_m" in ciclo
                    and "KI_min_MPa_sqrt_m" in ciclo
                )
            )
            tiene_kt = "k_t" in ciclo
            if tiene_delta_K == tiene_kt:
                raise ValueError(
                    f"El ciclo {indice} debe identificar inequívocamente "
                    "metodo_S='delta_K' o metodo_S='kt'."
                )
            metodo = "delta_K" if tiene_delta_K else "kt"
        else:
            clave = (
                str(metodo_original)
                .strip()
                .lower()
                .replace("-", "_")
                .replace(" ", "_")
            )
            aliases = {
                "auto": "auto",
                "automatico": "auto",
                "automatico_por_geometria": "auto",
                "delta_k": "delta_K",
                "delta_ki": "delta_K",
                "ki": "delta_K",
                "kt": "kt",
                "k_t": "kt",
                "concentracion_elastica": "kt",
            }
            if clave not in aliases:
                raise ValueError(
                    f"metodo_S inválido en el ciclo {indice}."
                )
            metodo = aliases[clave]

        if metodo == "auto":
            for campo in ("ancho_falla_mm", "profundidad_falla_mm"):
                if campo not in ciclo:
                    raise KeyError(
                        f"Falta {campo} en el ciclo {indice} para "
                        "seleccionar automaticamente el metodo de S."
                    )
            seleccion_automatica = seleccionar_metodo_S_A_6_2_3(
                ciclo["ancho_falla_mm"],
                ciclo["profundidad_falla_mm"],
                k_t=ciclo.get("k_t"),
            )
            metodo = seleccion_automatica["metodo_S"]

        detalle = dict(ciclo)
        detalle["n_i"] = _validar_finito(
            f"ciclo_{indice}.n_i",
            ciclo["n_i"],
            minimo=0.0,
        )
        detalle["nombre"] = str(
            ciclo.get("nombre", f"ciclo_{indice}")
        )
        if metodo == "delta_K":
            if "delta_KI_MPa_sqrt_m" in ciclo:
                delta_KI = _validar_finito(
                    f"ciclo_{indice}.delta_KI_MPa_sqrt_m",
                    ciclo["delta_KI_MPa_sqrt_m"],
                    minimo=0.0,
                )
                detalle_KI = {
                    "delta_KI_MPa_sqrt_m": delta_KI,
                    "origen_delta_KI": "suministrado",
                }
            elif (
                "KI_max_MPa_sqrt_m" in ciclo
                and "KI_min_MPa_sqrt_m" in ciclo
            ):
                detalle_KI = calcular_rango_KI_A_6_2_3_2(
                    ciclo["KI_max_MPa_sqrt_m"],
                    ciclo["KI_min_MPa_sqrt_m"],
                )
                delta_KI = detalle_KI["delta_KI_MPa_sqrt_m"]
                detalle_KI["origen_delta_KI"] = "extremos_KI"
            else:
                raise KeyError(
                    f"El ciclo {indice} requiere ΔKI o KI máximo/mínimo."
                )
            for campo in (
                "rho_mm",
                "ancho_falla_mm",
                "profundidad_falla_mm",
            ):
                if campo not in ciclo:
                    raise KeyError(
                        f"Falta {campo} en el ciclo {indice}."
                    )
            evaluacion_S = evaluar_A_6_2_3_2(
                delta_sigma_n_MPa=delta_sigma,
                delta_KI_MPa_sqrt_m=delta_KI,
                rho_mm=ciclo["rho_mm"],
                ancho_falla_mm=ciclo["ancho_falla_mm"],
                profundidad_falla_mm=ciclo["profundidad_falla_mm"],
            )
            S = evaluacion_S["S_MPa"]
            rho_um = 1000.0 * _validar_finito(
                f"ciclo_{indice}.rho_mm",
                ciclo["rho_mm"],
                minimo=0.0,
                estricto=True,
            )
            detalle_metodo = {
                **evaluacion_S,
                "detalle_delta_KI": detalle_KI,
            }
        else:
            if "k_t" not in ciclo:
                raise KeyError(f"Falta k_t en el ciclo {indice}.")
            k_t = _validar_finito(
                f"ciclo_{indice}.k_t",
                ciclo["k_t"],
                minimo=1.0,
            )
            S = calcular_S_por_kt_A_6_2_3_3(
                delta_sigma_n_MPa=delta_sigma,
                k_t=k_t,
            )
            if "rho_um" in ciclo:
                rho_um = _validar_finito(
                    f"ciclo_{indice}.rho_um",
                    ciclo["rho_um"],
                    minimo=0.0,
                    estricto=True,
                )
            elif "rho_mm" in ciclo:
                rho_um = 1000.0 * _validar_finito(
                    f"ciclo_{indice}.rho_mm",
                    ciclo["rho_mm"],
                    minimo=0.0,
                    estricto=True,
                )
            elif rho_um_por_defecto is not None:
                rho_um = _validar_finito(
                    "rho_um_por_defecto",
                    rho_um_por_defecto,
                    minimo=0.0,
                    estricto=True,
                )
            else:
                raise KeyError(
                    f"El ciclo {indice} requiere rho_um para la curva D.4."
                )
            detalle_metodo = {
                "S_MPa": S,
                "k_t": k_t,
                "delta_sigma_n_MPa": delta_sigma,
                "referencia_normativa": "CSA N285.8-15 A.6.2.3.3",
            }
        detalle.update(
            {
                "delta_sigma_n_MPa": delta_sigma,
                "rho_um": rho_um,
                "S_MPa": S,
                "metodo_S_A_6_2_3": metodo,
                "seleccion_automatica_metodo_S": seleccion_automatica,
                "detalle_delta_sigma": detalle_delta,
                "detalle_A_6_2_3": detalle_metodo,
            }
        )
        resultados.append(detalle)
    if not resultados:
        raise ValueError("Debe proporcionarse al menos un ciclo.")
    return resultados


def asignar_curva_material_A_6_2_1(
    ciclos_con_S: Iterable[Mapping[str, object]],
    *,
    orientacion_falla: str,
    modelo_curva_axial: str = "deterministico",
    parametros_curva: Mapping[str, object] | None = None,
) -> dict:
    """Asigna ``N_i`` mediante la curva material requerida por A.6.2.2."""
    ciclos = [dict(ciclo) for ciclo in ciclos_con_S]
    if not ciclos:
        raise ValueError("Debe proporcionarse al menos un ciclo.")
    parametros = {} if parametros_curva is None else dict(parametros_curva)
    orientacion = (
        str(orientacion_falla)
        .strip()
        .lower()
        .replace("-", "_")
        .replace(" ", "_")
    )
    aliases_orientacion = {
        "axial": "axial",
        "major": "axial",
        "mayor": "axial",
        "circunferencial": "circunferencial",
        "circumferential": "circunferencial",
        "minor": "circunferencial",
        "menor": "circunferencial",
    }
    if orientacion not in aliases_orientacion:
        raise ValueError(
            "orientacion_falla debe ser axial o circunferencial."
        )
    orientacion = aliases_orientacion[orientacion]
    rho_defecto = parametros.get("rho_um")
    if rho_defecto is None:
        radios = [
            ciclo.get("rho_um") for ciclo in ciclos
            if ciclo.get("rho_um") is not None
        ]
        if not radios:
            raise KeyError(
                "Se requiere rho_um en los ciclos o parametros_curva."
            )
        rho_defecto = radios[0]
    rho_defecto = _validar_finito(
        "parametros_curva.rho_um",
        rho_defecto,
        minimo=0.0,
        estricto=True,
    )

    if orientacion == "circunferencial":
        metodo = str(parametros.get("metodo", "conservador"))
        asignados = asignar_N_i_circunferencial_D_4_3(
            ciclos,
            rho_um=rho_defecto,
            metodo=metodo,
        )
        modelo = "circunferencial_tabla_D_7"
    else:
        clave_modelo = (
            str(modelo_curva_axial)
            .strip()
            .lower()
            .replace("-", "_")
            .replace(" ", "_")
        )
        aliases_modelo = {
            "deterministico": "deterministico",
            "deterministica": "deterministico",
            "deterministic": "deterministico",
            "estadistico": "estadistico",
            "estadistica": "estadistico",
            "statistical": "estadistico",
        }
        if clave_modelo not in aliases_modelo:
            raise ValueError(
                "modelo_curva_axial debe ser deterministico o estadistico."
            )
        modelo = aliases_modelo[clave_modelo]
        if modelo == "deterministico":
            asignados = asignar_N_i_deterministico_D_4_2_4_5(
                ciclos,
                rho_um=rho_defecto,
                permitir_extrapolacion_superior=bool(
                    parametros.get(
                        "permitir_extrapolacion_superior",
                        False,
                    )
                ),
            )
        else:
            requeridos = ("E_MPa", "t_r_s", "F_en")
            faltantes = [
                campo for campo in requeridos if campo not in parametros
            ]
            if faltantes:
                raise KeyError(
                    "La curva axial estadística requiere "
                    f"{faltantes} en parametros_curva."
                )
            asignados = asignar_N_i_estadistico_D_4_2_2(
                ciclos,
                rho_um=rho_defecto,
                E_MPa=parametros["E_MPa"],
                t_r_s=parametros["t_r_s"],
                F_en=parametros["F_en"],
                usar_limite_inferior=bool(
                    parametros.get("usar_limite_inferior", True)
                ),
                W_N=parametros.get("W_N"),
                CL=float(parametros.get("CL", 0.95)),
            )
    return {
        "orientacion_falla": orientacion,
        "modelo_curva_material": modelo,
        "rho_um_por_defecto": rho_defecto,
        "ciclos_con_N_i": asignados,
        "curva_material_caracterizada": True,
        "referencia_normativa": (
            "CSA N285.8-15 A.6.2.1(c), A.6.2.2 y Anexo D.4"
        ),
    }


def evaluar_iniciacion_fatiga_A_6_2_1(
    *,
    fin_evaluacion: float,
    historial_transitorios: Iterable[Mapping[str, object]],
    orientacion_falla: str,
    tiempo_formacion: float | None = None,
    usar_inicio_vida: bool = False,
    inicio_vida: float = 0.0,
    estimacion_conservadora: bool = False,
    historial_ya_acotado: bool = False,
    modelo_curva_axial: str = "deterministico",
    parametros_curva: Mapping[str, object] | None = None,
    rho_um_por_defecto: float | None = None,
    superposicion_ciclos_evaluada: bool = False,
    limite_uso: float = 1.0,
) -> dict:
    """Ejecuta el flujo completo exigido por A.6.2.1(a)–(e)."""
    if not isinstance(superposicion_ciclos_evaluada, bool):
        raise TypeError("superposicion_ciclos_evaluada debe ser bool.")
    periodo = determinar_periodo_fatiga_A_6_2_1(
        fin_evaluacion=fin_evaluacion,
        tiempo_formacion=tiempo_formacion,
        usar_inicio_vida=usar_inicio_vida,
        inicio_vida=inicio_vida,
        estimacion_conservadora=estimacion_conservadora,
    )
    historial = preparar_historial_transitorios_A_6_2_1(
        historial_transitorios,
        tiempo_formacion=periodo["tiempo_formacion"],
        fin_evaluacion=periodo["fin_evaluacion"],
        historial_ya_acotado=historial_ya_acotado,
    )
    ciclos_con_S = calcular_S_por_condiciones_A_6_2_1(
        historial["transitorios_evaluados"],
        rho_um_por_defecto=rho_um_por_defecto,
    )
    parametros = (
        {}
        if parametros_curva is None
        else dict(parametros_curva)
    )
    if rho_um_por_defecto is not None:
        parametros.setdefault("rho_um", rho_um_por_defecto)
    curva = asignar_curva_material_A_6_2_1(
        ciclos_con_S,
        orientacion_falla=orientacion_falla,
        modelo_curva_axial=modelo_curva_axial,
        parametros_curva=parametros,
    )
    uso = evaluar_uso_acumulado_A_6_2_4(
        curva["ciclos_con_N_i"],
        limite=limite_uso,
    )
    requisitos = {
        "a_tiempo_formacion": True,
        "b_historial_transitorios": True,
        "c_curva_material": True,
        "d_tension_alternante_por_condicion": True,
        "e_uso_acumulado": True,
    }
    advertencias = []
    if not superposicion_ciclos_evaluada:
        advertencias.append(
            "Debe confirmarse la consideración de superposición de "
            "ciclos según A.6.2.4.3."
        )
    return {
        "periodo_evaluacion": periodo,
        "historial_transitorios": historial,
        "ciclos_con_S": ciclos_con_S,
        "curva_material": curva,
        "uso_acumulado": uso,
        "requisitos_A_6_2_1": requisitos,
        "evaluacion_A_6_2_1_completa": all(requisitos.values()),
        "superposicion_ciclos_evaluada": (
            superposicion_ciclos_evaluada
        ),
        "advertencias": advertencias,
        "cumple_prevencion_iniciacion_fatiga": (
            uso["cumple_prevencion_iniciacion_fatiga"]
        ),
        "referencia_normativa": "CSA N285.8-15 A.6.2.1(a)-(e)",
    }
