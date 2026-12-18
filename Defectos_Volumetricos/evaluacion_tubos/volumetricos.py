"""Evaluación general de defectos volumétricos — CSA N285.8-15, A.6.1.

Esta biblioteca implementa los requisitos generales de A.6.1 y reutiliza los
cálculos existentes de A.4.2, A.4.4 y A.4.5. Las verificaciones específicas de
iniciación por fatiga (A.6.2), iniciación por DHC (A.6.3) y colapso plástico
(A.6.4) se incorporarán en funciones separadas al disponer de esas cláusulas.
"""

from __future__ import annotations

import math
from collections.abc import Mapping

import numpy as np
import pandas as pd

from .crecimiento_geometrico import evaluar_A_4_2
from .tensiones_axiales import sigma_a_total
from .tensiones_circunferenciales import sigma_h_total


COMPONENTES_VOLUMETRICAS = ("axial", "circunferencial")


def _validar_numero_finito(
    nombre: str,
    valor: float,
    *,
    permitir_cero: bool = True,
) -> float:
    """Convierte a float y valida que el valor sea finito y físicamente válido."""
    valor = float(valor)
    if not math.isfinite(valor):
        raise ValueError(f"{nombre} debe ser un número finito.")
    limite_inferior = 0.0 if permitir_cero else np.nextafter(0.0, 1.0)
    if valor < limite_inferior:
        operador = "mayor o igual que cero" if permitir_cero else "mayor que cero"
        raise ValueError(f"{nombre} debe ser {operador}.")
    return valor


def proyectar_dimensiones_tubo_A_6_1(
    w_m: float,
    Ca_total: float,
    epsilon_ct_total: float,
    epsilon_cr_total: float,
    r_meas: float,
    t_SE: float,
    t_fin: float,
    t_PT_instalacion: float,
    t_PT_diseño: float,
    Ovality: float = 0.0,
) -> dict:
    """Proyecta la geometría del tubo al final del período según A.6.1(a).

    La proyección se delega en ``evaluar_A_4_2`` para que la evaluación
    volumétrica use exactamente las mismas ecuaciones de creep, growth,
    corrosión y desgaste que el resto del programa.
    """
    resultado = evaluar_A_4_2(
        w_m=w_m,
        Ca_total=Ca_total,
        epsilon_ct_total=epsilon_ct_total,
        epsilon_cr_total=epsilon_cr_total,
        r_meas=r_meas,
        t_SE=t_SE,
        t_fin=t_fin,
        t_PT_instalacion=t_PT_instalacion,
        t_PT_diseño=t_PT_diseño,
        Ovality=Ovality,
    )
    resultado = dict(resultado)
    resultado["r_o_final"] = resultado["r_final"] + resultado["w_final"]
    resultado["diametro_interno_final"] = 2.0 * resultado["r_final"]
    resultado["referencia_normativa"] = "CSA N285.8-15 A.6.1(a) / A.4.2"
    return resultado


def calcular_tensiones_nominales_A_6_1(
    p: float,
    r_i_final: float,
    w_final: float,
    F: float = 0.0,
    M: float = 0.0,
    sigma_a_res: float = 0.0,
    sigma_h_res: float = 0.0,
) -> dict:
    """Calcula las tensiones nominales en la ubicación de la falla.

    Implementa A.6.1(b) reutilizando A.4.4 y A.4.5. La geometría de entrada
    debe corresponder al final del período de evaluación, por lo que contempla
    la reducción de espesor y el aumento de diámetro exigidos por A.6.1.
    """
    r_i_final = _validar_numero_finito(
        "r_i_final", r_i_final, permitir_cero=False
    )
    w_final = _validar_numero_finito("w_final", w_final, permitir_cero=False)

    return {
        "sigma_h_nominal_MPa": float(
            sigma_h_total(p, r_i_final, w_final, sigma_h_res)
        ),
        "sigma_a_nominal_MPa": float(
            sigma_a_total(p, r_i_final, w_final, F, M, sigma_a_res)
        ),
        "r_i_final_mm": r_i_final,
        "w_final_mm": w_final,
        "referencia_normativa": "CSA N285.8-15 A.6.1(b) / A.4.4 / A.4.5",
    }


def verificar_relacion_profundidad_volumetrica(
    a_max_fin: float,
    w_final: float,
    limite: float = 0.50,
) -> dict:
    """Verifica el requisito ``a_max/w <= 0.50`` de A.6.1(c)."""
    a_max_fin = _validar_numero_finito("a_max_fin", a_max_fin)
    w_final = _validar_numero_finito("w_final", w_final, permitir_cero=False)
    limite = _validar_numero_finito("limite", limite, permitir_cero=False)
    relacion = a_max_fin / w_final

    return {
        "a_max_fin_mm": a_max_fin,
        "w_final_mm": w_final,
        "a_sobre_w": relacion,
        "limite": limite,
        "cumple_A_6_1_c": relacion <= limite,
        "referencia_normativa": "CSA N285.8-15 A.6.1(c)",
    }


def caracterizar_componentes_volumetricos(
    a_a: float,
    L_a: float,
    a_c: float,
    L_c: float,
) -> dict:
    """Construye las dos componentes requeridas por A.6.1(d).

    - Componente axial o mayor: profundidad ``a_a`` y ancho ``L_a`` en el
      plano radial-circunferencial o local x'-y'.
    - Componente circunferencial o menor: profundidad ``a_c`` y ancho ``L_c``
      en el plano radial-axial o local x'-z'.
    """
    a_a = _validar_numero_finito("a_a", a_a)
    L_a = _validar_numero_finito("L_a", L_a)
    a_c = _validar_numero_finito("a_c", a_c)
    L_c = _validar_numero_finito("L_c", L_c)

    return {
        "axial": {
            "componente": "axial o mayor",
            "a_mm": a_a,
            "ancho_mm": L_a,
            "simbolo_profundidad": "a_a",
            "simbolo_ancho": "L_a",
            "plano": "radial-circunferencial o local x'-y'",
            "referencia_normativa": "CSA N285.8-15 A.6.1(d)(i)",
        },
        "circunferencial": {
            "componente": "circunferencial o menor",
            "a_mm": a_c,
            "ancho_mm": L_c,
            "simbolo_profundidad": "a_c",
            "simbolo_ancho": "L_c",
            "plano": "radial-axial o local x'-z'",
            "referencia_normativa": "CSA N285.8-15 A.6.1(d)(ii)",
        },
    }


def evaluar_ruta_iniciacion_A_6_1(
    cumple_fatiga: Mapping[str, bool | None],
    cumple_dhc: Mapping[str, bool | None],
) -> dict:
    """Determina si una componente debe evaluarse como planar por A.5.

    Un valor ``None`` indica que la verificación A.6.2 o A.6.3 todavía está
    pendiente y evita emitir una conclusión prematura.
    """
    resultados = {}
    for componente in COMPONENTES_VOLUMETRICAS:
        fatiga = cumple_fatiga.get(componente)
        dhc = cumple_dhc.get(componente)
        if fatiga not in (True, False, None):
            raise TypeError(f"cumple_fatiga[{componente!r}] debe ser bool o None.")
        if dhc not in (True, False, None):
            raise TypeError(f"cumple_dhc[{componente!r}] debe ser bool o None.")

        evaluacion_completa = fatiga is not None and dhc is not None
        prevencion_satisfecha = (
            bool(fatiga and dhc) if evaluacion_completa else None
        )
        resultados[componente] = {
            "cumple_fatiga_A_6_2": fatiga,
            "cumple_DHC_A_6_3": dhc,
            "evaluacion_completa": evaluacion_completa,
            "prevencion_iniciacion_satisfecha": prevencion_satisfecha,
            "requiere_evaluacion_planar_A_5": (
                not prevencion_satisfecha if evaluacion_completa else None
            ),
        }

    return {
        "componentes": resultados,
        "requiere_A_5_alguna_componente": (
            any(
                resultado["requiere_evaluacion_planar_A_5"] is True
                for resultado in resultados.values()
            )
        ),
        "referencia_normativa": "CSA N285.8-15 A.6.1(d)",
    }


def evaluar_A_6_1(
    *,
    a_max_fin: float,
    w_final: float,
    a_a: float,
    L_a: float,
    a_c: float,
    L_c: float,
    cumple_fatiga_axial: bool | None = None,
    cumple_fatiga_circunferencial: bool | None = None,
    cumple_dhc_axial: bool | None = None,
    cumple_dhc_circunferencial: bool | None = None,
    cumple_colapso_A_6_4: bool | None = None,
) -> dict:
    """Integra los requisitos generales de A.6.1 sin sustituir A.6.2–A.6.4."""
    if cumple_colapso_A_6_4 not in (True, False, None):
        raise TypeError("cumple_colapso_A_6_4 debe ser bool o None.")

    relacion = verificar_relacion_profundidad_volumetrica(a_max_fin, w_final)
    componentes = caracterizar_componentes_volumetricos(a_a, L_a, a_c, L_c)
    iniciacion = evaluar_ruta_iniciacion_A_6_1(
        cumple_fatiga={
            "axial": cumple_fatiga_axial,
            "circunferencial": cumple_fatiga_circunferencial,
        },
        cumple_dhc={
            "axial": cumple_dhc_axial,
            "circunferencial": cumple_dhc_circunferencial,
        },
    )

    verificaciones_iniciacion = [
        cumple_fatiga_axial,
        cumple_fatiga_circunferencial,
        cumple_dhc_axial,
        cumple_dhc_circunferencial,
    ]
    evaluacion_completa = (
        all(valor is not None for valor in verificaciones_iniciacion)
        and cumple_colapso_A_6_4 is not None
    )
    cumple_global = (
        relacion["cumple_A_6_1_c"]
        and all(bool(valor) for valor in verificaciones_iniciacion)
        and bool(cumple_colapso_A_6_4)
        if evaluacion_completa
        else None
    )

    return {
        "relacion_profundidad": relacion,
        "componentes": componentes,
        "iniciacion": iniciacion,
        "cumple_colapso_A_6_4": cumple_colapso_A_6_4,
        "evaluacion_completa": evaluacion_completa,
        "cumple_A_6_1": cumple_global,
        "referencia_normativa": "CSA N285.8-15 A.6.1",
    }


def evaluar_dimensiones_tubo(
    df: pd.DataFrame,
    df_corr: pd.DataFrame,
    largo_canal_mm: float,
    *,
    col_channel: str = "Channel",
    col_indicacion: str = "Indic.",
    col_axial: str = "Axial",
    col_profundidad: str = "Depth",
    col_espesor: str = "Wall Thickness [mm]",
    col_radio_interno: str = "Inside Radius [mm]",
    col_configuracion: str = "Reactor A-Face Configuration",
    col_corr_ax: str = "Corr_ax",
) -> pd.DataFrame:
    """Normaliza geometría y posición de indicaciones volumétricas.

    Para canales Inlet:
        ``x_inlet = Axial - Corr_ax``

    Para canales Outlet:
        ``x_inlet = largo_canal - Axial - Corr_ax``

    La relación calculada usa la profundidad contenida en ``col_profundidad``.
    Si esa columna ya representa la profundidad máxima al final del período,
    ``Cumple_A6_1_c_a_t`` constituye la verificación definitiva de A.6.1(c);
    en caso contrario es una verificación preliminar.
    """
    largo_canal_mm = _validar_numero_finito(
        "largo_canal_mm", largo_canal_mm, permitir_cero=False
    )
    requeridas_df = {
        col_channel,
        col_indicacion,
        col_axial,
        col_profundidad,
        col_espesor,
        col_radio_interno,
    }
    requeridas_corr = {col_channel, col_configuracion, col_corr_ax}
    faltantes_df = sorted(requeridas_df - set(df.columns))
    faltantes_corr = sorted(requeridas_corr - set(df_corr.columns))
    if faltantes_df:
        raise KeyError(f"Faltan columnas en df: {faltantes_df}")
    if faltantes_corr:
        raise KeyError(f"Faltan columnas en df_corr: {faltantes_corr}")

    corr = (
        df_corr[[col_channel, col_configuracion, col_corr_ax]]
        .drop_duplicates(subset=[col_channel])
        .copy()
    )
    resultado = df.copy().merge(corr, on=col_channel, how="left")

    axial = pd.to_numeric(resultado[col_axial], errors="coerce")
    correccion = pd.to_numeric(resultado[col_corr_ax], errors="coerce")
    configuracion = (
        resultado[col_configuracion].astype("string").str.strip().str.lower()
    )
    resultado["x_original_ISI_mm"] = axial
    resultado["x_inlet_mm"] = np.select(
        [
            configuracion.eq("inlet").fillna(False).to_numpy(dtype=bool),
            configuracion.eq("outlet").fillna(False).to_numpy(dtype=bool),
        ],
        [axial - correccion, largo_canal_mm - axial - correccion],
        default=np.nan,
    )

    resultado["a_mm"] = pd.to_numeric(
        resultado[col_profundidad], errors="coerce"
    )
    resultado["t_mm"] = pd.to_numeric(resultado[col_espesor], errors="coerce")
    resultado["ri_mm"] = pd.to_numeric(
        resultado[col_radio_interno], errors="coerce"
    )
    resultado["ro_mm"] = resultado["ri_mm"] + resultado["t_mm"]
    resultado["a_sobre_t"] = resultado["a_mm"] / resultado["t_mm"]
    resultado["Posicion_fuera_de_rango"] = ~resultado["x_inlet_mm"].between(
        0.0, largo_canal_mm, inclusive="both"
    )
    resultado["Cumple_A6_1_c_a_t"] = resultado["a_sobre_t"].le(0.50)
    resultado["Clave"] = (
        resultado[col_channel].astype(str).str.strip()
        + "-"
        + resultado[col_indicacion].astype(str).str.strip()
    )
    return resultado
