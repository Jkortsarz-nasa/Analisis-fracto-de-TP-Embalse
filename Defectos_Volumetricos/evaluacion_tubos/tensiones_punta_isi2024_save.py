"""Picos elásticos de las componentes axiales volumétricas de la ISI 2024.

Uso en el notebook, después de armar el resumen del paso 6

    from evaluacion_tubos.tensiones_punta_isi2024 import agregar_tensiones_punta_2024
    resumen_2024, detalle_punta_2024 = agregar_tensiones_punta_2024(
        resumen_2024, resultados_2024
    )

Referencias del cálculo
    18-31100-ASD-016 Rev. 0, §§5.9.1 a 5.9.4, pp. 18–19, y Tabla 15,
    p. 39. Sus resultados publicados se usan solo para la comparación.
    CSA N285.8-15, §A.6.3.2.2, ec. A.6-14, p. 117, y §A.6.3.6, p. 138.
    Esta es la edición implementada por dhc_iniciacion_A6_3.py. El informe
    identifica N285.8:23 como referencia [3].
"""

import math

import pandas as pd

from evaluacion_tubos.dhc_iniciacion_A6_3 import calcular_sigma_p_KI_A_6_14


NIVEL_A = "Flaw-tip Peak Stress, Level A, MPa"
ENVOLVENTE_AB = "Overload_envolvente_AB_MPa"
SOBRECARGA = "Flaw-tip Peak Stress, Overload, MPa"


def _pico(sigma_n, ki, rho_mm):
    # Se toman sigma_n y KI del mismo estado de carga. El motor convierte
    # el radio original de mm a m para trabajar con KI en MPa·sqrt(m).
    return calcular_sigma_p_KI_A_6_14(
        sigma_n_MPa=sigma_n, K_I_MPa_sqrt_m=ki, rho_mm=rho_mm
    )["sigma_p_MPa"]


def _picos_individuales(clave, caso):
    # Se conservan los extremos reales de cada transitorio del paso 5,
    # antes de la superposición de ciclos de fatiga. El paso 6 ya calculó
    # KI elástico en el punto profundo con la geometría final de A.4.2.
    if caso["clave_indicacion"] != clave or caso["orientacion_falla"] != "axial":
        raise ValueError(f"{clave}. Se esperaba una única componente axial coincidente.")
    rho = caso["rho_original_mm"]
    filas = []
    for ciclo in caso["ciclos_individuales"]:
        nivel = ciclo["service_level"]
        if nivel not in ("A", "B"):
            continue
        if ciclo["metodo_S"] != "delta_K":
            raise ValueError(f"{clave}. Esta versión requiere los extremos elásticos de KI.")
        for extremo in ("min", "max"):
            sigma = ciclo[f"sigma_{extremo}_MPa"]
            ki = ciclo[f"KI_{extremo}_MPa_sqrt_m"]
            filas.append({
                "indicacion": clave,
                "nivel": nivel,
                "transitorio": ciclo["nombre"],
                "extremo": extremo,
                "p_local_MPa": ciclo[f"p_{extremo}_MPa"],
                "sigma_n_MPa": sigma,
                "KI_MPa_sqrt_m": ki,
                "rho_mm": rho,
                "sigma_p_MPa": _pico(sigma, ki, rho),
            })
    if {f["nivel"] for f in filas} != {"A", "B"}:
        raise ValueError(f"{clave}. Faltan las condiciones de servicio A o B.")
    return filas


def _sobrecarga(clave, rho_mm, historial):
    # ASD-016, §5.6 y Tabla 11 (p. 35), describe el enfriamiento de referencia.
    # §5.9.4 relaciona la sobrecarga con la presencia del hidruro y la tensión
    # a la que se formó. Los extremos de presión aislados no dan esa secuencia.
    if historial is None:
        return None, "Falta historial de hidruros"
    estados = historial.loc[historial["indicacion"].eq(clave)]
    if estados.empty:
        return None, "Falta historial de hidruros"
    if not estados["nivel"].isin(["A", "B"]).all():
        raise ValueError(f"{clave}. El historial de sobrecarga debe contener niveles A o B.")
    presente = estados["hidruro_presente"]
    if presente.isna().any() or not pd.api.types.is_bool_dtype(presente):
        raise ValueError(f"{clave}. hidruro_presente debe contener True o False en cada estado.")
    picos = []
    for fila in estados.loc[presente].itertuples(index=False):
        formacion = float(fila.sigma_formacion_MPa)
        if not math.isfinite(formacion):
            raise ValueError(f"{clave}. Falta la tensión de formación de la región hidrurada.")
        pico = _pico(fila.sigma_n_MPa, fila.KI_MPa_sqrt_m, rho_mm)
        if pico > formacion:
            picos.append(pico)
    if not picos:
        return None, "Sin sobrecarga en los estados aportados"
    # Se informa el valor absoluto del pico que supera la tensión de formación.
    return max(picos), "Calculada con los estados aportados"


def agregar_tensiones_punta_2024(resumen_2024, resultados_2024, historial_hidruros=None):
    """Devuelve el resumen ampliado y los extremos de tensión por transitorio.

    NIVEL_A es el máximo de los extremos de los transitorios de nivel A.
    ENVOLVENTE_AB es el máximo elástico de todos los extremos A y B del
    modelo. Sirve para comparar magnitudes. SOBRECARGA queda sin valor
    hasta contar con estados que identifiquen una sobrecarga de hidruro.

    historial_hidruros es un DataFrame opcional. Cada fila representa un
    instante de un historial termomecánico evaluado con la misma geometría.
    Columnas requeridas
        indicacion, nivel ('A' o 'B'), hidruro_presente (bool),
        sigma_n_MPa, KI_MPa_sqrt_m y sigma_formacion_MPa.
    El último campo es el pico principal al formarse el hidruro que todavía
    existe en ese instante. El historial debe incluir los máximos pertinentes.
    No se infiere la presencia de hidruros a partir de la presión.
    """
    if historial_hidruros is not None:
        requeridas = {
            "indicacion", "nivel", "hidruro_presente", "sigma_n_MPa",
            "KI_MPa_sqrt_m", "sigma_formacion_MPa",
        }
        faltan = requeridas.difference(historial_hidruros.columns)
        if faltan:
            raise ValueError(f"Faltan columnas del historial de hidruros: {sorted(faltan)}")
    resumen = resumen_2024.copy()
    claves = resumen["indicacion"]
    if claves.empty or claves.isna().any() or claves.duplicated().any():
        raise ValueError("El resumen debe tener una fila identificada por indicación.")

    filas, sobrecargas, estados = [], {}, {}
    for clave in claves:
        casos = resultados_2024[clave]["resultados_por_indicacion"]
        if len(casos) != 1:
            raise ValueError(f"{clave}. Se esperaba una sola componente volumétrica axial.")
        caso = casos[0]
        filas.extend(_picos_individuales(clave, caso))
        sobrecargas[clave], estados[clave] = _sobrecarga(
            clave, caso["rho_original_mm"], historial_hidruros
        )

    detalle = pd.DataFrame(filas)
    es_a = detalle["nivel"].eq("A")
    max_a = detalle.loc[es_a].groupby("indicacion")["sigma_p_MPa"].max()
    max_ab = detalle.groupby("indicacion")["sigma_p_MPa"].max()
    # Guardar todos los empates. Varios eventos comparten un mismo máximo.
    detalle["controla_A"] = es_a & detalle["sigma_p_MPa"].eq(detalle["indicacion"].map(max_a))
    detalle["controla_AB"] = detalle["sigma_p_MPa"].eq(detalle["indicacion"].map(max_ab))
    resumen[NIVEL_A] = claves.map(max_a)
    resumen[ENVOLVENTE_AB] = claves.map(max_ab)
    resumen[SOBRECARGA] = claves.map(sobrecargas).astype("Float64")
    resumen["estado_overload"] = claves.map(estados)
    return resumen, detalle
