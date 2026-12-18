"""Picos elásticos de las componentes axiales volumétricas de la ISI 2024.

Uso para reproducir el escenario de la Tabla 15

    cargas = preparar_cargas_pico_2024(datos_2024, presiones_2024)
    resumen_2024, detalle_punta_2024 = agregar_tensiones_punta_2024(
        resumen_2024, resultados_2024, cargas_pico_2024=cargas
    )

Referencias del cálculo
    18-31100-ASD-016 Rev. 0, §§5.9.1 a 5.9.4, pp. 18–19, y Tabla 15,
    p. 39. Sus resultados publicados se usan solo para la comparación.
    CSA N285.8-15, §A.6.3.2.2, ec. A.6-14, p. 117, y §A.6.3.6, p. 138.
    Esta es la edición implementada por dhc_iniciacion_A6_3.py. El informe
    identifica N285.8:23 como referencia [3].
"""

import math
from pathlib import Path

import numpy as np
import pandas as pd

from evaluacion_tubos.dhc_iniciacion_A6_3 import calcular_sigma_p_KI_A_6_14
from .datos_referencia import service_conditions
from .intensidad_tensiones import calcular_KI_axial
from .presiones_locales_por_indicacion import leer_perfiles, presion_perfil
from .tensiones_circunferenciales import sigma_h_total


NIVEL_A = "Flaw-tip Peak Stress, Level A, MPa"
ENVOLVENTE_AB = "Overload_envolvente_AB_MPa"
SOBRECARGA = "Flaw-tip Peak Stress, Overload, MPa"
LONGITUD_PERFIL_M = 5.940


def _curvas_presion(datos, nivel):
    """DS-001 Rev. 2, apéndice C. Unir los tiempos de ambos extremos."""
    tabla = pd.read_csv(datos / f"DS001_curvas_{nivel}.csv")
    presion = tabla.loc[tabla.magnitud.eq("P_MPa_g")]
    curvas = {}
    for nombre, grupo in presion.groupby("transitorio", sort=False):
        series = {}
        for lado in ("entrada", "salida"):
            lado_ds = grupo.loc[grupo.lado.eq(lado)]
            t = lado_ds.t_s.to_numpy(dtype=float)
            p = lado_ds.valor.to_numpy(dtype=float)
            if (not len(t) or t[0] != 0 or not np.all(np.diff(t) > 0)
                    or not np.isfinite(t).all() or not np.isfinite(p).all()):
                raise ValueError(f"{nombre}. Revisá la serie de presión de {lado}.")
            # Las curvas C están en MPa(g). A-6 y los perfiles B ya son absolutos.
            series[lado] = (t, p + 0.101325)
        t_in, p_in = series["entrada"]
        t_out, p_out = series["salida"]
        if t_in[-1] != t_out[-1]:
            raise ValueError(f"{nombre}. Los tiempos finales de entrada y salida difieren.")
        tiempos = np.union1d(t_in, t_out)
        curvas[nombre] = (
            tiempos, np.interp(tiempos, t_in, p_in), np.interp(tiempos, t_out, p_out),
            " / ".join(grupo.figura.unique()),
        )
    return curvas


def preparar_cargas_pico_2024(datos, presiones_2024):
    """Máximos de cada historia, antes de la superposición de fatiga.

    Hipótesis A-6/DS. Para las historias empatadas en el máximo de entrada
    del nivel, usar allí A-6 y la salida simultánea de DS-001. Se interpola
    a x/5,940. Las demás historias conservan sus dos extremos simultáneos.
    """
    datos = Path(datos)
    perfiles = leer_perfiles(datos)
    posiciones = presiones_2024[["indicacion", "x_m"]].drop_duplicates()
    if posiciones.empty or posiciones.indicacion.duplicated().any():
        raise ValueError("Se requiere una posición por indicación para determinar los picos.")
    if not posiciones.x_m.between(0, LONGITUD_PERFIL_M).all():
        raise ValueError("Posición de pico fuera del perfil de 5,940 m.")

    filas = []
    for clave, x in posiciones.itertuples(index=False, name=None):
        for perfil, nombre in (("B-1", "Full Power"), ("B-2", "Normal Cold Shutdown")):
            filas.append((clave, "A", nombre, perfil, np.nan, presion_perfil(perfil, x, perfiles)))

    # A-6 casos 2 y 7. Las curvas C-5, C-7, C-8, C-12 y C-13 y sus
    # respectivas salidas C-29, C-31, C-32, C-36 y C-37 dan los máximos.
    referencias = {"A": "Startup/Shutdown", "B": "Reactor Overpower / Loss of Regulation"}
    for nivel, referencia in referencias.items():
        curvas = _curvas_presion(datos, nivel)
        if nivel == "A":
            esperados = {"Warmup", "Cooldown", "Startup", "Shutdown", "Power Manoeuvring", "Refuelling"}
        else:
            esperados = {n for n in presiones_2024.transitorio if service_conditions[n]["service_level"] == "B"}
        if set(curvas) != esperados:
            raise ValueError(f"Revisá los transitorios de las curvas DS-001 del nivel {nivel}.")
        max_entrada_ds = max(entrada.max() for _, entrada, _, _ in curvas.values())
        entrada_a6 = service_conditions[referencia]["P_max_MPa"]
        for nombre, (t, entrada, salida, fuente) in curvas.items():
            if np.isclose(entrada.max(), max_entrada_ds):
                simultaneos = (entrada == entrada.max()) & (salida == salida.max())
                if not simultaneos.any():
                    raise ValueError(f"{nombre}. Los máximos de entrada y salida no coinciden en tiempo.")
                t = t[simultaneos]
                entrada = entrada_a6
                salida = salida[simultaneos]
                fuente = "A-6 + " + fuente
            for clave, x in posiciones.itertuples(index=False, name=None):
                u = x / LONGITUD_PERFIL_M
                local = (1 - u) * entrada + u * salida
                i = int(np.argmax(local))
                filas.append((clave, nivel, nombre, fuente, t[i], local[i]))

    return pd.DataFrame(filas, columns=[
        "indicacion", "nivel", "transitorio", "fuente", "t_s", "p_local_MPa",
    ])


def _pico(sigma_n, ki, rho_mm):
    # Se toman sigma_n y KI del mismo estado de carga. El motor convierte
    # el radio original de mm a m para trabajar con KI en MPa·sqrt(m).
    return calcular_sigma_p_KI_A_6_14(
        sigma_n_MPa=sigma_n, K_I_MPa_sqrt_m=ki, rho_mm=rho_mm
    )["sigma_p_MPa"]


def _estado_elastico_falla_axial(ciclo, presion, residual):
    """Mismos Fp, Fm y geometría de fin de período empleados en ΔK."""
    ri, w = ciclo["r_final_mm"], ciclo["w_final_mm"]
    sigma = sigma_h_total(presion, ri, w, residual)
    ki = calcular_KI_axial(
        ciclo["profundidad_falla_mm"], ciclo["semilongitud_grieta_equivalente_mm"],
        presion, ri, w, residual, ciclo["Fp"], ciclo["Fm"],
    )
    return sigma, ki


def _picos_desde_cargas(clave, caso, cargas):
    eventos = cargas.loc[cargas.indicacion.eq(clave)]
    if (eventos.nivel.value_counts().to_dict() != {"A": 8, "B": 11}
            or eventos.transitorio.duplicated().any()):
        raise ValueError(f"{clave}. Se requieren 17 historias y dos estados de nivel A.")
    ciclo = caso["ciclos_individuales"][0]
    if caso["clave_indicacion"] != clave or caso["orientacion_falla"] != "axial" or "Fp" not in ciclo:
        raise ValueError(f"{clave}. Revisá los factores de la componente axial.")
    rho = caso["rho_original_mm"]
    for registro in eventos.to_dict("records"):
        p = registro["p_local_MPa"]
        if not math.isfinite(p) or p <= 0:
            raise ValueError(f"{clave}. Presión absoluta de pico inválida.")
        sigma, ki = _estado_elastico_falla_axial(ciclo, p, caso["sigma_res_MPa"])
        yield {
            **registro, "extremo": "estado" if pd.isna(registro["t_s"]) else "max",
            "sigma_n_MPa": sigma, "KI_MPa_sqrt_m": ki, "rho_mm": rho,
            "sigma_p_MPa": _pico(sigma, ki, rho),
        }


def _picos_individuales(clave, caso):
    # Se conservan los extremos reales de cada transitorio del paso 4,
    # antes de la superposición de ciclos de fatiga. El paso 5 ya calculó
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


def agregar_tensiones_punta_2024(
    resumen_2024, resultados_2024, historial_hidruros=None, *, cargas_pico_2024=None,
):
    """Devuelve el resumen ampliado y los extremos de tensión por transitorio.

    Con cargas_pico_2024 se ensaya el máximo elástico B como Overload.
    Es una hipótesis para reproducir la Tabla 15 del ASD-016.
    En la ruta original, sin cargas_pico_2024, se aplican estas definiciones.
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
    if cargas_pico_2024 is not None and historial_hidruros is not None:
        raise ValueError("Elegí la hipótesis de máximo B o el historial de hidruros.")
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
        if cargas_pico_2024 is not None:
            filas.extend(_picos_desde_cargas(clave, caso, cargas_pico_2024))
            estados[clave] = "Hipótesis ISI 2024. Máximo elástico de nivel B"
        else:
            filas.extend(_picos_individuales(clave, caso))
            sobrecargas[clave], estados[clave] = _sobrecarga(
                clave, caso["rho_original_mm"], historial_hidruros
            )

    detalle = pd.DataFrame(filas)
    es_a = detalle["nivel"].eq("A")
    max_a = detalle.loc[es_a].groupby("indicacion")["sigma_p_MPa"].max()
    if cargas_pico_2024 is not None:
        sobrecargas = detalle.loc[~es_a].groupby("indicacion")["sigma_p_MPa"].max()
        detalle["controla_B"] = ~es_a & detalle["sigma_p_MPa"].eq(detalle["indicacion"].map(sobrecargas))
    max_ab = detalle.groupby("indicacion")["sigma_p_MPa"].max()
    # Guardar todos los empates. Varios eventos comparten un mismo máximo.
    detalle["controla_A"] = es_a & detalle["sigma_p_MPa"].eq(detalle["indicacion"].map(max_a))
    detalle["controla_AB"] = detalle["sigma_p_MPa"].eq(detalle["indicacion"].map(max_ab))
    resumen[NIVEL_A] = claves.map(max_a)
    resumen[ENVOLVENTE_AB] = claves.map(max_ab)
    resumen[SOBRECARGA] = claves.map(sobrecargas).astype("Float64")
    resumen["estado_overload"] = claves.map(estados)
    return resumen, detalle
