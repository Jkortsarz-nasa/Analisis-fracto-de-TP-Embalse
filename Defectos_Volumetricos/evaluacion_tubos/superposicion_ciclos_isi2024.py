"""Superposición de ciclos para comparar la ISI 2024 de Embalse.

El plan usa las presiones locales del paso 4. Los pares y su orden son
hipótesis del escenario. El cálculo de rangos y el descuento de ciclos los
hace generar_cycle_types_propuestos_A_6_2_4_3 en fatigue_A6_2.py.
"""

import pandas as pd

from evaluacion_tubos.configuracion import PARAMETROS_ISI2024
from evaluacion_tubos.ejecucion_fatiga_A6_2 import (
    PLAN_SUPERPOSICION_PROPUESTO_A_6_2_4_3,
    ejecutar_A_6_2_desde_tablas,
)


# CSA N285.8-15, A.6.2.4.3. El programa compara el rango de tensión
# combinado con ambos rangos individuales y conserva los ciclos remanentes.
# La compatibilidad temporal de cada par requiere el historial de operación.
#
# 18-31100-ASD-016 Rev. 0, §5.4, p. 14, y Tabla 8, p. 32.
# n_CUF_2024 incluye 62 Warmup/Cooldown de vida total, de los cuales
# 38 corresponden al período 42 254–105 000 EFPH. Este escenario permite
# usar los 62 en el emparejamiento sin separar los períodos.
PLAN_CUATRO_PARES = (
    # El plan original define en este orden los dos primeros pares.
    # 1. Mínimo de Warmup/Cooldown y máximo de Reactor Trip.
    # 2. Mínimo de F/M D2O System Failure y máximo de Loss of Class IV Power.
    *PLAN_SUPERPOSICION_PROPUESTO_A_6_2_4_3,
    {
        "origen_minimo": "Warmup/Cooldown",
        "origen_maximo": "Reactor Overpower / Loss of Regulation",
        "justificacion": "Se ensayan los Warmup disponibles después de Reactor Trip.",
    },
    {
        "origen_minimo": "Rapid Cooldown",
        "origen_maximo": "Loss of Offsite Load / Turbine Trip",
        "justificacion": "Se ensaya el máximo de Turbine Trip con el mínimo de Rapid Cooldown.",
    },
)


# Los seis pares y su orden son la hipótesis de reproducción. La cantidad
# de cada combinación se determina con el saldo de los dos transitorios.
# A.6.2.4.3 requiere evaluar los rangos y la superposición de ciclos.
_SOBREPOTENCIA = "Reactor Overpower / Loss of Regulation"
PLAN_SEIS_PARES = tuple(
    {
        "origen_minimo": minimo,
        "origen_maximo": maximo,
        "justificacion": "Par del escenario ISI 2024. Se comprueba el incremento de rango.",
    }
    for minimo, maximo in (
        ("Warmup/Cooldown", "Reactor Trip from 100% Full Power"),
        ("Warmup/Cooldown", _SOBREPOTENCIA),
        ("Fuelling Machine (F/M) D2O System Failure", _SOBREPOTENCIA),
        ("Rapid Cooldown", _SOBREPOTENCIA),
        ("Total Loss of Feedwater Supply from 100% FP, cooldown with PHT pumps", _SOBREPOTENCIA),
        ("Total Loss of Feedwater Supply from 100% FP, Cooldown with SDC Pump", _SOBREPOTENCIA),
    )
)


def evaluar_superposicion_2024(
    entradas_por_indicacion, ciclos_2024, *, plan_pares=PLAN_SEIS_PARES,
    fp_griddata_isi2024=True,
):
    """Evalúa el plan en orden, con un conteo independiente por indicación."""
    resultados = {}
    auditoria = []
    for clave, entradas in entradas_por_indicacion.items():
        # El paso 4 entrega df, df_root_radius, sigma_res y service_conditions
        # para una sola indicación. Se pasa la misma tabla de ciclos de entrada
        # en cada llamada para que cada indicación tenga su propio conteo.
        resultado = ejecutar_A_6_2_desde_tablas(
            **entradas,
            df_cycles=ciclos_2024,
            columna_ciclos="n_CUF_2024",
            parametros=PARAMETROS_ISI2024,
            t_SE=0,
            t_referencia_geometria=42_254,
            t_fin=105_000,
            t_PT_instalacion=0,
            fp_griddata_isi2024=fp_griddata_isi2024,
            usar_plan_superposicion_propuesto=False,
            plan_superposicion_A_6_2_4_3=plan_pares,
            permitir_extrapolacion_superior=False,
        )
        resultados[clave] = resultado
        detalle = resultado["resultados_por_indicacion"][0]
        plan = detalle["superposicion_A_6_2_4_3"]
        for par in plan["auditoria_superposicion"]:
            auditoria.append({"indicacion": clave, **par})

    return resultados, pd.DataFrame(auditoria)
