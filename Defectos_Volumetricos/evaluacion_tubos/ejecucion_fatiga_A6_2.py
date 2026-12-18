"""Preparación y ejecución trazable de A.6.2 desde las tablas del proyecto.

Este módulo une los datos por ``Channel`` + ``Indic.`` y conserva la
convención del notebook: ``r_final`` y ``w_final`` se obtienen siempre de
``evaluar_A_4_2`` y se almacenan en ``TP`` antes de calcular tensiones o
factores de intensidad.

Las funciones normativas puras permanecen en :mod:`fatigue_A6_2`.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from pathlib import Path

import pandas as pd

from .configuracion import ParametrosEvaluacion2012, ParametrosEvaluacion2024
from .crecimiento_geometrico import evaluar_A_4_2
from .fatigue_A6_2 import (
    calcular_rango_KI_equivalente_A_6_2_3_2,
    evaluar_iniciacion_fatiga_A_6_2_1,
    seleccionar_metodo_S_A_6_2_3,
    calcular_k_t_A_6_2_3_3_2,
    calcular_S_por_kt_A_6_2_3_3,
    verificar_aplicabilidad_A_6_2_3_2,
    generar_cycle_types_propuestos_A_6_2_4_3,
)
from .intensidad_tensiones import (
    factores_griddata_isi2024,
    factores_profundos_isi2024,
    funcion_Fp_y_Fm_DP_A_5_7_8_CORREGIDA,
)
from .tensiones_axiales import sigma_a_total
from .tensiones_circunferenciales import sigma_h_total



COLUMNA_CICLOS_INSPECCION_A_EOE = (
    "Number of Cycles from Inspection (214,016 EFPH) to the End of "
    "Evaluation Period (232,000 EFPH)"
)

PLAN_SUPERPOSICION_PROPUESTO_A_6_2_4_3 = (
    {
        "nombre": (
            "Superposición conservadora: Warmup/Cooldown "
            "(mínimo) + Reactor Trip (máximo)"
        ),
        "origen_minimo": "Warmup/Cooldown",
        "origen_maximo": "Reactor Trip from 100% Full Power",
        "criterio_n_i": "minimo_disponible",
        "justificacion": (
            "Envolvente conservadora propuesta para A.6.2.4.3: se combina "
            "el estado mínimo de Warmup/Cooldown con el estado máximo de "
            "Reactor Trip. La coincidencia temporal debe justificarse con "
            "el historial o el Stress Report."
        ),
    },
    {
        "nombre": (
            "Superposición conservadora: F/M D2O System Failure "
            "(mínimo) + Loss of Class IV Power (máximo)"
        ),
        "origen_minimo": (
            "Fuelling Machine (F/M) D2O System Failure"
        ),
        "origen_maximo": "Loss of Class IV Power",
        "criterio_n_i": "minimo_disponible",
        "justificacion": (
            "Envolvente conservadora propuesta para A.6.2.4.3: se combina "
            "el estado mínimo del ciclo F/M con el estado máximo del ciclo "
            "Loss of Class IV. La coincidencia temporal debe justificarse "
            "con el historial o el Stress Report."
        ),
    },
)


def _valor_finito(nombre: str, valor: object) -> float:
    """Convierte un valor tabular a ``float`` y exige que sea finito."""
    convertido = float(valor)
    if not math.isfinite(convertido):
        raise ValueError(f"{nombre} debe ser un número finito.")
    return convertido


def _normalizar_numero_indicacion(valor: object) -> str:
    """Normaliza identificadores leídos por Excel sin introducir ``.0``."""
    if isinstance(valor, str):
        texto = valor.strip()
        if not texto:
            raise ValueError("Indic. no puede estar vacío.")
        try:
            numero = float(texto)
        except ValueError:
            return texto
    else:
        numero = _valor_finito("Indic.", valor)
    if numero.is_integer():
        return str(int(numero))
    return format(numero, "g")


def clave_indicacion(channel: object, indicacion: object) -> str:
    """Devuelve la clave estable ``Channel-Indic.`` utilizada en las uniones."""
    canal = str(channel).strip()
    if not canal:
        raise ValueError("Channel no puede estar vacío.")
    return f"{canal}-{_normalizar_numero_indicacion(indicacion)}"


def clave_caso_indicacion(
    channel: object,
    indicacion: object,
    component: object,
) -> str:
    """Devuelve una clave distinta para cada orientación evaluada."""
    return (
        f"{clave_indicacion(channel, indicacion)}|"
        f"{_orientacion_componente(component)}"
    )


def cargar_tablas_A_6_2(
    *,
    ruta_inspeccion: str | Path,
    ruta_radios_raiz: str | Path,
    ruta_tensiones_residuales: str | Path,
    ruta_ciclos: str | Path,
    ruta_hidrogeno_inicial: str | Path | None = None,
) -> dict[str, pd.DataFrame | dict[str, Path]]:
    """Carga las tablas de A.6.2 y, si se indica la ruta, el hidrógeno inicial."""
    rutas = {
        "inspeccion": Path(ruta_inspeccion),
        "radios_raiz": Path(ruta_radios_raiz),
        "tensiones_residuales": Path(ruta_tensiones_residuales),
        "ciclos": Path(ruta_ciclos),
    }
    if ruta_hidrogeno_inicial is not None:
        rutas["hidrogeno_inicial"] = Path(ruta_hidrogeno_inicial)

    faltantes = [str(ruta) for ruta in rutas.values() if not ruta.is_file()]
    if faltantes:
        raise FileNotFoundError(
            "No se encontraron los archivos de A.6.2:\n - "
            + "\n - ".join(faltantes)
        )
    tablas: dict[str, pd.DataFrame | dict[str, Path]] = {
        "rutas": rutas,
        "df": pd.read_excel(rutas["inspeccion"], sheet_name="Indications"),
        "df_root_radius": pd.read_excel(rutas["radios_raiz"]),
        "sigma_res": pd.read_excel(rutas["tensiones_residuales"]),
        "df_cycles": pd.read_excel(rutas["ciclos"], sheet_name="Cycles"),
    }
    if "hidrogeno_inicial" in rutas:
        tablas["df_hidrogeno_inicial"] = pd.read_excel(
            rutas["hidrogeno_inicial"],
            sheet_name="Initial Hydrogen",
            header=2,
        )
    return tablas


def validar_uniones_A_6_2(
    df: pd.DataFrame,
    df_root_radius: pd.DataFrame,
    sigma_res: pd.DataFrame,
) -> dict:
    """Valida unicidad y cobertura de las claves de las tres tablas."""
    columnas_por_tabla = {
        "ISI2012": {
            "Channel",
            "Indic.",
            "Length",
            "Width",
            "Depth",
            "Thickness",
            "Diameter",
        },
        "Root radius": {
            "Channel",
            "Indic.",
            "Component",
            "Root radius [mm]",
        },
        "Sigma_res_save": {"Indic.", "sigma_res [MPa]"},
    }
    tablas = {
        "ISI2012": df,
        "Root radius": df_root_radius,
        "Sigma_res_save": sigma_res,
    }
    for nombre, requeridas in columnas_por_tabla.items():
        faltantes = sorted(requeridas - set(tablas[nombre].columns))
        if faltantes:
            raise KeyError(f"{nombre} no contiene las columnas {faltantes}.")

    claves_isi = [
        clave_indicacion(row["Channel"], row["Indic."])
        for _, row in df.iterrows()
    ]
    claves_radios_fisicas = [
        clave_indicacion(row["Channel"], row["Indic."])
        for _, row in df_root_radius.iterrows()
    ]
    claves_radios_casos = [
        clave_caso_indicacion(
            row["Channel"],
            row["Indic."],
            row["Component"],
        )
        for _, row in df_root_radius.iterrows()
    ]
    claves_residuales = [
        str(valor).strip() for valor in sigma_res["Indic."].tolist()
    ]
    duplicados = {
        "ISI2012": sorted(
            {clave for clave in claves_isi if claves_isi.count(clave) > 1}
        ),
        "Root radius": sorted(
            {
                clave
                for clave in claves_radios_casos
                if claves_radios_casos.count(clave) > 1
            }
        ),
        "Sigma_res_save": sorted(
            {
                clave
                for clave in claves_residuales
                if claves_residuales.count(clave) > 1
            }
        ),
    }
    if any(duplicados.values()):
        raise ValueError(f"Hay claves duplicadas: {duplicados}.")

    conjunto_isi = set(claves_isi)
    conjunto_residuales = set(claves_residuales)
    conjunto_radios_fisicos = set(claves_radios_fisicas)
    radios_sin_isi = sorted(conjunto_radios_fisicos - conjunto_isi)
    radios_sin_residual = sorted(
        conjunto_radios_fisicos - conjunto_residuales
    )
    isi_sin_residual = sorted(conjunto_isi - conjunto_residuales)
    residual_sin_isi = sorted(conjunto_residuales - conjunto_isi)
    if radios_sin_isi or radios_sin_residual:
        raise ValueError(
            "No puede evaluarse Root radius por falta de correspondencia: "
            f"sin ISI2012={radios_sin_isi}, "
            f"sin Sigma_res_save={radios_sin_residual}."
        )
    return {
        "cantidad_indicaciones": len(claves_isi),
        "cantidad_casos_radios_raiz": len(claves_radios_casos),
        "cantidad_indicaciones_con_radio": len(conjunto_radios_fisicos),
        "cantidad_tensiones_residuales": len(claves_residuales),
        "duplicados": duplicados,
        "radios_sin_ISI2012": radios_sin_isi,
        "radios_sin_tension_residual": radios_sin_residual,
        "ISI2012_sin_tension_residual": isi_sin_residual,
        "tension_residual_sin_ISI2012": residual_sin_isi,
        "uniones_validas": (
            not radios_sin_isi
            and not radios_sin_residual
            and not isi_sin_residual
            and not residual_sin_isi
        ),
    }


def construir_TP_fin_evaluacion_A_6_2(
    df: pd.DataFrame,
    *,
    parametros: ParametrosEvaluacion2012 | ParametrosEvaluacion2024 | None = None,
    t_SE: float = 214_016.0,
    t_fin: float = 232_000.0,
    t_PT_instalacion: float = 0.0,
) -> list[dict]:
    """Proyecta ``r`` y ``w`` al fin de evaluación con la convención del notebook.

    En particular, el argumento geométrico de ``evaluar_A_4_2`` es
    ``df["Diameter"]/2``, tal como en el bucle original indicado por el usuario.
    """
    if parametros is None:
        parametros = ParametrosEvaluacion2012()
    requeridas = {"Channel", "Indic.", "Thickness", "Diameter"}
    faltantes = sorted(requeridas - set(df.columns))
    if faltantes:
        raise KeyError(f"ISI2012 no contiene las columnas {faltantes}.")
    TP: list[dict] = []
    for _, row in df.iterrows():
        w_m = _valor_finito("Thickness", row["Thickness"])
        r_i = _valor_finito("Diameter", row["Diameter"]) / 2.0
        proyectado = evaluar_A_4_2(
            w_m,
            parametros.corrosion_total_mm,
            parametros.deformacion_creep_tubo,
            parametros.deformacion_creep_radio,
            r_i,
            t_SE,
            t_fin,
            t_PT_instalacion,
            parametros.efph_diseno,
        )
        proyectado = dict(proyectado)
        proyectado["Channel"] = str(row["Channel"]).strip()
        proyectado["Indic."] = row["Indic."]
        proyectado["clave_indicacion"] = clave_indicacion(
            row["Channel"],
            row["Indic."],
        )
        TP.append(proyectado)
    return TP


def _orientacion_componente(valor: object) -> str:
    clave = str(valor).strip().lower()
    aliases = {
        "axial": "axial",
        "major": "axial",
        "mayor": "axial",
        "circumferential": "circunferencial",
        "circunferencial": "circunferencial",
        "minor": "circunferencial",
        "menor": "circunferencial",
    }
    if clave not in aliases:
        raise ValueError(
            f"Component={valor!r} no identifica una orientación válida."
        )
    return aliases[clave]


def _resolver_k_t_indicacion_A_6_2(
    fila_radio: Mapping[str, object],
    clave: str,
    k_t_por_indicacion: Mapping[str, object] | None,
) -> float | None:
    """Obtiene un ``k_t`` 3D trazable desde la tabla o un mapeo externo."""
    columnas = ("k_t_3D", "k_t", "K_t", "Kt")
    valores_tabla = []
    for columna in columnas:
        if columna in fila_radio and not pd.isna(fila_radio[columna]):
            valores_tabla.append(
                (
                    columna,
                    _valor_finito(
                        f"{clave}.{columna}",
                        fila_radio[columna],
                    ),
                )
            )
    if valores_tabla:
        referencia = valores_tabla[0][1]
        if any(
            not math.isclose(
                valor,
                referencia,
                rel_tol=1.0e-12,
                abs_tol=1.0e-12,
            )
            for _, valor in valores_tabla[1:]
        ):
            raise ValueError(
                f"{clave} contiene valores de k_t incompatibles: "
                f"{dict(valores_tabla)}."
            )
        k_t_tabla = referencia
    else:
        k_t_tabla = None

    k_t_mapeo = None
    if k_t_por_indicacion is not None and clave in k_t_por_indicacion:
        k_t_mapeo = _valor_finito(
            f"k_t_por_indicacion[{clave!r}]",
            k_t_por_indicacion[clave],
        )
    if (
        k_t_tabla is not None
        and k_t_mapeo is not None
        and not math.isclose(
            k_t_tabla,
            k_t_mapeo,
            rel_tol=1.0e-12,
            abs_tol=1.0e-12,
        )
    ):
        raise ValueError(
            f"{clave}: el k_t de la tabla ({k_t_tabla}) no coincide con "
            f"el mapeo externo ({k_t_mapeo})."
        )
    k_t = k_t_mapeo if k_t_mapeo is not None else k_t_tabla
    if k_t is not None and k_t < 1.0:
        raise ValueError(f"{clave}.k_t debe ser mayor o igual que 1.0.")
    return k_t


def preparar_ciclos_desde_service_conditions_A_6_2_1(
    *,
    fila_indicacion: Mapping[str, object],
    geometria_TP: Mapping[str, object],
    rho_mm: float,
    sigma_res_MPa: float,
    orientacion_falla: str,
    k_t: float | None = None,
    usar_delta_K_conservador: bool = False,
    motivo_kt_no_aplicable: str | None = None,
    df_cycles: pd.DataFrame,
    service_conditions: Mapping[str, Mapping[str, object]],
    columna_ciclos: str = COLUMNA_CICLOS_INSPECCION_A_EOE,
    interpolar_fp_isi2024: bool = False,
    fp_por_regiones_isi2024: bool = False,
    fp_griddata_isi2024: bool = False,
) -> list[dict]:
    """Convierte ciclos y cargas del Stress Report en entradas de A.6.2.1."""
    requeridas_ciclos = {
        "Service Level",
        "Loading Condition",
        columna_ciclos,
    }

    faltantes = sorted(
        requeridas_ciclos - set(df_cycles.columns)
    )

    if faltantes:
        raise KeyError(
            f"La tabla de ciclos no contiene {faltantes}."
        )

    r_i = _valor_finito(
        "TP.r_final",
        geometria_TP["r_final"],
    )

    w = _valor_finito(
        "TP.w_final",
        geometria_TP["w_final"],
    )

    if r_i <= 0.0 or w <= 0.0:
        raise ValueError(
            "TP debe producir r_final y w_final positivos."
        )

    rho = _valor_finito("rho_mm", rho_mm)

    if rho <= 0.0:
        raise ValueError(
            "rho_mm debe ser mayor que cero."
        )

    sigma_residual = _valor_finito(
        "sigma_res_MPa",
        sigma_res_MPa,
    )

    orientacion = _orientacion_componente(
        orientacion_falla
    )

    profundidad = _valor_finito(
        "Depth",
        fila_indicacion["Depth"],
    )

    longitud = _valor_finito(
        "Length",
        fila_indicacion["Length"],
    )

    ancho = _valor_finito(
        "Width",
        fila_indicacion["Width"],
    )

    ancho_aplicabilidad = (
        ancho
        if orientacion == "axial"
        else longitud
    )

    # La selección delta_K/kt se realiza automáticamente.
    # Si corresponde kt, debe recibirse el valor calculado previamente.
    seleccion_metodo = seleccionar_metodo_S_A_6_2_3(
        ancho_falla_mm=ancho_aplicabilidad,
        profundidad_falla_mm=profundidad,
        k_t=k_t,
        usar_delta_K_conservador=usar_delta_K_conservador,
        motivo_kt_no_aplicable=motivo_kt_no_aplicable,
    )

    # Geometría proyectada a fin del período. Los factores dependen de la
    # indicación y se calculan una sola vez para todos sus transitorios.
    opciones_fp = (interpolar_fp_isi2024, fp_por_regiones_isi2024, fp_griddata_isi2024)
    if not all(isinstance(opcion, bool) for opcion in opciones_fp):
        raise TypeError("Las opciones de interpolación de Fp deben ser booleanas.")
    es_delta_k_axial = orientacion == "axial" and seleccion_metodo["metodo_S"] == "delta_K"
    if sum(opciones_fp) > 1:
        raise ValueError("Seleccioná un único método de interpolación de Fp.")
    if any(opciones_fp) and not es_delta_k_axial:
        raise ValueError("La interpolación de Fp de ISI 2024 se ensayó para ΔK axial.")
    factores = None
    if es_delta_k_axial:
        dimensiones = (profundidad, longitud / 2, w, r_i, r_i + w)
        if fp_griddata_isi2024:
            factores = factores_griddata_isi2024(*dimensiones)
        elif interpolar_fp_isi2024 or fp_por_regiones_isi2024:
            factores = factores_profundos_isi2024(*dimensiones, por_regiones=fp_por_regiones_isi2024)
        else:
            factores = funcion_Fp_y_Fm_DP_A_5_7_8_CORREGIDA(*dimensiones)

    ciclos = []

    filas = df_cycles.dropna(
        subset=["Loading Condition"]
    )

    for _, fila_ciclo in filas.iterrows():
        nombre = str(
            fila_ciclo["Loading Condition"]
        ).strip()

        if nombre.lower() == "total":
            continue

        if nombre not in service_conditions:
            raise KeyError(
                f"No existe service_conditions[{nombre!r}] "
                "para este ciclo."
            )

        cargas = service_conditions[nombre]

        requeridas_carga = {
            "P_max_MPa",
            "P_min_MPa",
            "F_axial_max_N",
            "F_axial_min_N",
            "M_bend_max_Nmm",
            "M_bend_min_Nmm",
        }

        faltantes_carga = sorted(
            requeridas_carga - set(cargas)
        )

        if faltantes_carga:
            raise KeyError(
                f"service_conditions[{nombre!r}] no contiene "
                f"{faltantes_carga}."
            )

        p_max = _valor_finito(
            f"{nombre}.P_max_MPa",
            cargas["P_max_MPa"],
        )

        p_min = _valor_finito(
            f"{nombre}.P_min_MPa",
            cargas["P_min_MPa"],
        )

        if orientacion == "axial":
            sigma_max = float(
                sigma_h_total(
                    p_max,
                    r_i,
                    w,
                    sigma_residual,
                )
            )

            sigma_min = float(
                sigma_h_total(
                    p_min,
                    r_i,
                    w,
                    sigma_residual,
                )
            )

            semilongitud = longitud / 2.0

        else:
            sigma_max = float(
                sigma_a_total(
                    p_max,
                    r_i,
                    w,
                    cargas["F_axial_max_N"],
                    cargas["M_bend_max_Nmm"],
                    sigma_residual,
                )
            )

            sigma_min = float(
                sigma_a_total(
                    p_min,
                    r_i,
                    w,
                    cargas["F_axial_min_N"],
                    cargas["M_bend_min_Nmm"],
                    sigma_residual,
                )
            )

            semilongitud = ancho / 2.0

        ciclo = {
            "nombre": nombre,
            "service_level": str(
                fila_ciclo["Service Level"]
            ).strip(),
            "n_i": _valor_finito(
                f"{nombre}.{columna_ciclos}",
                fila_ciclo[columna_ciclos],
            ),
            "metodo_S": seleccion_metodo["metodo_S"],
            "procedimiento_S": (
                seleccion_metodo["procedimiento_S"]
            ),
            "motivo_seleccion_S": (
                seleccion_metodo["motivo"]
            ),
            "seleccion_metodo_S": dict(
                seleccion_metodo
            ),
            "sigma_max_MPa": sigma_max,
            "sigma_min_MPa": sigma_min,
            "rho_mm": rho,
            "ancho_falla_mm": ancho_aplicabilidad,
            "profundidad_falla_mm": profundidad,
            "p_max_MPa": p_max,
            "p_min_MPa": p_min,
            "r_final_mm": r_i,
            "w_final_mm": w,
            "semilongitud_grieta_equivalente_mm": (
                semilongitud
            ),
            "orientacion_falla": orientacion,
        }

        if seleccion_metodo["metodo_S"] == "delta_K":
            KI = calcular_rango_KI_equivalente_A_6_2_3_2(
                tipo_falla=orientacion,
                a_mm=profundidad,
                semilongitud_mm=semilongitud,
                p_max_MPa=p_max,
                p_min_MPa=p_min,
                r_i_mm=r_i,
                w_mm=w,
                sigma_res_MPa=sigma_residual,
                r_o_mm=r_i + w,
                punto="profundo",
                tipo_circunf="parcial",
                sigma_max_MPa=sigma_max,
                sigma_min_MPa=sigma_min,
                factores_axiales_profundos=factores,
            )
            if factores is not None:
                ciclo["Fp"], ciclo["Fm"] = factores

            ciclo.update(
                {
                    "KI_max_MPa_sqrt_m": (
                        KI["KI_max_MPa_sqrt_m"]
                    ),
                    "KI_min_MPa_sqrt_m": (
                        KI["KI_min_MPa_sqrt_m"]
                    ),
                }
            )

        else:
            ciclo.update(
                {
                    "k_t": seleccion_metodo["k_t"],
                    "origen_k_t": (
                        seleccion_metodo["origen_k_t"]
                    ),
                }
            )

        # Debe permanecer dentro del for.
        ciclos.append(ciclo)

    if not ciclos:
        raise ValueError(
            "No se encontraron condiciones de carga para A.6.2."
        )

    return ciclos

def _cycle_types_mecanicamente_equivalentes_A_6_2_4_3(
    ciclo_1: Mapping[str, object],
    ciclo_2: Mapping[str, object],
    *,
    rel_tol: float = 1.0e-12,
    abs_tol: float = 1.0e-9,
) -> bool:
    """Indica si dos tipos producen el mismo S y la misma curva N."""
    campos_texto = (
        "metodo_S",
        "orientacion_falla",
    )

    for campo in campos_texto:
        if str(ciclo_1.get(campo, "")) != str(
            ciclo_2.get(campo, "")
        ):
            return False

    metodo_S = str(
        ciclo_1.get("metodo_S", "")
    )

    campos_numericos = (
        "sigma_min_MPa",
        "sigma_max_MPa",
        "rho_mm",
        "ancho_falla_mm",
        "profundidad_falla_mm",
        "r_final_mm",
        "w_final_mm",
        "semilongitud_grieta_equivalente_mm",
    )

    if metodo_S == "delta_K":
        campos_numericos += (
            "KI_min_MPa_sqrt_m",
            "KI_max_MPa_sqrt_m",
        )

    elif metodo_S == "kt":
        campos_numericos += ("k_t",)

    else:
        return False

    for campo in campos_numericos:
        if campo not in ciclo_1 or campo not in ciclo_2:
            return False

        valor_1 = _valor_finito(
            f"ciclo_1.{campo}",
            ciclo_1[campo],
        )

        valor_2 = _valor_finito(
            f"ciclo_2.{campo}",
            ciclo_2[campo],
        )

        if not math.isclose(
            valor_1,
            valor_2,
            rel_tol=rel_tol,
            abs_tol=abs_tol,
        ):
            return False

    return True


def ejecutar_A_6_2_desde_tablas(
    *,
    df: pd.DataFrame,
    df_root_radius: pd.DataFrame,
    sigma_res: pd.DataFrame,
    df_cycles: pd.DataFrame,
    service_conditions: Mapping[str, Mapping[str, object]],
    parametros: ParametrosEvaluacion2012 | ParametrosEvaluacion2024 | None = None,
    t_SE: float = 214_016.0,
    t_referencia_geometria: float | None = None,
    interpolar_fp_isi2024: bool = False,
    fp_por_regiones_isi2024: bool = False,
    fp_griddata_isi2024: bool = False,
    t_fin: float = 232_000.0,
    t_PT_instalacion: float = 0.0,
    columna_ciclos: str = COLUMNA_CICLOS_INSPECCION_A_EOE,
    superposicion_ciclos_evaluada: bool = False,
    usar_plan_superposicion_propuesto: bool = False,
    plan_superposicion_A_6_2_4_3: (
        Iterable[Mapping[str, object]] | None
    ) = None,
    permitir_extrapolacion_superior: bool = False,
    intersecta_marca_brunido_por_indicacion: (
        Mapping[str, bool] | None
    ) = None,
) -> dict:
    """Ejecuta A.6.2 para las indicaciones incluidas en Root radius.

    Si se omite ``t_referencia_geometria``, se usa ``t_SE``.

    La reproducción ISI 2024 usa delta_K con fp_griddata_isi2024=True.
    Las variantes son excluyentes. Con interpolar_fp_isi2024
    se usa la transición de Fp ensayada para componentes axiales de poca
    profundidad. fp_por_regiones_isi2024 activa el tramo somero por regiones
    usado con las tres componentes axiales del estudio.

    Por hipótesis del proyecto, la única tabla ``sigma_res`` suministrada se
    utiliza en ambas orientaciones de falla.
    """
    if not isinstance(superposicion_ciclos_evaluada, bool):
        raise TypeError(
            "superposicion_ciclos_evaluada debe ser bool."
        )

    if not isinstance(usar_plan_superposicion_propuesto, bool):
        raise TypeError(
            "usar_plan_superposicion_propuesto debe ser bool."
        )

    if (
        intersecta_marca_brunido_por_indicacion is not None
        and not isinstance(
            intersecta_marca_brunido_por_indicacion,
            Mapping,
        )
    ):
        raise TypeError(
            "intersecta_marca_brunido_por_indicacion "
            "debe ser un Mapping o None."
        )

    if (
        usar_plan_superposicion_propuesto
        and plan_superposicion_A_6_2_4_3 is not None
    ):
        raise ValueError(
            "Use el plan propuesto o un plan personalizado, no ambos."
        )

    if usar_plan_superposicion_propuesto:
        plan_activo = tuple(
            PLAN_SUPERPOSICION_PROPUESTO_A_6_2_4_3
        )
        modo_superposicion = (
            "propuesta_conservadora_A_6_2_4_3"
        )

    elif plan_superposicion_A_6_2_4_3 is not None:
        plan_activo = tuple(
            dict(combinacion)
            for combinacion in plan_superposicion_A_6_2_4_3
        )

        if not plan_activo:
            raise ValueError(
                "plan_superposicion_A_6_2_4_3 no puede estar vacío."
            )

        modo_superposicion = (
            "plan_personalizado_A_6_2_4_3"
        )

    else:
        plan_activo = None
        modo_superposicion = (
            "confirmada_externamente_sin_transformar_cycle_types"
            if superposicion_ciclos_evaluada
            else "pendiente"
        )

    superposicion_evaluada_efectiva = (
        superposicion_ciclos_evaluada
        or plan_activo is not None
    )

    if t_referencia_geometria is None:
        t_referencia_geometria = t_SE

    auditoria = validar_uniones_A_6_2(
        df,
        df_root_radius,
        sigma_res,
    )

    TP = construir_TP_fin_evaluacion_A_6_2(
    df,
    parametros=parametros,

    # Las dimensiones de df fueron medidas en la inspección.
    t_SE=t_referencia_geometria,

    t_fin=t_fin,
    t_PT_instalacion=t_PT_instalacion,
    )

    indices_isi = {
        clave_indicacion(
            row["Channel"],
            row["Indic."],
        ): indice
        for indice, (_, row) in enumerate(df.iterrows())
    }

    residuales = {
        str(row["Indic."]).strip(): _valor_finito(
            "sigma_res [MPa]",
            row["sigma_res [MPa]"],
        )
        for _, row in sigma_res.iterrows()
    }

    datos_interseccion = (
        intersecta_marca_brunido_por_indicacion or {}
    )

    resultados = []
    resumen = []

    for _, fila_radio in df_root_radius.iterrows():
        clave = clave_indicacion(
            fila_radio["Channel"],
            fila_radio["Indic."],
        )

        indice = indices_isi[clave]
        fila = df.iloc[indice]
        geometria = TP[indice]

        orientacion = _orientacion_componente(
            fila_radio["Component"]
        )
        clave_caso = f"{clave}|{orientacion}"

        rho_mm = _valor_finito(
            f"{clave}.Root radius [mm]",
            fila_radio["Root radius [mm]"],
        )

        # Aplicación conservadora de D.4.
        rho_efectivo_mm = min(rho_mm, 0.150)

        profundidad_mm = _valor_finito(
            f"{clave}.Depth",
            fila["Depth"],
        )

        longitud_mm = _valor_finito(
            f"{clave}.Length",
            fila["Length"],
        )

        ancho_mm = _valor_finito(
            f"{clave}.Width",
            fila["Width"],
        )

        # Dimensión perpendicular a la orientación de la falla.
        ancho_aplicabilidad_mm = (
            ancho_mm
            if orientacion == "axial"
            else longitud_mm
        )

        aplicabilidad_delta_K = (
            verificar_aplicabilidad_A_6_2_3_2(
                ancho_falla_mm=ancho_aplicabilidad_mm,
                profundidad_falla_mm=profundidad_mm,
            )
        )

        # Prueba comparativa: aplicar delta_K a todas las indicaciones.
        forzar_delta_K_todas = True

        k_t = None
        resultado_kt = None
        usar_delta_K_conservador = (
            forzar_delta_K_todas
            and not aplicabilidad_delta_K["ancho_menor_que_2a"]
        )
        motivo_kt_no_aplicable = (
            "Método delta_K forzado para la comparación con el proveedor."
            if usar_delta_K_conservador
            else None
        )

        # El cálculo de k_t queda disponible si se restaura la selección
        # automática cambiando forzar_delta_K_todas a False.
        if (
            not aplicabilidad_delta_K["ancho_menor_que_2a"]
            and not forzar_delta_K_todas
        ):
            if clave not in datos_interseccion:
                raise ValueError(
                    f"{clave}: se seleccionó automáticamente el "
                    "método kt, pero falta indicar si la BPF "
                    "intersecta una marca de bruñido."
                )

            intersecta_marca = datos_interseccion[clave]

            if not isinstance(intersecta_marca, bool):
                raise TypeError(
                    f"{clave}: el valor de "
                    "intersecta_marca_brunido debe ser True o False."
                )

            argumentos_kt = {
                "profundidad_falla_mm": profundidad_mm,
                "rho_mm": rho_efectivo_mm,
                "ancho_circunferencial_falla_mm": ancho_mm,
                "longitud_axial_falla_mm": longitud_mm,
                "espesor_pared_mm": _valor_finito(
                    f"{clave}.w_final",
                    geometria["w_final"],
                ),
                "intersecta_marca_brunido": intersecta_marca,
            }

            resultado_redondo = calcular_k_t_A_6_2_3_3_2(
                **argumentos_kt,
                tipo_fondo="redondo",
            )
            resultado_plano = calcular_k_t_A_6_2_3_3_2(
                **argumentos_kt,
                tipo_fondo="plano",
            )

            alternativas_kt = (
                ("redondo", resultado_redondo),
                ("plano", resultado_plano),
            )
            tipo_fondo_controlante, resultado_controlante = max(
                alternativas_kt,
                key=lambda alternativa: alternativa[1]["k_t"],
            )
            resultado_kt = dict(resultado_controlante)
            resultado_kt.update(
                {
                    "k_t_redondo": resultado_redondo["k_t"],
                    "k_t_plano": resultado_plano["k_t"],
                    "tipo_fondo_controlante": tipo_fondo_controlante,
                    "criterio_tipo_fondo": (
                        "envolvente_conservadora_redondo_plano"
                    ),
                    "intersecta_marca_brunido": intersecta_marca,
                    "origen_k_t": "CSA N285.8-15 A.6.2.3.3.2",
                    "tipo_indicacion_asumido": "bearing_pad_fretting",
                }
            )
            k_t = resultado_kt["k_t"]

        ciclos_individuales = (
            preparar_ciclos_desde_service_conditions_A_6_2_1(
                fila_indicacion=fila,
                geometria_TP=geometria,
                rho_mm=rho_efectivo_mm,
                sigma_res_MPa=residuales[clave],
                orientacion_falla=orientacion,
                k_t=k_t,
                usar_delta_K_conservador=(
                    usar_delta_K_conservador
                ),
                motivo_kt_no_aplicable=(
                    motivo_kt_no_aplicable
                ),
                df_cycles=df_cycles,
                service_conditions=service_conditions,
                columna_ciclos=columna_ciclos,
                interpolar_fp_isi2024=interpolar_fp_isi2024,
                fp_por_regiones_isi2024=fp_por_regiones_isi2024,
                fp_griddata_isi2024=fp_griddata_isi2024,
            )
        )

        metodos_indicacion = {
            ciclo["metodo_S"]
            for ciclo in ciclos_individuales
        }
        if metodos_indicacion != {"delta_K"}:
            raise RuntimeError(
                f"{clave}: se esperaba exclusivamente delta_K, "
                f"pero se obtuvo {metodos_indicacion}."
            )

        for ciclo in ciclos_individuales:
            ciclo["rho_original_mm"] = rho_mm
            ciclo["rho_efectivo_D4_mm"] = rho_efectivo_mm
            ciclo["rho_limitado_a_0_150_mm"] = (
                rho_mm > 0.150
            )

            if resultado_kt is not None:
                ciclo["origen_k_t"] = (
                    resultado_kt["origen_k_t"]
                )
                ciclo["detalle_k_t"] = dict(resultado_kt)

        if plan_activo is None:
            superposicion = None
            ciclos = ciclos_individuales

        else:
            superposicion = (
                generar_cycle_types_propuestos_A_6_2_4_3(
                    ciclos_individuales,
                    metodo_S=(
                        ciclos_individuales[0]["metodo_S"]
                    ),
                    plan_superposicion=plan_activo,
                )
            )
            ciclos = superposicion["cycle_types"]

        try:
            evaluacion = evaluar_iniciacion_fatiga_A_6_2_1(
                fin_evaluacion=t_fin,
                historial_transitorios=ciclos,
                orientacion_falla=orientacion,
                tiempo_formacion=t_SE,
                historial_ya_acotado=True,
                modelo_curva_axial="deterministico",
                parametros_curva={
                    "rho_um": 1_000.0 * rho_efectivo_mm,
                    "permitir_extrapolacion_superior": (
                        permitir_extrapolacion_superior
                    ),
                },
                rho_um_por_defecto=(
                    1_000.0 * rho_efectivo_mm
                ),
                superposicion_ciclos_evaluada=(
                    superposicion_evaluada_efectiva
                ),
            )

        except ValueError as error:
            evaluacion = None
            estado = "fuera_de_rango_o_entrada_invalida"
            mensaje = str(error)
            U = None
            cumple = None
            ciclo_controlante = None
            valores_S = []

            for ciclo in ciclos:
                delta_sigma = abs(
                    ciclo["sigma_max_MPa"]
                    - ciclo["sigma_min_MPa"]
                )

                if ciclo["metodo_S"] == "kt":
                    valor_S = (
                        0.435
                        * ciclo["k_t"]
                        * delta_sigma
                    )

                else:
                    valor_S = (
                        0.435 * delta_sigma
                        + 0.5
                        * abs(
                            ciclo["KI_max_MPa_sqrt_m"]
                            - ciclo["KI_min_MPa_sqrt_m"]
                        )
                        / math.sqrt(
                            rho_efectivo_mm / 1_000.0
                        )
                    )

                valores_S.append(valor_S)

            S_max = max(valores_S)

        else:
            estado = "evaluado"
            mensaje = ""

            U = evaluacion["uso_acumulado"]["U_acumulado"]

            cumple_uso_individual = (
                evaluacion[
                    "cumple_prevencion_iniciacion_fatiga"
                ]
            )

            cumple = (
                cumple_uso_individual
                if superposicion_evaluada_efectiva
                else None
            )

            if plan_activo is not None:
                estado = (
                    "evaluado_con_superposicion_propuesta"
                )
                mensaje = (
                    "Conclusión condicionada al plan conservador de "
                    "superposición A.6.2.4.3; debe justificarse la "
                    "coincidencia temporal con el historial o "
                    "Stress Report."
                )

            elif not superposicion_ciclos_evaluada:
                estado = (
                    "evaluado_pendiente_superposicion"
                )
                mensaje = (
                    "U se calculó por tipos de ciclo individuales; "
                    "falta confirmar A.6.2.4.3 para emitir la "
                    "conclusión normativa."
                )

            ciclos_con_S = evaluacion["ciclos_con_S"]

            controlante = max(
                ciclos_con_S,
                key=lambda ciclo: ciclo["S_MPa"],
            )

            ciclo_controlante = controlante["nombre"]
            S_max = controlante["S_MPa"]

        if evaluacion is None:
            cumple_uso_individual = None

        detalle = {
            "clave_indicacion": clave,
            "clave_caso": clave_caso,
            "indice_ISI2012": indice,
            "orientacion_falla": orientacion,
            "tipo_indicacion_asumido": (
                fila.get("Characteristics")
                if isinstance(parametros, ParametrosEvaluacion2024)
                else "bearing_pad_fretting"
            ),
            "rho_original_mm": rho_mm,
            "rho_efectivo_D4_mm": rho_efectivo_mm,
            "rho_limitado_a_0_150_mm": (
                rho_mm > 0.150
            ),
            "metodo_S_seleccionado": (
                ciclos_individuales[0]["metodo_S"]
            ),
            "k_t": k_t,
            "detalle_k_t": (
                dict(resultado_kt)
                if resultado_kt is not None
                else None
            ),
            "delta_K_conservador_fuera_rango_principal": (
                usar_delta_K_conservador
            ),
            "motivo_kt_no_aplicable": motivo_kt_no_aplicable,
            "sigma_res_MPa": residuales[clave],
            "hipotesis_tension_residual": (
                "mismo_valor_para_orientacion_axial_y_circunferencial"
            ),
            "geometria_TP": geometria,
            "dimensiones_falla": {
                "Length_mm": longitud_mm,
                "Width_mm": ancho_mm,
                "Depth_mm": profundidad_mm,
            },
            "ciclos_individuales": ciclos_individuales,
            "ciclos_preparados": ciclos,
            "superposicion_A_6_2_4_3": superposicion,
            "modo_superposicion": modo_superposicion,
            "evaluacion_A_6_2": evaluacion,
            "estado": estado,
            "mensaje": mensaje,
        }

        resultados.append(detalle)

        resumen.append(
            {
                "Indic.": clave,
                "Caso": clave_caso,
                "Component": orientacion,
                "rho_original_mm": rho_mm,
                "rho_efectivo_D4_mm": rho_efectivo_mm,
                "metodo_S": (
                    ciclos_individuales[0]["metodo_S"]
                ),
                "k_t": k_t,
                "delta_K_conservador_fuera_rango_principal": (
                    usar_delta_K_conservador
                ),
                "motivo_kt_no_aplicable": motivo_kt_no_aplicable,
                "k_t_redondo": (
                    resultado_kt["k_t_redondo"]
                    if resultado_kt is not None
                    else None
                ),
                "k_t_plano": (
                    resultado_kt["k_t_plano"]
                    if resultado_kt is not None
                    else None
                ),
                "tipo_fondo_controlante": (
                    resultado_kt["tipo_fondo_controlante"]
                    if resultado_kt is not None
                    else None
                ),
                "intersecta_marca_brunido": (
                    resultado_kt[
                        "intersecta_marca_brunido"
                    ]
                    if resultado_kt is not None
                    else None
                ),
                "r_final_mm": geometria["r_final"],
                "w_final_mm": geometria["w_final"],
                "S_max_MPa": S_max,
                "ciclo_controlante": ciclo_controlante,
                "U_acumulado": U,
                "cumple_uso_individual": (
                    cumple_uso_individual
                ),
                "cumple_A_6_2": cumple,
                "modo_superposicion": modo_superposicion,
                "n_ciclos_originales": math.fsum(
                    ciclo["n_i"]
                    for ciclo in ciclos_individuales
                ),
                "n_ciclos_evaluados": math.fsum(
                    ciclo["n_i"]
                    for ciclo in ciclos
                ),
                "estado": estado,
                "mensaje": mensaje,
                "Fp": ciclos_individuales[0].get("Fp"),
                "Fm": ciclos_individuales[0].get("Fm"),
                "interpolar_fp_isi2024": interpolar_fp_isi2024,
                "fp_por_regiones_isi2024": fp_por_regiones_isi2024,
                "fp_griddata_isi2024": fp_griddata_isi2024,
            }
        )

    return {
        "auditoria_entradas": auditoria,
        "hipotesis_tension_residual": (
            "mismo_valor_para_orientacion_axial_y_circunferencial"
        ),
        "periodo": {
            "t_inicio_fatiga_EFPH": float(t_SE),
            "t_referencia_geometria_EFPH": float(
                t_referencia_geometria
            ),
            "t_fin_EFPH": float(t_fin),
            "duracion_fatiga_EFPH": (
                float(t_fin) - float(t_SE)
            ),
            "duracion_proyeccion_geometrica_EFPH": (
                float(t_fin)
                - float(t_referencia_geometria)
            ),
            "columna_ciclos": columna_ciclos,
        },
        "TP": TP,
        "resumen": resumen,
        "resultados_por_indicacion": resultados,
        "superposicion_ciclos_evaluada": (
            superposicion_evaluada_efectiva
        ),
        "modo_superposicion": modo_superposicion,
        "plan_superposicion_A_6_2_4_3": (
            [
                dict(combinacion)
                for combinacion in plan_activo
            ]
            if plan_activo is not None
            else None
        ),
        "conclusion_condicionada_a_hipotesis": (
            plan_activo is not None
        ),
        "referencia_normativa": (
            "CSA N285.8-15 A.6.2.1 a A.6.2.4"
        ),
    }
