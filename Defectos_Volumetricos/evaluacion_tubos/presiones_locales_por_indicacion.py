"""Paso 4 de ISI 2024. Escalado independiente de los extremos de presión de A-6."""

# Referencias del cálculo. Las páginas son las impresas en cada documento.
# Cuando difieren, se indica entre paréntesis la página del visor PDF.
#
# [ASD] 18-31100-ASD-016 Rev. 0, Assessment of Flaws Detected in the
#       2024 August Embalse Periodic Inspection.
# [DRP] 18RF-31100-DRP-001, Fuel Channel Stress Report. El ASD cita la
#       Rev. 1. La imagen disponible de la Tabla A-6 no identifica revisión.
# [DS]  18RF-31100-DS-001 Rev. 2, Fuel Channel Design Specification.
#       [ASD], §10, p. 24, identifica [DRP] y [DS] como refs. [4] y [5].
# [PIP] 153-31100-PIP-006516 / 18-31100-PIP-001 Rev. 0D1, Fuel Channel
#       Periodic Inspection: Embalse, 2024 August – Final Report.
#       La Tabla 10 consultada es de la Rev. 0D1 (diciembre de 2024).
#       [ASD], ref. [1], cita la Rev. 0 (octubre de 2025).

from pathlib import Path

import numpy as np
import pandas as pd

from evaluacion_tubos.datos_referencia import Table_B_1, service_conditions
from evaluacion_tubos.ejecucion_fatiga_A6_2 import clave_indicacion


def preparar_ciclos_2024(datos):
    """Conteos del ASD-016 y perfiles elegidos para reproducir los tres CUF."""
    ciclos = pd.read_csv(Path(datos) / "ciclos_tabla8.csv")
    nombres = ciclos["Loading Condition"]
    if len(ciclos) != 15 or nombres.duplicated().any() or not nombres.eq("Warmup/Cooldown").any():
        raise ValueError("Revisá los 15 transitorios de la Tabla 8, incluido Warmup/Cooldown.")

    # [ASD] §5.4 y Tabla 8. Los 62 ciclos incluyen los 38 del período.
    ciclos["n_CUF_2024"] = ciclos["n_42254_105000"]
    ciclos.loc[nombres.eq("Warmup/Cooldown"), "n_CUF_2024"] = 62

    # Hipótesis del estudio. En los casos 1, 8 y 9 de A-6 se mantienen
    # 15 psia. Los demás mínimos siguen la forma relativa de [DS] B-2.
    minimos = nombres.map(lambda nombre: service_conditions[nombre]["P_min_psia"])
    ciclos["perfil_min"] = np.where(minimos.eq(15), "fijo", "B-2")
    return ciclos


def leer_perfiles(datos):
    # [DS], Apéndice B, §§B.1–B.3, pp. 56–60 (PDF 73–77). Se usa la columna
    # de presión absoluta, MPa(a), en función de la distancia desde la entrada
    # del tubo, en m, para representar la variación axial de la presión.
    #
    # perfiles_DS001.csv contiene los siguientes perfiles de [DS].
    # B-2  Normal Cold Shutdown                             p. 58 (PDF 75)
    # B-3  Loss of Off-Site Load/Turbine Trip from 100% FP  p. 59 (PDF 76)
    # B-4  Loss of Class IV Power                           p. 60 (PDF 77)
    # B-5  Total Loss of Feedwater Supply from 100% FP      p. 60 (PDF 77)
    tabla = pd.read_csv(datos / "perfiles_DS001.csv")
    perfiles = {nombre: (grupo["x_m"].to_numpy(), grupo["P_MPa_a"].to_numpy())
                for nombre, grupo in tabla.groupby("perfil")}
    # B-1  Normal Full Power, [DS], p. 57 (PDF 74). El perfil de operación
    # a plena potencia ya está en Table_B_1 de datos_referencia.py.
    perfiles["B-1"] = (Table_B_1.iloc[:, 0].to_numpy(), Table_B_1["Presión (MPa(a))"].to_numpy())
    return perfiles


def presion_perfil(perfil, x_m, perfiles):
    """Presión local directa de la tabla en MPa(a), interpolada en la posición UT."""
    distancias, presiones = perfiles[perfil]
    if not (distancias[0] == 0 and np.all(np.diff(distancias) > 0)
            and np.isfinite(presiones).all() and np.all(presiones > 0)
            and distancias[0] <= x_m <= distancias[-1]):
        raise ValueError(f"{perfil}: perfil o distancia desde la entrada inválidos ({x_m} m).")
    return np.interp(x_m, distancias, presiones)


def factor_local(perfil, x_m, perfiles):
    # En preparar_ciclos_2024 se asigna "fijo" a los mínimos de 15 psia de
    # A-6 (casos 1, 8 y 9) para mantener la presión atmosférica en todo el tubo.
    if perfil == "fijo":
        return 1.0
    # Interpolación lineal entre puntos de [DS]. El cociente P(x)/P(0)
    # permite aplicar a A-6 la variación relativa del perfil elegido.
    # P(0) corresponde a la fila 0,00 m de "Distance from P/T Inlet".
    # Por ejemplo, B-4 da 12,800 MPa(a) allí y 12,850 en "Inlet E/F Entrance".
    return presion_perfil(perfil, x_m, perfiles) / perfiles[perfil][1][0]


def cargas_locales(ciclos, x_m, perfiles):
    # [ASD], §5.4, p. 14, remite a [DRP] para las cargas. En datos_referencia.py,
    # service_conditions toma el caso y los extremos de presión de [DRP],
    # Tabla A-6, "Variation of Pressure for Pressure Tube Cyclic Analysis".
    # La copia de A-6 consultada carece de número de página visible.
    # Los extremos en psia ya se convirtieron a MPa(a) en ese módulo.
    #
    # Alcance del escalado. [DS], Tabla G-1, nota (1), pp. 144–145 (PDF 161–162),
    # remite para fatiga a los rangos y ciclos en la entrada del canal de su
    # Tabla 4, pp. 42–44 (PDF 59–61). Aquí se ensaya una hipótesis para comparar
    # el CUF con [ASD]. Se escala cada extremo de A-6 por separado porque el
    # máximo y el mínimo pueden corresponder a distintos estados del canal.
    #
    # El CSV aporta perfil_max. preparar_ciclos_2024 define perfil_min
    # en memoria. [ASD] Tabla 8 aporta los transitorios y sus conteos.
    # - Máximos A. B-2 para Warmup/Cooldown por la condición fría de referencia
    #   y B-1 para los restantes por la condición de plena potencia.
    # - Máximos B. B-3 para Turbine Trip y B-5 para las dos pérdidas totales
    #   de agua de alimentación, por correspondencia con el evento. Para los
    #   demás se adopta B-4 por su carácter envolvente en [DS], §B.3, p. 59
    #   (PDF 76). En Reactor Trip, B-4 aproxima la distribución espacial del
    #   máximo del caso 7 de A-6. La presión base sigue siendo 1857 psia.
    # - Mínimos. B-2 para los variables y "fijo" para los de 15 psia.
    cargas, detalle = {}, []
    for _, fila in ciclos.iterrows():
        nombre = fila["Loading Condition"]
        base = service_conditions[nombre]
        if base["service_level"] != fila["Service Level"]:
            raise ValueError(f"{nombre}: revisar el nivel de servicio.")
        f_max = factor_local(fila["perfil_max"], x_m, perfiles)
        f_min = factor_local(fila["perfil_min"], x_m, perfiles)
        p_max = base["P_max_MPa"] * f_max
        p_min = base["P_min_MPa"] * f_min
        if p_max < p_min:
            raise ValueError(f"{nombre}: presión máxima inferior a la mínima.")
        # datos_referencia.py atribuye las cargas mecánicas a [DRP], Tabla A-7.
        # Se copian para el cálculo de tensiones. El factor local solo se aplica
        # a las presiones. La página de A-7 queda pendiente de verificación.
        local = dict(base, P_max_MPa=p_max, P_min_MPa=p_min, P_range_MPa=p_max - p_min)
        # Aplicar los mismos factores en ambas unidades de service_conditions.
        local["P_max_psia"] = base["P_max_psia"] * f_max
        local["P_min_psia"] = base["P_min_psia"] * f_min
        local["P_range_psia"] = local["P_max_psia"] - local["P_min_psia"]
        cargas[nombre] = local
        # [ASD], Tabla 8, p. 32, última columna. n_42254_105000 ya contiene
        # los ciclos prorrateados entre 42 254 y 105 000 EFPH.
        # Para iniciación en defectos volumétricos, [ASD], §5.4, p. 14, usa
        # 62 Warmup/Cooldown desde el inicio de vida, incluidos los 38 de
        # la Tabla 8. El paso 4 prepara n_CUF_2024 con esos 62 y los otros
        # 14 conteos de la tabla. Aquí se registran ambos valores para control.
        detalle.append({
            "transitorio": nombre, "n_tabla8": fila["n_42254_105000"],
            "n_entrada": fila["n_CUF_2024"], "caso_A6": base["case"],
            "perfil_max": fila["perfil_max"], "perfil_min": fila["perfil_min"],
            "P_max_A6_MPa": base["P_max_MPa"], "P_min_A6_MPa": base["P_min_MPa"],
            "f_max": f_max, "f_min": f_min, "P_max_MPa": p_max, "P_min_MPa": p_min,
        })
    return cargas, detalle


def preparar_entradas_presion_2024(datos_2024, df_2024, casos_2024, sigma_2024, ciclos_2024):
    """Arma los argumentos específicos por indicación y una tabla de presiones locales.

    datos_2024 es la carpeta que contiene perfiles_DS001.csv.
    Los demás argumentos son los DataFrames preparados en el paso 4.
    En la tabla devuelta, P_max_MPa y P_min_MPa son presiones absolutas locales.
    """
    perfiles = leer_perfiles(Path(datos_2024))
    entradas_por_indicacion = {}
    filas_presion = []
    for i, caso in casos_2024.iterrows():
        canal, numero = caso["Channel"], caso["Indic."]
        clave = clave_indicacion(canal, numero)
        if clave in entradas_por_indicacion:
            raise ValueError(f"{clave}: caso repetido en indicaciones.csv.")

        # ISI2024.xlsx, hoja "data". Según [ASD], Tabla 3, nota 1, p. 27,
        # Axial ubica el centro de la indicación en mm respecto de la cara E
        # del end fitting del lado A del reactor. Es el origen de la medición UT.
        # El espesor y el diámetro UT se pasan al cálculo de geometría. Para
        # contrastar el espesor y el radio interior calculados a 105 000 EFPH,
        # véanse [ASD], §5.3, p. 14, y Tabla 7, p. 31.
        fila = df_2024.loc[df_2024["Channel"].eq(canal) & df_2024["Indic."].eq(numero)]
        if len(fila) != 1:
            raise ValueError(f"{clave}: se esperaba una fila UT.")
        # Sigma_res_save_2024.xlsx se pasa a la evaluación de tensiones.
        # [ASD], §5.4, p. 14, descarta el aporte residual de la unión rolada
        # porque las indicaciones están a más de 40 mm del BM hacia el interior.
        residual = sigma_2024.loc[sigma_2024["Indic."].eq(clave)]
        if len(residual) != 1:
            raise ValueError(f"{clave}: se esperaba una fila de tensión residual.")

        # [PIP], Tabla 10, "Embalse 2024 Fuel Channel Length Measurements",
        # p. 30 (PDF 31). De allí provienen cara_A y BM_entrada_mm de
        # indicaciones.csv. La nota al pie identifica la medición de inserción.
        # Se adopta la marca de bruñido (BM) de entrada como x = 0 de [DS].
        # En O11 el flujo entra por A y se usa el Near-End BM (2341 mm).
        # En P17 sale por A y se usa el Far-End BM (8514 mm). Se invierte el
        # signo para medir en el sentido del flujo y se convierte de mm a m.
        sentido = {"Inlet": 1, "Outlet": -1}[caso["cara_A"]]
        x_m = sentido * (fila.iloc[0]["Axial"] - caso["BM_entrada_mm"]) / 1000
        cargas, detalle = cargas_locales(ciclos_2024, x_m, perfiles)

        # [ASD], §5.9.1, p. 18, adopta un radio de punta de 0,015 mm para
        # las componentes axiales volumétricas O11-3, P17-3 y P17-8.
        # indicaciones.csv lo entrega a la evaluación de fatiga. Su columna
        # U_informe procede de [ASD], Tabla 15, p. 39, y sirve para comparar
        # el CUF al final. Ambos datos son independientes del escalado de presión.
        entradas_por_indicacion[clave] = {
            "df": fila, "df_root_radius": casos_2024.loc[[i]],
            "sigma_res": residual, "service_conditions": cargas,
        }
        filas_presion.extend(dict(indicacion=clave, x_m=x_m, **r) for r in detalle)

    return entradas_por_indicacion, pd.DataFrame(filas_presion)
