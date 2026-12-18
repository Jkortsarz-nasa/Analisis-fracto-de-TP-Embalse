"""Normalización y resumen de resultados por nivel de servicio.

Código modularizado a partir de ``Versión final(3).ipynb``.
Las ecuaciones, unidades y comentarios técnicos se preservaron.
"""

import pandas as pd
import numpy as np

def obtener_valor(dic_resultados, nombre_tabla, ind):
    """
    Extrae dic_resultados[nombre_tabla][ind] como float.
    """
    valor = dic_resultados[nombre_tabla][ind]

    if isinstance(valor, np.generic):
        valor = valor.item()

    return float(valor)


def extraer_minimos_por_nivel(dic_resultados, nombre_resultado, Tablas_SF, ind=31):
    """
    Recorre resultados por nivel A, B, C, D y obtiene:
    - detalle de todos los valores
    - mínimo por nivel
    - mínimo global del bloque
    """

    detalle = []
    errores = []

    for nivel in ["A", "B", "C", "D"]:

        nombred = f"Table_{nivel}"
        nombreD = f"tablas_{nivel}"

        for X in range(1, len(Tablas_SF[nombreD]) + 1):

            nombre_tabla = f"{nombred}_{X}"

            try:
                valor = obtener_valor(dic_resultados, nombre_tabla, ind)

                detalle.append({
                    "Resultado": nombre_resultado,
                    "Nivel": nivel,
                    "Tabla": nombre_tabla,
                    "Indice": ind,
                    "Valor": valor
                })

            except Exception as e:
                errores.append({
                    "Resultado": nombre_resultado,
                    "Nivel": nivel,
                    "Tabla": nombre_tabla,
                    "Indice": ind,
                    "Error": str(e)
                })

    df_detalle = pd.DataFrame(detalle)
    df_errores = pd.DataFrame(errores)

    if df_detalle.empty:
        return df_detalle, pd.DataFrame(), pd.DataFrame(), df_errores

    # Mínimo por nivel
    idx_min_nivel = df_detalle.groupby(["Resultado", "Nivel"])["Valor"].idxmin()
    df_min_nivel = df_detalle.loc[idx_min_nivel].reset_index(drop=True)

    # Mínimo global de ese resultado
    idx_min_global = df_detalle["Valor"].idxmin()
    df_min_global = df_detalle.loc[[idx_min_global]].reset_index(drop=True)

    return df_detalle, df_min_nivel, df_min_global, df_errores

# bloques_resultados = [
#     ("SF_axial", resultados_min_SF),
#     ("SF_circunferencial", resultados_min_SF_circ),
#     ("Sigma_SF_axial", resultados_sigma_min_SF),
#     ("Sigma_SF_circunferencial", resultados_sigma_min_SF_circ),
# ]


import pandas as pd
import numpy as np

def valor_a_float(valor):
    """
    Convierte valores numpy/listas simples a float.
    """
    if isinstance(valor, np.generic):
        return float(valor.item())

    if isinstance(valor, (list, tuple, np.ndarray)):
        if len(valor) == 0:
            return np.nan
        return float(valor[0])

    return float(valor)


def extraer_resultados_para_todas_las_ind(
    dic_resultados,
    nombre_resultado,
    Tablas_SF,
    df,
    niveles=("A", "B", "C", "D")
):
    """
    Extrae todos los valores de un diccionario de resultados para todas las indicaciones.

    Devuelve:
    - df_detalle: todos los valores por indicación, nivel y tabla.
    - df_min_nivel: mínimo por indicación y nivel.
    - df_min_global: mínimo global por indicación, indicando nivel y tabla.
    """

    filas = []
    errores = []

    n_ind = len(df)

    for ind in range(n_ind):

        for nivel in niveles:

            nombred = f"Table_{nivel}"
            nombreD = f"tablas_{nivel}"

            for X in range(1, len(Tablas_SF[nombreD]) + 1):

                nombre_tabla = f"{nombred}_{X}"

                try:
                    valor = valor_a_float(dic_resultados[nombre_tabla][ind])

                    fila = {
                        "Resultado": nombre_resultado,
                        "ind": ind,
                        "Nivel": nivel,
                        "Tabla": nombre_tabla,
                        "Valor": valor,
                    }

                    if "Channel" in df.columns:
                        fila["Channel"] = df["Channel"].iloc[ind]

                    if "Indic." in df.columns:
                        fila["Indic."] = df["Indic."].iloc[ind]

                    filas.append(fila)

                except Exception as e:
                    errores.append({
                        "Resultado": nombre_resultado,
                        "ind": ind,
                        "Nivel": nivel,
                        "Tabla": nombre_tabla,
                        "Error": str(e)
                    })

    df_detalle = pd.DataFrame(filas)
    df_errores = pd.DataFrame(errores)

    if df_detalle.empty:
        return df_detalle, pd.DataFrame(), pd.DataFrame(), df_errores

    # Mínimo por indicación y nivel
    idx_min_nivel = (
        df_detalle
        .dropna(subset=["Valor"])
        .groupby(["Resultado", "ind", "Nivel"])["Valor"]
        .idxmin()
    )

    df_min_nivel = df_detalle.loc[idx_min_nivel].reset_index(drop=True)

    # Mínimo global por indicación, entre todos los niveles y tablas
    idx_min_global = (
        df_detalle
        .dropna(subset=["Valor"])
        .groupby(["Resultado", "ind"])["Valor"]
        .idxmin()
    )

    df_min_global = df_detalle.loc[idx_min_global].reset_index(drop=True)

    return df_detalle, df_min_nivel, df_min_global, df_errores


import pandas as pd
import numpy as np

def valor_a_float(valor):
    """
    Convierte valores numpy/listas simples a float.
    """
    if isinstance(valor, np.generic):
        return float(valor.item())

    if isinstance(valor, (list, tuple, np.ndarray)):
        if len(valor) == 0:
            return np.nan
        return float(valor[0])

    return float(valor)


def extraer_resultados_para_todas_las_ind(
    dic_resultados,
    nombre_resultado,
    Tablas_SF,
    df,
    niveles=("A", "B", "C", "D")
):
    """
    Extrae todos los valores de un diccionario de resultados para todas las indicaciones.

    Devuelve:
    - df_detalle: todos los valores por indicación, nivel y tabla.
    - df_min_nivel: mínimo por indicación y nivel.
    - df_min_global: mínimo global por indicación, indicando nivel y tabla.
    """

    filas = []
    errores = []

    n_ind = len(df)

    for ind in range(n_ind):

        for nivel in niveles:

            nombred = f"Table_{nivel}"
            nombreD = f"tablas_{nivel}"

            for X in range(1, len(Tablas_SF[nombreD]) + 1):

                nombre_tabla = f"{nombred}_{X}"

                try:
                    valor = valor_a_float(dic_resultados[nombre_tabla][ind])

                    fila = {
                        "Resultado": nombre_resultado,
                        "ind": ind,
                        "Nivel": nivel,
                        "Tabla": nombre_tabla,
                        "Valor": valor,
                    }

                    if "Channel" in df.columns:
                        fila["Channel"] = df["Channel"].iloc[ind]

                    if "Indic." in df.columns:
                        fila["Indic."] = df["Indic."].iloc[ind]

                    filas.append(fila)

                except Exception as e:
                    errores.append({
                        "Resultado": nombre_resultado,
                        "ind": ind,
                        "Nivel": nivel,
                        "Tabla": nombre_tabla,
                        "Error": str(e)
                    })

    df_detalle = pd.DataFrame(filas)
    df_errores = pd.DataFrame(errores)

    if df_detalle.empty:
        return df_detalle, pd.DataFrame(), pd.DataFrame(), df_errores

    # Mínimo por indicación y nivel
    idx_min_nivel = (
        df_detalle
        .dropna(subset=["Valor"])
        .groupby(["Resultado", "ind", "Nivel"])["Valor"]
        .idxmin()
    )

    df_min_nivel = df_detalle.loc[idx_min_nivel].reset_index(drop=True)

    # Mínimo global por indicación, entre todos los niveles y tablas
    idx_min_global = (
        df_detalle
        .dropna(subset=["Valor"])
        .groupby(["Resultado", "ind"])["Valor"]
        .idxmin()
    )

    df_min_global = df_detalle.loc[idx_min_global].reset_index(drop=True)

    return df_detalle, df_min_nivel, df_min_global, df_errores
