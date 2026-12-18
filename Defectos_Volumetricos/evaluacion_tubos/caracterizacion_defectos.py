"""Caracterización, interacción y configuración de defectos planares.

Código modularizado a partir de ``Versión final(3).ipynb``.
Las ecuaciones, unidades y comentarios técnicos se preservaron.
"""

import pandas as pd

def clasificar_origen_falla_v2(tipo_fisico, orientacion=None):
    """
    Clasifica el tipo de falla según la Tabla 1 de CSA N285.8-15 y A.2.1
    Retorna: tipo de evaluación normativa correspondiente
    """
    tipo_fisico = tipo_fisico.lower()
    if tipo_fisico in [
        "bearing pad fretting", "debris fretting", "scores", "scratches",
        "crevice corrosion", "wall thinning", "mechanical damage"
    ]:
        return "Volumetric (seguir A.2.3)"
    elif tipo_fisico in ["crack", "lamination", "stringer", "manufacturing flaw"]:
        if orientacion is not None and abs(orientacion) < 10:
            return "Laminar (seguir A.2.2.3 y IWA-3360)"
        else:
            return "Planar (seguir A.2.2.2)"
    else:
        return "Tipo no definido (evaluación de ingeniería requerida)"


def caracterizar_falla_superficial(a, long_axial, long_circ):
    """
    Caracteriza una falla planar superficial según A.2.2.2.2
    """
    return {
        "Tipo": "Falla planar superficial",
        "a (profundidad)": a,
        "2c (longitud axial)": long_axial,
        "2b (longitud circunferencial)": long_circ
    }


def evaluar_multiples_fallas(a1, a2, Sz, Sθ, c1, c2, b1, b2):
    """
    Evalúa si múltiples fallas superficiales deben combinarse (A.2.2.2.3.1)
    """
    if Sz <= 0.5 * max(a1, a2) and Sθ <= 0.5 * max(a1, a2):
        return {
            "Combinación requerida": True,
            "2c combinado": 2 * c1 + Sz + 2 * c2,
            "2b combinado": 2 * b1 + Sθ + 2 * b2,
            "a combinado": max(a1, a2)
        }
    else:
        return {
            "Combinación requerida": False,
            "Nota": "Las fallas se evalúan individualmente"
        }


def reclasificar_falla_por_proximidad(a, S):
    """
    Reclasifica una falla subsuperficial como superficial si S < 0.4a (A.2.2.3 + IWA-3320)
    """
    if S < 0.4 * a:
        return "Falla subsuperficial reclasificada como superficial (S < 0.4a)"
    else:
        return "Falla subsuperficial se mantiene como subsuperficial"


def evaluar_fallas_laminares_combinadas(W1, l1, W2, l2, S1, S2, H, a1, a2):
    """
    Evalúa si dos fallas laminares deben combinarse según IWA-3360(b),
    y devuelve geometría combinada si corresponde (IWA-3360(c)).
    """
    criterio = 0.37 * min(W1, l1, W2, l2)
    criterio_h = 0.17 * min(W1, l1, W2, l2)

    cumple_S1 = S1 <= criterio
    cumple_S2 = S2 <= criterio
    cumple_H = H <= criterio_h

    combinar = cumple_S1 and cumple_S2 and cumple_H

    resultado = {
        "Combinar fallas laminares": combinar,
        "S1 cumple": cumple_S1,
        "S2 cumple": cumple_S2,
        "H cumple": cumple_H,
        "Umbral S1/S2": round(criterio, 3),
        "Umbral H": round(criterio_h, 3)
    }

    if combinar:
        W_comb = W1 + S1 + W2
        l_comb = l1 + S2 + l2
        a_comb = max(a1, a2)
        area_combinada = 0.75 * (W_comb * l_comb)

        resultado.update({
            "Ancho combinado (W)": W_comb,
            "Largo combinado (l)": l_comb,
            "Profundidad combinada (a)": a_comb,
            "Área proyectada equivalente": round(area_combinada, 3)
        })

    return resultado


def evaluar_interaccion_fallas_por_canal_v2(canal, lista_fallas):
    """
    Versión mejorada: evalúa combinación entre fallas planas y laminares, y siempre reporta
    dimensiones combinadas si corresponde.
    """
    combinaciones = []
    n = len(lista_fallas)

    for i in range(n):
        for j in range(i+1, n):
            falla_i = lista_fallas[i]
            falla_j = lista_fallas[j]
            tipo_i = falla_i["tipo"]
            tipo_j = falla_j["tipo"]

            if tipo_i == "Planar" and tipo_j == "Planar":
                Sz = falla_i["Sz"].get(j, None)
                Sθ = falla_i["Sθ"].get(j, None)
                if Sz is not None and Sθ is not None:
                    resultado = evaluar_multiples_fallas(
                        a1=falla_i["a"], a2=falla_j["a"],
                        Sz=Sz, Sθ=Sθ,
                        c1=falla_i["c"], c2=falla_j["c"],
                        b1=falla_i["b"], b2=falla_j["b"]
                    )
                    resultado.update({
                        "Canal": canal,
                        "Falla A": falla_i["id"],
                        "Falla B": falla_j["id"],
                        "Tipo": "Planar"
                    })
                    # renombrar dimensiones combinadas para uniformidad
                    if resultado["Combinación requerida"]:
                        resultado["Ancho combinado (2b)"] = resultado.pop("2b combinado")
                        resultado["Largo combinado (2c)"] = resultado.pop("2c combinado")
                        resultado["Profundidad combinada (a)"] = resultado.pop("a combinado")
                    combinaciones.append(resultado)

            elif tipo_i == "Laminar" and tipo_j == "Laminar":
                S1 = falla_i["Sz"].get(j, None)
                S2 = falla_i["Sθ"].get(j, None)
                H  = falla_i["H"].get(j, None)
                if S1 is not None and S2 is not None and H is not None:
                    resultado = evaluar_fallas_laminares_combinadas(
                        W1=falla_i["W"], l1=falla_i["l"],
                        W2=falla_j["W"], l2=falla_j["l"],
                        S1=S1, S2=S2, H=H,
                        a1=falla_i["a"], a2=falla_j["a"]
                    )
                    resultado.update({
                        "Canal": canal,
                        "Falla A": falla_i["id"],
                        "Falla B": falla_j["id"],
                        "Tipo": "Laminar"
                    })
                    # renombrar para compatibilidad
                    if resultado["Combinar fallas laminares"]:
                        resultado["Ancho combinado (2b)"] = resultado.pop("Ancho combinado (W)")
                        resultado["Largo combinado (2c)"] = resultado.pop("Largo combinado (l)")
                        resultado["Profundidad combinada (a)"] = resultado.pop("Profundidad combinada (a)")
                    combinaciones.append(resultado)

            elif "subsuperficial" in tipo_i.lower() or "subsuperficial" in tipo_j.lower():
                combinaciones.append({
                    "Canal": canal,
                    "Falla A": falla_i["id"],
                    "Falla B": falla_j["id"],
                    "Tipo": "Subsuperficial",
                    "Combinación requerida": False,
                    "Nota": "No se requiere combinación normativa para fallas subsuperficiales"
                })

    return combinaciones


def incorporar_reactor_a_face_configuration(
    df,
    ruta_excel="canales_hi_lattice_site.xlsx",
    col_channel_df="Channel",
    col_lattice_excel="Lattice Site",
    col_cface_excel="Reactor C-face Configuration",
    col_salida="Reactor A-Face Configuration",
    inplace=False
):
    """
    Incorpora la columna 'Reactor A-Face Configuration' en df a partir
    de un archivo Excel que contiene la configuración en C-face.

    Como el archivo contiene 'Reactor C-face Configuration', se invierte:

        C-face Outlet -> A-face Inlet
        C-face Inlet  -> A-face Outlet

    Parámetros
    ----------
    df : pandas.DataFrame
        DataFrame principal que contiene la columna de canal, por ejemplo 'Channel'.

    ruta_excel : str
        Ruta al archivo Excel con columnas:
        - 'Lattice Site'
        - 'Reactor C-face Configuration'

    col_channel_df : str
        Nombre de la columna en df donde está el canal, por ejemplo 'Q16'.

    col_lattice_excel : str
        Nombre de la columna del Excel con el canal.

    col_cface_excel : str
        Nombre de la columna del Excel con configuración en C-face.

    col_salida : str
        Nombre de la columna a crear en df.

    inplace : bool
        Si True, modifica df directamente.
        Si False, devuelve una copia modificada.

    Retorna
    -------
    df_out : pandas.DataFrame
        DataFrame con la columna 'Reactor A-Face Configuration' agregada.

    faltantes : numpy.ndarray
        Canales de df que no fueron encontrados en el Excel.
    """

    if inplace:
        df_out = df
    else:
        df_out = df.copy()

    # Leer archivo Excel
    df_conf = pd.read_excel(ruta_excel)

    # Limpiar nombres de columnas
    df_conf.columns = (
        df_conf.columns
        .astype(str)
        .str.replace("\n", " ", regex=False)
        .str.replace("\r", " ", regex=False)
        .str.strip()
    )

    # Verificación de columnas
    columnas_necesarias = [col_lattice_excel, col_cface_excel]
    for col in columnas_necesarias:
        if col not in df_conf.columns:
            raise KeyError(
                f"No encontré la columna '{col}' en el Excel. "
                f"Columnas disponibles: {df_conf.columns.tolist()}"
            )

    if col_channel_df not in df_out.columns:
        raise KeyError(
            f"No encontré la columna '{col_channel_df}' en df. "
            f"Columnas disponibles: {df_out.columns.tolist()}"
        )

    # Limpiar valores
    df_conf[col_lattice_excel] = df_conf[col_lattice_excel].astype(str).str.strip()
    df_conf[col_cface_excel] = df_conf[col_cface_excel].astype(str).str.strip()

    # Diccionario C-face
    dict_cface = dict(
        zip(
            df_conf[col_lattice_excel],
            df_conf[col_cface_excel]
        )
    )

    # Mapeo hacia df
    cface_by_channel = (
        df_out[col_channel_df]
        .astype(str)
        .str.strip()
        .map(dict_cface)
    )

    # Invertir C-face para obtener A-face
    mapa_c_to_a = {
        "Outlet": "Inlet",
        "Inlet": "Outlet",
        "Output": "Input",
        "Input": "Output"
    }

    df_out[col_salida] = cface_by_channel.map(mapa_c_to_a)

    # Canales faltantes
    faltantes = df_out.loc[
        df_out[col_salida].isna(),
        col_channel_df
    ].astype(str).str.strip().unique()

    return df_out, faltantes
