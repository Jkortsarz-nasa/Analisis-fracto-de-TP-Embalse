"""Funciones de alto nivel para coordinar las evaluaciones por defecto y transitorio.

Código modularizado a partir de ``Versión final(3).ipynb``.
Las ecuaciones, unidades y comentarios técnicos se preservaron.
"""

from typing import List

import numpy as np
import pandas as pd

from .dhc import (
    calc_Va_mean,
    calc_Vr_mean,
    calcular_KIH,
    calcular_L_DHC_semi_eliptico,
    crecimiento_fatiga,
)
from .hidrogeno import calcular_H_eq, calcular_T_T_SSD
from .intensidad_tensiones import (
    calcular_KI_general,
    calcular_Ki_axial,
    calcular_Ki_circ,
)
from .tensiones_axiales import sigma_a_total

# -------------------------
# 0.a) Corrección axial
# -------------------------

def Correccion_axial(Table_A_1, df_table9):


    Corr_axial = {}

    for i in range(len(df_table9)):

        Corr_axial[df_table9.loc[i,"Lattice Site"]] = {
        "factor de corrección axial [mm]": float,
        }

        Corr_axial[df_table9.loc[i,"Lattice Site"]]=((df_table9.loc[i,"Length of FC (mm)"]-Table_A_1.tail(1)["Distancia desde entrada F/C (m)"]*1000)/2)

    return Corr_axial

# -------------------------
# 0.b) Inciorporar la configuración al canal
# -------------------------

def agregar_configuracion_canal(df, df_filtrado):
    """
    Agrega al DataFrame principal las columnas:
      - 'Fuel Channel Dishing Channel Type'
      - 'Reactor A-Face Configuration'
    tomando los valores de df_filtrado en base a coincidencia del número de tubo.

    Parámetros:
    -----------
    df : pd.DataFrame
        DataFrame principal que contiene una columna con el número de tubo (por defecto 'Tube No.').
    df_filtrado : pd.DataFrame
        DataFrame con columnas ['Lattice Site', 'Fuel Channel Dishing Channel Type', 'Reactor A-Face Configuration'].
    
    Devuelve:
    ----------
    pd.DataFrame : el DataFrame original con las dos columnas nuevas agregadas.
    """

    # Hacemos un merge por coincidencia de 'Lattice Site' o 'Tube No.'
    df_actualizado = df.merge(
        df_filtrado[["Channel", "Fuel Channel Dishing Channel Type", "Reactor A-Face Configuration"]],
        left_on="Channel",
        right_on="Channel",
        how="left"
    )

    return df_actualizado



# -------------------------
# 1) Tensiones de referencia en la ubicación del defecto
# -------------------------
def calcular_tensiones_referencia(df, Table_A_1, r_i, r_o, w_m, F, M, sigma_a_res, sigma_h_res,
                                  sigma_a_total, sigma_h_total):
    Sigma_Ax, Sigma_Hoop = [], []

    save = Table_A_1
    rotado = False
    for i in range(len(w_m)):
        # modifico Table_A_1 si el canal se midió desde el outlet 

        if (df.loc[i, 'Reactor A-Face Configuration'] == 'Outlet') and (rotado == False):
            primera_columna = Table_A_1.iloc[:, [0]]
            resto = Table_A_1.iloc[:, 1:][::-1].reset_index(drop=True)
            Table_A_1 = pd.concat([primera_columna, resto], axis=1)
            rotado = True
        elif (df.loc[i, 'Reactor A-Face Configuration'] == 'Inlet') and (rotado == True):
            Table_A_1 = save
            rotado = False
            

        # hallar tramo espacial más cercano al Axial (mm) -> tabla en m
        axial_mm = float(df.loc[i, "Axial"])
        j = 0
        for j in range(len(Table_A_1)):
            if Table_A_1.loc[j, "Distancia desde entrada F/C (m)"]*1000 > (axial_mm - 2333):
                j = max(j-1, 0)
                break


        Mse=0
        Ms=0
        Fp=5545
        Fs=0

        p_a = np.interp(axial_mm - 2333.0, Table_A_1["Distancia desde entrada F/C (m)"].to_numpy() * 1000.0, Table_A_1["Presión (MPa(a))"])
        # Tensiones de referencia (sin escalado transitorio)
        Sigma_Ax.append(
            float(sigma_a_total(p_a, r_i[i], w_m[i], F, M, sigma_a_res))
        )
        Sigma_Hoop.append(
            float(sigma_h_total(p_a, r_i[i], w_m[i], sigma_h_res))
        )
    return Sigma_Ax, Sigma_Hoop


# -------------------------
# 2) H_eq, T_T_SSD, KI_deep, L_DHC
# -------------------------
def calcular_hidrogeno_y_KI(
    df, TP, Table_A_1, df_H, t_fin, CNE,
    calcular_H_eq, calcular_T_T_SSD,
    calcular_KI_general, calcular_KIH, calcular_L_DHC_semi_eliptico,
    sigma_h_res, sigma_a_res,
    df_lattice_col="Channel"   # nombre de la columna en df que identifica el canal/sitio
):
    """
    Usa df_H para obtener H0 (ppm) por canal/sitio y calcular:
    - X_by_def[i]: vector X (m) usado para ese defecto i
    - H_eq_by_def[i]: perfil H_eq(X) para el H0 de su canal
    - T_T_SSD_by_def[i]: perfil TTSSD(X) correspondiente
    - KI_deep[i], L_DHC[i], P_loc[i], T_loc[i]
    Requiere que df tenga la columna `df_lattice_col` que matchee con df_H['LATTICE SITE'].
    """

    # --- 0) Mapa H0 por lattice site, con fallback a 5 ppm ---
    H_map = (df_H.set_index("LATTICE SITE")["Informe de control H (max 5 PPM)"]
                 .fillna(5)
                 .to_dict())

    # --- 1) Caché por sitio para no recalcular Deuterium varias veces ---
    cache_por_sitio = {}   # sitio -> {"X":X, "D":D, "H_eq":H_eq, "TTSSD":TTSSD}

    # Salidas por defecto
    X_by_def, H_eq_by_def, T_T_SSD_by_def = [], [], []
    KI_deep, L_DHC_a,  L_DHC_c= [], [], []
    P_loc, T_loc = [], []


    save = Table_A_1
    rotado = False
    for i in range(len(TP)):

        if (df.loc[i, 'Reactor A-Face Configuration'] == 'Outlet') and (rotado == False):
            primera_columna = Table_A_1.iloc[:, [0]]
            resto = Table_A_1.iloc[:, 1:][::-1].reset_index(drop=True)
            Table_A_1 = pd.concat([primera_columna, resto], axis=1)
            rotado = True
        elif (df.loc[i, 'Reactor A-Face Configuration'] == 'Inlet') and (rotado == True):
            Table_A_1 = save
            rotado = False


        sitio = df.loc[i, df_lattice_col]
        H0_ppm = H_map.get(sitio, 5)

        # --- Deuterio y equivalentes ---
        X_i, D_i = CNE.Deuterium(H0_ppm, t_fin*EFPH2HH/8760)
        H_eq_i = calcular_H_eq(H0_ppm, D_i)
        TTSSD_i = [float(calcular_T_T_SSD(h)) for h in H_eq_i]

        # Guardar SIEMPRE, aunque el sitio se repita
        X_by_def.append(X_i)
        H_eq_by_def.append(H_eq_i)
        T_T_SSD_by_def.append(TTSSD_i)

        # --- 3) Ubicar presión/temperatura locales del HOT en la posición del defecto ---
        axial_mm = float(df.loc[i, "Axial"])
        j = 0
        for j in range(len(Table_A_1)):
            if Table_A_1.loc[j, "Distancia desde entrada F/C (m)"]*1000 > (axial_mm - 2362.2):
                j = max(j-1, 0)
                break
        P_loc_i = float(Table_A_1.loc[j, "Presión (MPa(a))"])
        T_loc_i = float(Table_A_1.loc[j, "Temperatura (°C)"])
        P_loc.append(P_loc_i)
        T_loc.append(T_loc_i)

        # --- 4) calcular KI profundo + L_DHC ---

        # Axial
        KI_i = float(calcular_KI_general(
            "axial", "profundo",
            df.iloc[i]['Depth'], df.iloc[i]['Length']/2.0,
            P_loc_i, TP[i]['r_final'], TP[i]['w_final'],
            sigma_a_res,
            TP[i]['w_final'] + TP[i]['r_final']
        ))
        KIH_a = float(calcular_KIH('axial'))

        # Circunferencial
        KI_i = float(calcular_KI_general(
            "circunferencial", "profundo",
            df.iloc[i]['Depth'], df.iloc[i]['Width']/2.0,
            P_loc_i, TP[i]['r_final'], TP[i]['w_final'],
            sigma_h_res,
            tipo_circunf="parcial"
        ))
        KIH_c = float(calcular_KIH('circunferencial'))

        KI_deep.append(KI_i)
        L_DHC_a.append(float(calcular_L_DHC_semi_eliptico(
            df.iloc[i]['Depth'], df.iloc[i]['Length']/2.0, KI_i, KIH_a
        )))
        L_DHC_c.append(float(calcular_L_DHC_semi_eliptico(
            df.iloc[i]['Depth'], df.iloc[i]['Length']/2.0, KI_i, KIH_c
        )))

    return (
        X_by_def,            # lista de arrays X por defecto i
        H_eq_by_def,         # lista de arrays H_eq(X) por defecto i
        T_T_SSD_by_def,      # lista de arrays TTSSD(X) por defecto i
        KI_deep, 
        L_DHC_a, L_DHC_c,
        P_loc, T_loc
    )


# 2.a) Calculo de perfil de Heq por defecto

def calcular_H_eq_defecto(
    df, TP, df_H, t_fin, EFPH2HH,
    df_lattice_col="Channel"   # nombre de la columna en df que identifica el canal/sitio
):
    """
    Usa df_H para obtener H0 (ppm) por canal/sitio y calcular:
    - X_by_def[i]: vector X (m) usado para ese defecto i
    - H_eq_by_def[i]: perfil H_eq(X) para el H0 de su canal
    """

    corr_ax = 2341

    # ---  Mapa H0 por lattice site, con fallback a 5 ppm ---
    H_map = (df_H.set_index("LATTICE SITE")["Informe de control H (max 5 PPM)"]
                 .fillna(5)
                 .to_dict())

  
    H_eq_by_def = []

    

    for i in range(len(TP)):

        axial_mm = float(df.loc[i, "Axial"])

        # determino los perfiles para cada tubo
        sitio = df.loc[i, df_lattice_col]
        H0_ppm = H_map.get(sitio, 5)

        # --- Deuterio y equivalentes ---
        X_i, D_i = CNE.Deuterium(H0_ppm, t_fin*EFPH2HH/8760)
        H_eq_i = calcular_H_eq(H0_ppm, D_i)

        if (df.loc[i, 'Reactor A-Face Configuration'] == 'Outlet'):
            H_eq_i = H_eq_i[::-1]

        for j in range(len(X_i)):
            if X_i[j]*1000 > (axial_mm - corr_ax):
                j = max(j-1, 0)
                print(j)
                break
        H_eq_by_def.append(H_eq_i[j])

        # Guardar SIEMPRE, aunque el sitio se repita
        #X_by_def.append(X_i)
        #H_eq_by_def.append(H_eq_i)
    
    return (
        H_eq_by_def
        )


# 2.b) Calculo  de TTSSD por defecto

def calcular_TTSSD_defecto(H_eq_by_def):
    
    return [float(calcular_T_T_SSD(h)) for h in H_eq_by_def]

# 2.c) Calculo de L_DHC limite para caso circunferencial y axial

def calcular_L_DHC_defecto (TP, Table_A_1, df, sigma_a_res, sigma_h_res, corr_ax_mm: float = 2341.0,):

    # Ubicar presión/temperatura locales de la tabla en la posición del defecto ---
        

        P_loc = []
        T_loc = []
        L_DHC_a = []
        L_DHC_c = []
        KI_c = []
        KI_a = []
        for i in range(len(TP)):

            if(i in [14, 41, 43]):
                print("stop")

            sigma_res = sigma_a_res.iloc[i]["sigma_res [MPa]"]
            axial_mm = float(df.loc[i, "Axial"])

            x = Table_A_1["Distancia desde entrada F/C (m)"] * 1000

            if (df.loc[i, 'Reactor A-Face Configuration'] == 'Outlet'):
                Pq = Table_A_1["Presión (MPa(a))"][::-1]
                Tq = Table_A_1["Temperatura (°C)"][::-1]
            
            else:
                Pq = Table_A_1["Presión (MPa(a))"]
                Tq = Table_A_1["Temperatura (°C)"]

            x_obj = axial_mm - corr_ax_mm

            P_loc.append(np.interp(x_obj, x, Pq))
            T_loc.append(np.interp(x_obj, x, Tq))

            P_loc_i = P_loc[0]

            #  calcular KI profundo + L_DHC 

            # Axial
            KI_i_a = float(calcular_KI_general(
                "axial", "profundo",
                df.iloc[i]['Depth'], df.iloc[i]['Length']/2.0,
                P_loc_i, TP[i]['r_final'], TP[i]['w_final'],
                sigma_res,
                TP[i]['w_final'] + TP[i]['r_final']
            ))
            KIH_a = float(calcular_KIH(beta=df['Angule'][i], direccion='mixta'))

            if KI_i_a>4.5:
                print("stop")


            # Circunferencial
            KI_i_c = float(calcular_KI_general(
                "circunferencial", "profundo",
                df.iloc[i]['Depth'], df.iloc[i]['Width']/2.0,
                P_loc_i, TP[i]['r_final'], TP[i]['w_final'],
                sigma_res,
                tipo_circunf="parcial"
            ))
            KIH_c = float(calcular_KIH('circunferencial'))

            if KI_i_c>15:
                print("stop")

            KI_c.append(KI_i_c)
            KI_a.append(KI_i_a)

            L_DHC_a.append(float(calcular_L_DHC_semi_eliptico(
                df.iloc[i]['Depth'], df.iloc[i]['Length']/2.0, KI_i_a, KIH_a
            )))
            L_DHC_c.append(float(calcular_L_DHC_semi_eliptico(
                df.iloc[i]['Depth'], df.iloc[i]['Width']/2.0, KI_i_c, KIH_c
            )))

        return (L_DHC_a, L_DHC_c, P_loc, T_loc, KI_c, KI_a)


# -------------------------
# 3) Escalado de perfiles locales (presión, temperatura) en la ubicación del defecto
# -------------------------
def escalar_perfiles_locales(Table_A_1, df_p, df_t, df):
    """
    Devuelve P_t, T_t: listas de listas [defecto][tiempo]
    Requiere df_p con 'Time (sec)','Pressure (MPa(g))'
             df_t con 'Time (sec)','Temperature (°C)'
    """
    P_t = [[] for _ in range(len(df))]
    T_t = [[] for _ in range(len(df))]


    save = Table_A_1
    rotado = False
    for i in range(len(df)):

        if (df.loc[i, 'Reactor A-Face Configuration'] == 'Outlet') and (rotado == False):
            primera_columna = Table_A_1.iloc[:, [0]]
            resto = Table_A_1.iloc[:, 1:][::-1].reset_index(drop=True)
            Table_A_1 = pd.concat([primera_columna, resto], axis=1)
            rotado = True
        elif (df.loc[i, 'Reactor A-Face Configuration'] == 'Inlet') and (rotado == True):
            Table_A_1 = save
            rotado = False
        
        axial_mm = float(df.loc[i, "Axial"])
        j = 0
        for j in range(len(Table_A_1)):
            if Table_A_1.loc[j, "Distancia desde entrada F/C (m)"]*1000 > (axial_mm - 2362.2):
                j = max(j-1, 0)
                break

        P_hot_local   = float(Table_A_1.loc[j, "Presión (MPa(a))"]) - 0.1013
        P_hot_entrada = float(Table_A_1.loc[0, "Presión (MPa(a))"]) - 0.1013
        for t in range(len(df_p["Time (sec)"])):
            P_header_t = float(df_p.loc[t, "Pressure (MPa(g))"])
            P_local_t  = P_hot_local * (P_header_t / P_hot_entrada) if P_hot_entrada != 0 else 0.0
            P_t[i].append(P_local_t)

        T_hot_local   = float(Table_A_1.loc[j, "Temperatura (°C)"])
        T_hot_entrada = float(Table_A_1.loc[0, "Temperatura (°C)"])
        for t in range(len(df_t["Time (sec)"])):
            T_header_t = float(df_t.loc[t, "Temperature (°C)"])
            T_local_t  = T_hot_local * (T_header_t / T_hot_entrada) if T_hot_entrada != 0 else 0.0
            T_t[i].append(T_local_t)

    return P_t, T_t


# -------------------------
# 4) Barrido por tiempos para p_max/p_min en cada defecto
# -------------------------
def extremos_presion_perfil(perfiles_tiempo, Table_A_1, df):
    """
    perfiles_tiempo: dict {t_key: DataFrame con columnas 'Distancia...' 'Presión (MPa(g))' 'Temperatura (°C)'}
    Retorna lista de dicts 'resultados' por defecto: p_max, p_min y T asociadas.
    """
    resultados = []

    
    rotado = False
    for i in range(len(df)):
        
        '''
        if (df.loc[i, 'Reactor A-Face Configuration'] == 'Outlet') and (rotado == False):
            rotado = True
        elif (df.loc[i, 'Reactor A-Face Configuration'] == 'Inlet') and (rotado == True):
            rotado = False
        '''

        p_max = -np.inf
        p_min = +np.inf
        t_max = None
        t_min = None
        axial_mm = float(df.loc[i, "Axial"])

        for tkey in perfiles_tiempo.keys():
            # ubicar fila espacial para este defecto
            j = 0
            
            perfiles_tiempo_corr = perfiles_tiempo[tkey].copy()
            if (df.loc[i, 'Reactor A-Face Configuration'] == 'Outlet'):
                primera_columna = perfiles_tiempo[tkey].iloc[:, [0]]
                resto = perfiles_tiempo[tkey].iloc[:, 1:][::-1].reset_index(drop=True)
                perfiles_tiempo_corr = pd.concat([primera_columna, resto], axis=1)
            elif (df.loc[i, 'Reactor A-Face Configuration'] == 'Inlet'):
                perfiles_tiempo_corr = perfiles_tiempo[tkey].copy()

            for j in range(len(Table_A_1)):
                if perfiles_tiempo_corr.loc[j, "Distancia desde entrada F/C (m)"]*1000 > (axial_mm - 2362.2):
                    j = max(j-1, 0)
                    break

            P_val = float(perfiles_tiempo_corr.loc[j, "Presión (MPa(g))"])
            T_val = float(perfiles_tiempo_corr.loc[j, "Temperatura (°C)"])

            if P_val > p_max:
                p_max = P_val
                t_max = T_val
            if P_val < p_min:
                p_min = P_val
                t_min = T_val

        resultados.append({
            "defecto": i,
            "canal": df.loc[i,"Channel"],
            "presion_max": p_max,
            "temperatura_de_max": t_max,
            "presion_min": p_min,
            "temperatura_de_min": t_min
        })
    return resultados


# -------------------------
# 5) Fatiga en transitorio: ΔK y Δa
# -------------------------
def crecimiento_fatiga_transitorio(df, TP, service_condition, calcular_KI_general, crecimiento_fatiga, sigma_a_res, Delta_N):
    KI_max_a, KI_min_a, Delta_KI_a, Delta_a_fatiga_a = [], [], [], []
    KI_max_c, KI_min_c, Delta_KI_c, Delta_a_fatiga_c = [], [], [], []
    for i in range(len(TP)):

        if(i in [13, 14, 41, 43]):
            print("stop")

        sigma_res = sigma_a_res.iloc[i]["sigma_res [MPa]"]

        # Axial
        KI_max_i_a = float(calcular_KI_general("axial", "profundo",
                                            df.iloc[i]['a_a'], df.iloc[i]['c']/2,
                                            service_condition['P_max_MPa'],
                                            TP[i]['r_final'], TP[i]['w_final'],
                                            sigma_res,
                                            TP[i]['w_final'] + TP[i]['r_final']))
        KI_min_i_a = float(calcular_KI_general("axial", "profundo",
                                            df.iloc[i]['a_a'], df.iloc[i]['c']/2,
                                            service_condition['P_min_MPa'],
                                            TP[i]['r_final'], TP[i]['w_final'],
                                            sigma_res,
                                            TP[i]['w_final'] + TP[i]['r_final']))

        
        sigma_max = sigma_a_total(service_condition['P_max_MPa'], TP[i]['r_final'], TP[i]['w_final'], service_condition['F_axial_max_N'], service_condition['M_bend_max_Nmm'], sigma_res)
        sigma_min = sigma_a_total(service_condition['P_min_MPa'], TP[i]['r_final'], TP[i]['w_final'], service_condition['F_axial_min_N'], service_condition['M_bend_min_Nmm'], sigma_res)


        # Circunferencial
        KI_max_i_c = float(calcular_KI_general("circunferencial", "profundo",
                                            df.iloc[i]['a_c'], df.iloc[i]['b']/2,
                                            service_condition['P_max_MPa'],
                                            TP[i]['r_final'], TP[i]['w_final'],
                                            sigma_res,
                                            tipo_circunf="parcial",
                                            sigma = sigma_max))
        KI_min_i_c = float(calcular_KI_general("circunferencial", "profundo",
                                            df.iloc[i]['a_c'], df.iloc[i]['b']/2,
                                            service_condition['P_min_MPa'],
                                            TP[i]['r_final'], TP[i]['w_final'],
                                            sigma_res,
                                            tipo_circunf="parcial",
                                            sigma = sigma_min))
        

        dK_a = KI_max_i_a - KI_min_i_a
        dK_c = KI_max_i_c - KI_min_i_c
        Delta_a_a = float(crecimiento_fatiga(dK_a, Delta_N))
        Delta_a_c = float(crecimiento_fatiga(dK_c, Delta_N))

        KI_max_a.append(KI_max_i_a)
        KI_min_a.append(KI_min_i_a)
        Delta_KI_a.append(dK_a)
        Delta_a_fatiga_a.append(Delta_a_a)

        KI_max_c.append(KI_max_i_c)
        KI_min_c.append(KI_min_i_c)
        Delta_KI_c.append(dK_c)
        Delta_a_fatiga_c.append(Delta_a_c)

    return Delta_a_fatiga_a, Delta_a_fatiga_c


# -------------------------
# 6) DHC en condiciones sostenidas (A.5.3.4.3)
# -------------------------
def dhc_condiciones_sostenidas(df, TP, df_flux, Table_A_1, KI_deep_a, KI_deep_c, calcular_KIH,
                                T_i, delta_t, TTSSD,corr_ax_mm: float = 2341.0):
    """
    Devuelve dict dhc_results[k] con listas Δa, Δc por defecto.

    """



    dhc_results = {}
    delta_t_seconds = delta_t * 3600
    
    Delta_a_DHC, Delta_c_DHC, Delta_b_DHC, T = [], [], [], []

    for i in range(len(TP)):

        if(i in [14, 41, 43]):
            print("stop")
        # ubicar posición espacial para H_eq y flujo
        axial_mm = float(df.loc[i, "Axial"])

        #temperatura en el punto
        '''
        jT = 0
        for jT in range(len(Table_A_1)):
            if Table_A_1.loc[jT, "Distancia desde entrada F/C (m)"]*1000 > (axial_mm - corr_ax_mm):
                jT = max(jT-1, 0)
                break
        '''
                

        if (df.loc[i, 'Reactor A-Face Configuration'] == 'Outlet'):
            Tq=Table_A_1["Temperatura (°C)"][::-1]
            fq=df_flux["Neutron Flux (x1e16 n/m²/s)"][::-1]

        else:
            Tq=Table_A_1["Temperatura (°C)"]
            fq=df_flux["Neutron Flux (x1e16 n/m²/s)"]
            
        
        print(i)
        
        x_query = (axial_mm - corr_ax_mm)/1000.0
        x_T  = Table_A_1["Distancia desde entrada F/C (m)"].values
        '''
        T_pair  = Table_A_1.loc[[jT, jT+1], "Temperatura (°C)"].values
        T.append(float(np.interp(x_query, x_pair, T_pair)))
        '''
        T.append(np.interp(x_query, x_T, Tq))
        # flujo neutrónico local
        '''
        jf = 0
        for jf in range(len(df_flux)):
            if df_flux.loc[jf, "x (m)"]*1000 > (axial_mm - 2362.2):
                jf = max(jf-1, 0)
                break
        '''
        x_f  = df_flux["x (m)"].values
        '''
        f_pair  = df_flux.loc[[jf, jf+1], "Neutron Flux (x1e16 n/m²/s)"].values
        '''
        flux_i  = float(np.interp(x_query, x_f, fq))

        TTSSD_i = TTSSD [i]

        #Axial

        KIH_a  = (calcular_KIH(direccion='mixta',beta = df.iloc[i]['Angule']))

        if (TTSSD_i < T[i]) or (KI_deep_a[i] < KIH_a):
            da_a, dc = 0.0, 0.0
        else:
            # tiempo acumulado en miles de horas para Va_mean:
            tiempo_miles_h = delta_t_seconds / (3600.0 * 1000.0)
            da_a = float(calc_Vr_mean(T[i], T_i, flux_i, 1)) * delta_t_seconds
            dc = float(calc_Va_mean(T[i], T_i, flux_i, tiempo_miles_h)) * delta_t_seconds

        #Circunferencial

        KIH_c  = float(calcular_KIH(direccion='circunferencial'))

        if (TTSSD_i < T[i]) or (KI_deep_c[i] < KIH_c):
            da_c, db = 0.0, 0.0
        else:
            # tiempo acumulado en miles de horas para Va_mean:
            tiempo_miles_h = delta_t_seconds / (3600.0 * 1000.0)
            da_c = float(calc_Vr_mean(T[i], T_i, flux_i, 1)) * delta_t_seconds
            db = float(calc_Va_mean(T[i], T_i, flux_i, tiempo_miles_h)) * delta_t_seconds

        Delta_a_DHC.append(da_a + da_c)
        Delta_c_DHC.append(dc)
        Delta_b_DHC.append(db)

    dhc_results = {
        "Delta_a_DHC [m]": Delta_a_DHC,
        "Delta_c_DHC [m]": Delta_c_DHC,
        "Delta_b_DHC [m]": Delta_b_DHC
    }
    return dhc_results


# -------------------------
# 7) Clasificación Axial / Circunferencial
# -------------------------
def clasificar_defectos_axial_circ(df):
    df = df.copy()
    df["Circunferencial o Axial"] = np.where(df["Length"] >= df["Width"], "Axial", "Circunferencial")
    return df


# Perfil de warm up de la figura C-3
p_time  = [0, 60, 70, 2696, 4878, 7000]
p_mpag  = [0.00, 5.90, 7.30, 7.30, 11.30, 11.30]

t_time  = [0, 60, 2696, 5053, 7000]
t_c     = [27, 27, 150, 260, 260]



def calcular_min_SF_circunferencial(
    df: pd.DataFrame,
    TP,
    F,
    M,
    sigma_a_res: float,
    tabla_PT: pd.DataFrame,
    df_crecimiento: pd.DataFrame,
    corr_ax_mm: float = 2341.0,

):
    """
    Calcula K_i/K_SF para cada indicación axial, interpolando P y T en función
    de la posición axial (referida al P/T inlet con corr_ax_mm).

    Parámetros
    ----------
    df : pd.DataFrame
        Debe contener la columna "Axial" [mm].
    TP : Sequence[dict]
        Por indicación debe contener:
        - "r_final" [mm]
        - "w_final" [mm]
    sigma_a_res : float
        Tensión axial residual σ_a^res [MPa] (según unidades de tu modelo).
    tabla_PT : pd.DataFrame
        Debe contener:
        - "Distancia desde entrada F/C (m)" [m]
        - "Presión (MPa(a))" [MPa(a)]
        - "Temperatura (°C)" [°C]
    df_crecimiento : pd.DataFrame
        Debe contener:
        - "a_a" [mm]
        - "c" [mm]
    corr_ax_mm : float
        Corrección axial [mm] para convertir Axial→distancia desde P/T inlet.

    Retorna
    -------
    list[float]
        Lista con K_i / K_SF por indicación.
    """
    x = tabla_PT["Distancia desde entrada F/C (m)"].to_numpy(dtype=float)
    P = tabla_PT["Presión (MPa(a))"].to_numpy(dtype=float)
    T = tabla_PT["Temperatura (°C)"].to_numpy(dtype=float)
    sigma = tabla_PT["Esfuerzo 1 (MPa)"].to_numpy(dtype=float)

    min_SF: List[float] = []

    for ind in range(len(TP)):

        xq_m = (float(df.loc[ind, "Axial"]) - corr_ax_mm) / 1000.0  # [m]

        if (df['Reactor A-Face Configuration'][ind] == 'Outlet'):
            Pi=P[::-1]
            Ti=T[::-1]
            sigmai = sigma[::-1]
            Pq = float(np.interp(xq_m, x, Pi))
            Tq=float(np.interp(xq_m, x, Ti))
            sigmaq = float(np.interp(xq_m, x, sigma))

        else:
            Pq = float(np.interp(xq_m, x, P))
            Tq = float(np.interp(xq_m, x, T))
            sigmaq = float(np.interp(xq_m, x, sigma))


        a_c_mm = float(df_crecimiento.loc[ind, "a_c"])
        b_mm = float(df_crecimiento.loc[ind, "b"])
        sigma_res=sigma_a_res.iloc[ind]["sigma_res [MPa]"]

        sigma_c = sigma_a_total(Pq, TP[ind]['r_final'],TP[ind]['w_final'], F, M, sigma_res)
        #sigma_c = sigmaq

        print("indiación = ", ind)

        K_SF = calcular_KI_general(
            "circunferencial",
            "corrección plastica",
            a_c_mm,
            b_mm/2,
            Pq,
            float(TP[ind]["r_final"]),
            float(TP[ind]["w_final"]),
            sigma_res,
            float(TP[ind]["w_final"]) + float(TP[ind]["r_final"]),
            T=Tq,
            sigma = sigma_c
        )

        K_i = float(calcular_Ki_circ(Tq))

        min_SF.append(K_i / K_SF)

    return min_SF


def calcular_min_SF_axial(
    df: pd.DataFrame,
    TP,
    sigma_a_res: float,
    tabla_PT: pd.DataFrame,
    df_crecimiento: pd.DataFrame,
    corr_ax_mm: float = 2341.0,
):
    """
    Calcula K_i/K_SF para cada indicación axial, interpolando P y T en función
    de la posición axial (referida al P/T inlet con corr_ax_mm).

    Parámetros
    ----------
    df : pd.DataFrame
        Debe contener la columna "Axial" [mm].
    TP : Sequence[dict]
        Por indicación debe contener:
        - "r_final" [mm]
        - "w_final" [mm]
    sigma_a_res : float
        Tensión axial residual σ_a^res [MPa] (según unidades de tu modelo).
    tabla_PT : pd.DataFrame
        Debe contener:
        - "Distancia desde entrada F/C (m)" [m]
        - "Presión (MPa(a))" [MPa(a)]
        - "Temperatura (°C)" [°C]
    df_crecimiento : pd.DataFrame
        Debe contener:
        - "a_a" [mm]
        - "c" [mm]
    corr_ax_mm : float
        Corrección axial [mm] para convertir Axial→distancia desde P/T inlet.

    Retorna
    -------
    list[float]
        Lista con K_i / K_SF por indicación.
    """
    x = tabla_PT["Distancia desde entrada F/C (m)"].to_numpy(dtype=float)
    P = tabla_PT["Presión (MPa(a))"].to_numpy(dtype=float)
    T = tabla_PT["Temperatura (°C)"].to_numpy(dtype=float)


    min_SF: List[float] = []

    for ind in range(len(TP)):

        xq_m = (float(df.loc[ind, "Axial"]) - corr_ax_mm) / 1000.0  # [m]

        if (df['Reactor A-Face Configuration'][ind] == 'Outlet'):
            Pi=P[::-1]
            Ti=T[::-1]
            Pq = float(np.interp(xq_m, x, Pi))
            Tq=float(np.interp(xq_m, x, Ti))

        else:
            Pq = float(np.interp(xq_m, x, P))
            Tq = float(np.interp(xq_m, x, T))


        a_a_mm = float(df_crecimiento.loc[ind, "a_a"])
        c_mm = float(df_crecimiento.loc[ind, "c"])
        sigma_res=sigma_a_res.iloc[ind]["sigma_res [MPa]"]

        K_SF = calcular_KI_general(
            "axial",
            "corrección plastica",
            a_a_mm,
            c_mm / 2.0,
            Pq,
            float(TP[ind]["r_final"]),
            float(TP[ind]["w_final"]),
            sigma_res,
            float(TP[ind]["w_final"]) + float(TP[ind]["r_final"]),
            T=Tq
        )

        K_i = float(calcular_Ki_axial(Tq))

        min_SF.append(K_i / K_SF)

    return min_SF
