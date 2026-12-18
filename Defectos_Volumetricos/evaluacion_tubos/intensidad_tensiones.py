"""Factores geométricos y factores de intensidad de tensiones — CSA N285.8, A.5.2.

Código modularizado a partir de ``Versión final(3).ipynb``.
Las ecuaciones, unidades y comentarios técnicos se preservaron.
"""

import math

import numpy as np
import pandas as pd
from scipy.interpolate import griddata

from .propiedades_materiales import sigma_y_axial_lb, sigma_y_transverse_lb

def calcular_KI_axial(a, c, p, r_i, w, sigma_res, Fp, Fm):
    """
    Calcula el factor de intensidad de tensiones K_I para una falla axial según CSA N285.8-15 (Ecuación A.5-1).

    Parámetros:
    - a: profundidad de la falla [mm]
    - c: semi-longitud de la falla axial [mm]
    - p: presión interna [MPa]
    - r_i: radio interno del tubo [mm]
    - w: espesor de la pared [mm]
    - sigma_res: tensión residual circunferencial (rolled joint) [MPa]
    - Fp: factor de corrección geométrica para presión interna
    - Fm: factor de corrección geométrica para carga de membrana

    Retorna:
    - K_I: factor de intensidad [MPa√m]
    """
    Q = 1 + 1.464 * (a / c) ** 1.65  # A.5-2
    sigma_p = p * ((r_i / w) + 1)
    K_I = ((sigma_p * Fp) + (sigma_res * Fm)) * math.sqrt(math.pi * a / (1000.0 *Q))  # convertir a metros
    return K_I


def calcular_KI_falla_circunferencial(sigma_a, a, b, F_c):
    """
    Calcula el factor de intensidad de tensiones K_I para una falla circunferencial atravesando completamente la pared,
    según la sección A.5.2.3.2 del CSA N285.8-15.

    Parámetros:
    - sigma_a : tensión axial total aplicada (MPa)
    - a       : profundidad del defecto (mm)
    - b       : mitad de la longitud circunferencial de la falla (mm)
    - F_c     : factor geométrico para falla circunferencial (sin unidades)

    Retorna:
    - K_I : factor de intensidad de tensiones (MPa·√mm)
    """
    Q = 1 + 1.464 * (a / b) ** 1.65
    KI = sigma_a * np.sqrt(np.pi * a / (Q*1000)) * F_c
    return KI

def correccion_geometrica_superficie_libre_circunferencial(a, b, w):
    """
    Calcula el factor de corrección geométrica F_c^SP para una falla circunferencial
    en el punto de intersección con la superficie libre, según la ecuación A.5-25.

    Aplica cuando:
    - 0.20 ≤ a/b ≤ 1.0
    - 0.0 ≤ a/w ≤ 0.80

    Parámetros:
    -----------
    a : float
        Profundidad de la falla [mm]
    b : float
        Mitad de la longitud circunferencial de la falla [mm]
    w : float
        Espesor de pared del tubo [mm]

    Retorna:
    --------
    Fc_SP : float
        Factor de corrección geométrica F_c^SP
    """
    a_b = a / b
    a_w = a / w

    if not (0 <= a_b <= 2.5 and 0.0 <= a_w <= 0.80):
        raise ValueError("Parámetros fuera del rango de aplicabilidad para A.5.2.3.5")

    # Coeficientes M1, M2 y M3 (Eqs. A.5-20 a A.5-22)
    M1 = 1.13 - 0.09 * a_b
    M2 = -0.54 + 0.89 / (0.2 + a_b)
    M3 = 0.5 - (1 / (0.65 + a_b)) + 14 * (1 - a_b) ** 24

    # Ecuación A.5-25
    parte_pol = M1 + M2 * (a_w)**2 + M3 * (a_w)**4
    Fc_SP = (a_b) ** (0.5) * parte_pol * (1.1 + 0.35 * (a_w)**2)

    return Fc_SP

def calcular_KI_con_plastic_zone(tipo_falla, a, c, p, r_i, w, sigma_res, Fp, Fm, K_deep, K_surf, sigma_y, sigma_a=0):
    """
    Calcula el factor de intensidad K_I para falla axial CON corrección de zona plástica,
    según CSA N285.8-15 (Ecuaciones A.5-1 a A.5-6, Sección A.5.2.2.3).

    IMPORTANTE: Esta corrección de zona plástica SOLO debe aplicarse cuando el cálculo
    de K_I se usa para evaluar la iniciación del crecimiento de falla
    conforme a la Sección A.5.4 del código (fracture initiation evaluation).
    NO aplicar en evaluaciones de crecimiento por fatiga o DHC (A.5.3).

    Parámetros:
    - tipo_falla: "axial" o "circunferencial"
    - a: profundidad del defecto [mm]
    - c: semilongitud axial del defecto [mm]
    - p: presión interna [MPa]
    - r_i: radio interno del tubo [mm]
    - w: espesor del tubo [mm]
    - sigma_res: tensión residual [MPa]
    - Fp: factor geométrico por presión
    - Fm: factor geométrico por membrana
    - K_deep: K_I en el punto más profundo de la falla [MPa√m]
    - K_surf: K_I en el punto de intersección con la superficie [MPa√m]
    - sigma_y: tensión de fluencia del material [MPa]

    Retorna:
    - K_I corregido [MPa√m] usando dimensiones efectivas a_e, c_e
    """

    # Radios de zona plástica (ecuaciones A.5-4 y A.5-6)
    r_yf = (1 / (6 * math.pi)) * (K_deep / sigma_y) ** 2
    r_yc = (1 / (2 * math.pi)) * (K_surf / sigma_y) ** 2

    # Dimensiones efectivas con corrección plástica (A.5-3 y A.5-5)
    a_e = a + r_yf
    c_e = c + r_yc

    # Q, Fp y Fm corregido (Ecuación A.5-2)
    Q_e = 1 + 1.464 * (a_e / c_e) ** 1.65


    # Cálculo completo (A.5-1) con dimensiones corregidas
    

    if tipo_falla == "axial":
        Fp, Fm = funcion_Fp_y_Fm_DP_A_5_7_8_CORREGIDA(a_e, c_e, w, r_i, r_i + w)
        K_I_corr = calcular_KI_axial(a_e, c_e, p, r_i, w, sigma_res, Fp, Fm)
        '''
        term_presion = p * ((r_i / w) + 1) * Fp
        K_I_corr = ( term_presion + sigma_res * Fm )* math.sqrt((math.pi * a_e) / (Q_e * 1000.0))
        '''

    elif tipo_falla == "circunferencial":
        b_e=c_e
        sigma = p
        Fc = correccion_geometrica_superficie_libre_circunferencial(a_e, b_e, w)
        K_I_corr = calcular_KI_falla_circunferencial(sigma, a_e, b_e, Fc)
        

    return K_I_corr


# Tabla A.2 - Coeficientes G en función de a/c y a/w
tabla_A2 = pd.DataFrame({
    "a/c":   [0.20, 0.20, 0.20, 0.40, 0.40, 0.40, 1.00, 1.00, 1.00],
    "a/w":   [0.20, 0.50, 0.80, 0.20, 0.50, 0.80, 0.20, 0.50, 0.80],
    "G0":    [1.115, 1.427, 1.872, 1.072, 1.217, 1.393, 1.015, 1.050, 1.090],
    "G1":    [0.673, 0.783, 0.960, 0.672, 0.723, 0.806, 0.715, 0.729, 0.760],
    "G2":    [0.514, 0.571, 0.671, 0.523, 0.549, 0.601, 0.588, 0.596, 0.618],
    "G3":    [0.438, 0.462, 0.529, 0.441, 0.456, 0.493, 0.512, 0.515, 0.532],
})

# Tabla A.3 estructurada como DataFrame
tabla_A3 = pd.DataFrame({
    "a/w":   [0.125, 0.125, 0.125, 0.250, 0.250, 0.250, 0.500, 0.500, 0.500, 0.750, 0.750, 0.750],
    "ri/w":  [5,     10,    20,    5,     10,    20,    5,     10,    20,    5,     10,    20],
    "Fax":   [1.19,  1.20,  1.20,  1.38,  1.44,  1.45,  2.10,  2.36,  2.51,  3.30,  4.23,  5.25],
})

# Tabla A.4: Coeficientes de corrección geométrica para intersección con la superficie libre
tabla_A4 = pd.DataFrame({
    "a/c": [0.20, 0.20, 0.20, 0.40, 0.40, 0.40, 1.00, 1.00, 1.00],
    "a/w": [0.20, 0.50, 0.80, 0.20, 0.50, 0.80, 0.20, 0.50, 0.80],
    "G0":  [0.607, 0.791, 1.179, 0.777, 0.936, 1.219, 1.140, 1.219, 1.348],
    "G1":  [0.079, 0.138, 0.253, 0.125, 0.176, 0.259, 0.197, 0.221, 0.255],
    "G2":  [0.023, 0.052, 0.104, 0.043, 0.069, 0.106, 0.070, 0.085, 0.099],
    "G3":  [0.010, 0.027, 0.056, 0.021, 0.036, 0.056, 0.038, 0.044, 0.051]
})

# Tabla A.5: Geometry factor Fcr
tabla_A5 = pd.DataFrame({
    "a/w":   [0.125, 0.125, 0.125, 0.250, 0.250, 0.250, 0.500, 0.500, 0.500, 0.750, 0.750, 0.750],
    "ri/w":  [5,     10,    20,    5,     10,    20,    5,     10,    20,    5,     10,    20],
    "Fcr":   [1.16,  1.19,  1.22,  1.26,  1.32,  1.36,  1.61,  1.82,  2.03,  2.15,  2.49,  2.89]
})

def interpolar_coeficientes_G(a_c_objetivo, a_w_objetivo):
    """
    Interpola los coeficientes G0, G1, G2 y G3 a partir de la Tabla A.2 del CSA N285.8-15
    según los valores dados de a/c y a/w.

    Parámetros:
    - a_c_objetivo: razón a/c del defecto
    - a_w_objetivo: razón a/w del defecto

    Retorna:
    - Diccionario con los coeficientes interpolados {G0, G1, G2, G3}
    """

    puntos = tabla_A2[["a/c", "a/w"]].values
    G0_interp = griddata(puntos, tabla_A2["G0"].values, (a_c_objetivo, a_w_objetivo), method='linear')
    G1_interp = griddata(puntos, tabla_A2["G1"].values, (a_c_objetivo, a_w_objetivo), method='linear')
    G2_interp = griddata(puntos, tabla_A2["G2"].values, (a_c_objetivo, a_w_objetivo), method='linear')
    G3_interp = griddata(puntos, tabla_A2["G3"].values, (a_c_objetivo, a_w_objetivo), method='linear')

    return {
        "G0": float(G0_interp),
        "G1": float(G1_interp),
        "G2": float(G2_interp),
        "G3": float(G3_interp),
    }


def interpolar_Fax(a_w_objetivo, ri_w_objetivo):
    """
    Interpola el valor del factor geométrico Fax a partir de la tabla A.3
    según los valores objetivo de a/w y ri/w.

    Parámetros:
    - a_w_objetivo: Relación a/w objetivo (profundidad del defecto / espesor de pared) [adimensional]
    - ri_w_objetivo: Relación ri/w objetivo (radio interno / espesor de pared) [adimensional]

    Retorna:
    - Valor de Fax [adimensional] por interpolación lineal sobre la
      triangulación de los puntos de la Tabla A.3.
    """
    puntos = tabla_A3[["a/w", "ri/w"]].values
    valores = tabla_A3["Fax"].values
    return float(griddata(puntos, valores, (a_w_objetivo, ri_w_objetivo), method='linear'))


def _fp_por_presion_A_5_7(coef, a, w, ri, ro):
    """Factor de presión en el punto profundo con los G de la Tabla A.2."""
    t = a / ri
    parte_geom = (
        2 * coef["G0"] - 2 * t * coef["G1"]
        + 3 * t**2 * coef["G2"] - 4 * t**3 * coef["G3"]
    )
    return (w * ro / (ro**2 - ri**2)) * parte_geom


def funcion_Fp_y_Fm_DP_A_5_7_8_CORREGIDA(a, c, w, ri, ro):
    """
    Calcula los factores de corrección geométrica Fp^DP y Fm^DP para una falla axial en el punto más profundo
    de penetración del defecto, según las secciones A.5.2.2.4.2, A.5.2.2.4.3 y A.5.2.2.4.4 del CSA N285.8-15.

    Aplica:
    - Ecuación A.5-7 para Fp^DP cuando 0.20 ≤ a/c ≤ 1.0 y 0.20 ≤ a/w ≤ 0.80
    - Ecuación A.5-8 para Fm^DP en el mismo dominio
    - Ecuaciones A.5-9 a A.5-11 para Fp^DP y Fm^DP cuando a/w tiende a 0
    - Ecuaciones A.5-12 y A.5-13 con interpolación de la tabla A.3 si a/c = 0

    Parámetros:
    - a : profundidad del defecto [mm]
    - c : semi-longitud axial del defecto [mm]
    - w : espesor de pared del tubo [mm]
    - ri: radio interno [mm]
    - ro: radio externo [mm]

    Retorna:
    - (Fp_DP, Fm_DP): tuple con los factores de corrección geométrica
    """

    a_c = a / c
    a_w = a / w
    ri_w = ri / w

    # Caso especial A.5.2.2.4.4: a/c = 0
    if a_c == 0:
        Fax = interpolar_Fax(a_w, ri_w)
        if Fax is None:
            return None, None
        Fp_DP = (2 * w * ro / (ro**2 - ri**2)) * Fax
        Fm_DP = 1.1261 + 0.6512 * a_w + 2.1839 * (a_w ** 2) + 3.7292 * (a_w ** 3)
        return Fp_DP, Fm_DP

    # Dominio válido para interpolación desde Tabla A.2. Caso A.5.2.2.4.2
    if 0.20 <= a_c <= 1.0 and 0.20 <= a_w <= 0.80:
        coef = interpolar_coeficientes_G(a_c, a_w)
        if None in (coef['G0'], coef['G1'], coef['G2'], coef['G3']):
            return None, None

        Fp_DP = _fp_por_presion_A_5_7(coef, a, w, ri, ro)

        # Fm^DP - Ecuación A.5-8
        Fm_DP = coef['G0']
        return Fp_DP, Fm_DP

    # Dominio de a/w pequeño para ecuaciones A.5-9 a A.5-11
    elif 0.0 <= a_c <= 1.0 and abs(a_w) < 0.2:
        M = 1.13 - 0.07 * (a_c) ** 0.5
        Fp_DP = (2 * w * ro / (ro**2 - ri**2)) * M
        Fm_DP = M
        return Fp_DP, Fm_DP

    # Fuera del dominio válido
    return None, None


def factores_griddata_isi2024(a, c, w, ri, ro):
    """Fp del punto profundo para las dos celdas someras del estudio ISI 2024.

    Los nodos se calculan con CSA N285.8-15, A.5.2.2.4, pp. 94–95.
    La triangulación entre dominios es la hipótesis de reproducción.
    Todas las dimensiones se expresan en mm. Fm conserva el límite A.5-11.
    """
    if not all(math.isfinite(v) and v > 0 for v in (a, c, w, ri, ro)):
        raise ValueError("Las cinco dimensiones deben ser positivas y finitas.")
    x, y = a / c, a / w
    if not (math.isclose(ro, ri + w) and x <= 0.40 and y < 0.20 and 10 <= ri/w <= 20):
        raise ValueError("Geometría fuera de la malla somera ISI 2024 o radio exterior inválido.")

    # Vértices en sentido antihorario desde el inferior izquierdo, tal como
    # en CUF_presiones_continuas_ISI2024. El orden importa en la celda cuadrada.
    izq, der = (0.0, 0.20) if x < 0.20 else (0.20, 0.40)
    escala = 2 * w * ro / (ro**2 - ri**2)

    def superior(xi):
        if xi == 0:
            # A.5-12 y Tabla A.3 para la grieta axial larga.
            return (xi, 0.125, escala * interpolar_Fax(0.125, ri / w))
        # A.5-7 y Tabla A.2. La profundidad 0,20 w corresponde solo al nodo.
        coef = interpolar_coeficientes_G(xi, 0.20)
        return (xi, 0.20, _fp_por_presion_A_5_7(coef, 0.20 * w, w, ri, ro))

    nodos = np.array([
        (izq, 0.0, escala * (1.13 - 0.07 * math.sqrt(izq))),
        (der, 0.0, escala * (1.13 - 0.07 * math.sqrt(der))),
        superior(der),
        superior(izq),
    ])
    # Los cuatro nodos de la segunda celda son cocirculares. Fijar la
    # diagonal descendente del ensayo evita empates de Qhull entre versiones.
    if izq == 0.20:
        indices = [0, 1, 3] if x + y <= der else [1, 2, 3]
        nodos = nodos[indices]
    # Cada fila contiene (a/c, a/w, Fp). Se evalúa en la geometría de la indicación.
    puntos = nodos[:, :2]
    valores_Fp = nodos[:, 2]
    punto_evaluacion = (x, y)

    fp = griddata(
        points=puntos,
        values=valores_Fp,
        xi=punto_evaluacion,
        method="linear",
        rescale=False,
    ).item()
    if not math.isfinite(fp):
        raise ValueError("El punto (a/c, a/w) cae fuera de la triangulación de Fp.")
    fm = 1.13 - 0.07 * math.sqrt(x)
    return fp, fm


def factores_profundos_isi2024(a, c, w, ri, ro, *, por_regiones=False):
    """Devuelve (Fp, Fm) para el ensayo axial de la ISI 2024, con longitudes en mm.

    CSA N285.8-15, A.5.2.2.4, ecuaciones A.5-7 a A.5-12 y tablas A.2 y A.3.
    La transición lineal de Fp hasta a/w = 0,20 es una hipótesis del ensayo.
    Se conserva el Fm del límite de poca profundidad. El radio exterior es ri + w.
    En la variante por regiones el primer nodo de A.3 se une con el de A.2
    para las fallas someras del estudio. Se valida el dominio de ese tramo.
    """
    if not all(math.isfinite(v) and v > 0 for v in (a, c, w, ri, ro)) or ro <= ri:
        raise ValueError("Se requieren dimensiones positivas y finitas, con ro > ri.")
    a_c = a / c
    a_w = a / w
    if not (0 < a_c <= 1 and 0 < a_w < 0.20):
        raise ValueError("El ensayo ISI 2024 requiere 0 < a/c ≤ 1 y 0 < a/w < 0,20.")

    # Límite a/w → 0, ecuaciones A.5-9 a A.5-11 del paso 6.
    fp_limite, fm = funcion_Fp_y_Fm_DP_A_5_7_8_CORREGIDA(a, c, w, ri, ro)

    # En el borde se evalúa A.5-7 con a = 0,20 w. La profundidad UT se
    # conserva en Q, en la raíz de A.5-1 y en el peso de interpolación.
    if math.isclose(a_c, 0.20, rel_tol=0, abs_tol=1e-12):
        a_c = 0.20
    coef = interpolar_coeficientes_G(max(a_c, 0.20), 0.20)
    fp_borde = _fp_por_presion_A_5_7(coef, 0.20 * w, w, ri, ro)
    profundidad_borde = 0.20
    if a_c < 0.20:
        # Unir el extremo a/c = 0 de A.5-12 con a/c = 0,20 de A.5-7.
        inicio_a3 = 0.125 if por_regiones else 0.20
        profundidad_borde = inicio_a3 + (0.20 - inicio_a3) * a_c / 0.20
        if a_w > profundidad_borde:
            raise ValueError("La geometría supera el tramo somero del ensayo por regiones.")
        fax = interpolar_Fax(inicio_a3, ri / w)
        fp_axial = (2 * w * ro / (ro**2 - ri**2)) * fax
        fp_borde = np.interp(a_c, [0.0, 0.20], [fp_axial, fp_borde])
    if not math.isfinite(fp_borde):
        raise ValueError("Geometría fuera de las tablas A.2 o A.3 para interpolar Fp.")
    fp = np.interp(a_w, [0.0, profundidad_borde], [fp_limite, fp_borde])
    return float(fp), fm


# Función para interpolar Tabla A.4
def interpolar_coeficientes_G_A4(a_c_objetivo, a_w_objetivo):
    puntos = tabla_A4[["a/c", "a/w"]].values
    G0 = float(griddata(puntos, tabla_A4["G0"].values, (a_c_objetivo, a_w_objetivo), method='linear'))
    G1 = float(griddata(puntos, tabla_A4["G1"].values, (a_c_objetivo, a_w_objetivo), method='linear'))
    G2 = float(griddata(puntos, tabla_A4["G2"].values, (a_c_objetivo, a_w_objetivo), method='linear'))
    G3 = float(griddata(puntos, tabla_A4["G3"].values, (a_c_objetivo, a_w_objetivo), method='linear'))
    return G0, G1, G2, G3

def interpolar_Fcr(a_w_objetivo, ri_w_objetivo):
    """
    Interpola el factor geométrico Fcr para una falla circunferencial de 360°
    según la Tabla A.5 del CSA N285.8-15.

    Parámetros:
    -----------
    a_w_objetivo : float
        Relación a/w de la falla circunferencial (profundidad sobre espesor).
    ri_w_objetivo : float
        Relación ri/w (radio interno sobre espesor de pared).

    Retorna:
    --------
    Fcr_interp : float
        Valor interpolado del factor geométrico Fcr.
    """
    puntos = tabla_A5[["a/w", "ri/w"]].values
    valores = tabla_A5["Fcr"].values
    Fcr_interp = griddata(puntos, valores, (a_w_objetivo, ri_w_objetivo), method='linear')

    if np.isnan(Fcr_interp):
        raise ValueError("Parámetros fuera del dominio de interpolación de la Tabla A.5")

    return float(Fcr_interp)

# Función principal para Fp^SP y Fm^SP
def funcion_Fp_y_Fm_SP_A_5_2_2_5(a, c, w, ri, ro):
    """
    Calcula los factores de corrección geométrica Fp^SP y Fm^SP para una falla axial
    en el punto de intersección con la superficie libre según CSA N285.8-15 Sección A.5.2.2.5.

    Devuelve Fp_SP, Fm_SP según:
    - A.5.2.2.5.2 si 0.20 <= a/c <= 1.0 y 0.20 <= a/w <= 0.80
    - A.5.2.2.5.3 si 0.20 <= a/c <= 1.0 y a/w tiende a 0
    """

    a_c = a / c
    a_w = a / w
    a_ri = a / ri

    # Caso 1: Dominio válido de interpolación (A.5.2.2.5.2)
    if 0.20 <= a_c <= 1.0 and 0.20 <= a_w <= 0.80:
        G0, G1, G2, G3 = interpolar_coeficientes_G_A4(a_c, a_w)
        parte_geom = 2 * G0 - 2 * a_ri * G1 + 3 * a_ri**2 * G2 - 4 * a_ri**3 * G3
        Fp_SP = (w * ro / (ro**2 - ri**2)) * parte_geom
        Fm_SP = G0
        return Fp_SP, Fm_SP

    # Caso 2: a/w → 0 (A.5.2.2.5.3)
    elif 0.0 <= a_c <= 1.0 and abs(a_w) < 0.2:          # desviacion de la norma 0.20 ≤ a/c ≤ 1.0
        M_f0 = (1.21 - 0.1 * (a_c) + 0.1 * (a_c)**4) * (a_c)**0.5
        Fp_SP = (2 * w * ro / (ro**2 - ri**2)) * M_f0
        Fm_SP = M_f0
        return Fp_SP, Fm_SP

    return None, None


def correccion_geometrica_circunferencial(a, b, w, ri, tipo="parcial"):
    """
    Calcula el factor de corrección geométrica Fc^DP para una falla circunferencial interna.

    Parámetros:
    -----------
    a : float
        Profundidad de la falla [mm]
    b : float
        Mitad de la longitud circunferencial de la falla [mm]
    w : float
        Espesor de pared del tubo [mm]
    ri : float
        Radio interno del tubo [mm]
    tipo : str
        Tipo de falla: 'parcial' o '360'

    Retorna:
    --------
    Fc_DP : float
        Factor de corrección geométrica Fc^DP
    """
    a_b = a / b
    a_w = a / w
    ri_w = ri / w

    if tipo == "360" and 0.125<=a_w<=0.750:
        # A.5.2.3.4.4 -> Fc^DP = Fcr
        return interpolar_Fcr(a_w, ri_w)

    elif 0.0<=a_b <= 0.20 and a_w < 0.2:
        # A.5.2.3.4.3 -> Fc^DP = M1
        M1 = 1.13 - 0.09 * a_b
        return M1

    elif 0.20 <= a_b <= 2.5 and 0.0 <= a_w <= 0.80:         # modificado limite superior de a_b por O11-1
        # A.5.2.3.4.2 -> Fórmula general
        M1 = 1.13 - 0.09 * a_b
        M2 = -0.54 + 0.89 / (0.2 + a_b)
        M3 = 0.5 - (1 / (0.65 + a_b)) + 14 * (1 - a_b) ** 24
        Fc_DP = M1 + M2 * (a_w) ** 2 + M3 * (a_w) ** 4
        return Fc_DP

    else:
        raise ValueError("Parámetros fuera del rango aplicable para A.5.2.3.4")

'''
def calcular_KI_axial_con_plastic_zone(a, c, p, r_i, w, sigma_res, Fp, Fm, K_deep, K_surf, sigma_y):
    """
    Calcula el factor de intensidad K_I para falla axial CON corrección de zona plástica,
    según CSA N285.8-15 (Ecuaciones A.5-1 a A.5-6, Sección A.5.2.2.3).

    En caso de realizar el calculo para fallas circunferenciales reemplazar cc (la semilongitud axial que se usa en fallas axiales) por 
    b (la mitad de la longitud de la falla circunferencial) (A.5.2.3.3)

    IMPORTANTE: Esta corrección de zona plástica SOLO debe aplicarse cuando el cálculo
    de K_I se usa para evaluar la iniciación del crecimiento de falla
    conforme a la Sección A.5.4 del código (fracture initiation evaluation).
    NO aplicar en evaluaciones de crecimiento por fatiga o DHC (A.5.3).

    Parámetros:
    - a: profundidad del defecto [mm]
    - c: semilongitud axial del defecto [mm]
    - p: presión interna [MPa]
    - r_i: radio interno del tubo [mm]
    - w: espesor del tubo [mm]
    - sigma_res: tensión residual [MPa]
    - Fp: factor geométrico por presión
    - Fm: factor geométrico por membrana
    - K_deep: K_I en el punto más profundo de la falla [MPa√m]
    - K_surf: K_I en el punto de intersección con la superficie [MPa√m]
    - sigma_y: tensión de fluencia del material [MPa]

    Retorna:
    - K_I corregido [MPa√m] usando dimensiones efectivas a_e, c_e
    """

    # Radios de zona plástica (ecuaciones A.5-4 y A.5-6)
    r_yf = (1 / (6 * math.pi)) * (K_deep / sigma_y) ** 2
    r_yc = (1 / (2 * math.pi)) * (K_surf / sigma_y) ** 2

    # Dimensiones efectivas con corrección plástica (A.5-3 y A.5-5)
    a_e = a + r_yf
    c_e = c + r_yc

    # Q corregido (Ecuación A.5-2)
    Q_e = 1 + 1.464 * (a_e / c_e) ** 1.65

    # Cálculo completo (A.5-1) con dimensiones corregidas
    term_presion = p * (r_i / w + 1) * Fp
    K_I_corr = (term_presion + sigma_res) * Fm * math.sqrt((math.pi * a_e / Q_e) / 1000.0)

    return K_I_corr
'''

def calcular_KI_general(
    tipo_falla,              # "axial" o "circunferencial"
    punto,                   # "profundo", "superficie" o "corrección plastica"
    a,                       # profundidad del defecto [mm]
    c_o_b,                   # semi-longitud axial (c) o mitad de longitud circunferencial (b) [mm]
    p,                       # presión interna [MPa]
    r_i,                     # radio interno [mm]
    w,                       # espesor de pared [mm]
    sigma_res,              # tensión residual [MPa]
    ro=None,                 # radio externo [mm] — requerido para fallas axiales
    tipo_circunf="parcial",   # "parcial" o "360" — requerido solo para circunferenciales
    T=None,                  # temperatura [°C] - requerido solo para corrección plástica
    sigma=0,
    *,
    factores_axiales_profundos=None,
):
    """
    Calcula el K_I base para falla axial o circunferencial, en el punto profundo o de superficie libre.

    Parámetros:
    - tipo_falla : "axial" o "circunferencial"
    - punto      : "profundo" o "superficie"
    - a          : profundidad del defecto [mm]
    - c_o_b      : semilongitud c (axial) o b (circunferencial) [mm]
    - p          : presión interna [MPa]
    - r_i        : radio interno [mm]
    - w          : espesor de pared [mm]
    - sigma_res  : tensión residual [MPa]
    - ro         : radio externo [mm] (requerido solo para fallas axiales)
    - tipo_circunf : "parcial" o "360" (solo para fallas circunferenciales)

    Retorna:
    - K_I : factor de intensidad de tensiones [MPa·√m]
    """

    if factores_axiales_profundos is not None and (tipo_falla, punto) != ("axial", "profundo"):
        raise ValueError("Fp y Fm del punto profundo requieren una componente axial en ese punto.")

    if tipo_falla == "axial":
        c = c_o_b

        if ro is None:
            raise ValueError("Para fallas axiales se requiere el radio externo (ro)")

        # Axial
        if punto != "corrección plastica":
            if punto == "profundo":
                if factores_axiales_profundos is None:
                    Fp, Fm = funcion_Fp_y_Fm_DP_A_5_7_8_CORREGIDA(a, c, w, r_i, ro)
                else:
                    Fp, Fm = factores_axiales_profundos
            else:  # punto == "superficie"
                Fp, Fm = funcion_Fp_y_Fm_SP_A_5_2_2_5(a, c, w, r_i, ro)

            return calcular_KI_axial(a, c, p, r_i, w, sigma_res, Fp, Fm)
        
        else:
            Fp, Fm = funcion_Fp_y_Fm_DP_A_5_7_8_CORREGIDA(a, c, w, r_i, ro)
            K_I_Deep = calcular_KI_axial(a, c, p, r_i, w, sigma_res, Fp, Fm)
            Fp, Fm = funcion_Fp_y_Fm_SP_A_5_2_2_5(a, c, w, r_i, ro)
            K_I_Sup = calcular_KI_axial(a, c, p, r_i, w, sigma_res, Fp, Fm)

            sigma_y = sigma_y_transverse_lb(T)

            return calcular_KI_con_plastic_zone(tipo_falla, a, c, p, r_i, w, sigma_res, Fp, Fm, K_I_Deep, K_I_Sup, sigma_y)

        # Circunferencial
    
    if tipo_falla == "circunferencial":
        b = c_o_b
        if punto != "corrección plastica":
            if punto == "profundo":
                Fc = correccion_geometrica_circunferencial(a, b, w, r_i, tipo=tipo_circunf)
            else:  # punto == "superficie"
                Fc = correccion_geometrica_superficie_libre_circunferencial(a, b, w)

            return calcular_KI_falla_circunferencial(sigma, a, b, Fc)
            
        else:
            Fc = correccion_geometrica_circunferencial(a, b, w, r_i, tipo=tipo_circunf)
            K_I_Deep = calcular_KI_falla_circunferencial(sigma, a, b, Fc)
            Fc = correccion_geometrica_superficie_libre_circunferencial(a, b, w)
            K_I_Sup = calcular_KI_falla_circunferencial(sigma, a, b, Fc)
            Fp = 0
            Fm = 0

            sigma_y = sigma_y_axial_lb(T)
            return calcular_KI_con_plastic_zone(tipo_falla, a, b, sigma, r_i, w, sigma_res, Fp, Fm, K_I_Deep, K_I_Sup, sigma_y)



    else:
        raise ValueError("tipo_falla debe ser 'axial' o 'circunferencial'")
    
    




def calcular_Ki_axial(T):
    """
    Calcula la tenacidad de iniciación de fractura radial-axial K_i^Axial
    para tubos de presión Zr-2.5 wt% Nb, según CSA N285.8-15 D.8.2
    (Ecuación D.8-1).

    Ecuación D.8-1:
        K_i^Axial [MPa√m] = 26.3 + 0.0227 * T(°C)

    Parámetros:
    - T: temperatura en °C


    Retorna:
    - K_i^Axial en MPa√m
    """

    return 26.3 + 0.022 * float(T)

def calcular_Ki_circ(T):
    """
    Calcula la tenacidad de iniciación de fractura radial-transversal K_i^Circ
    para tubos de presión Zr-2.5 wt% Nb, según CSA N285.8-15 D.8.3
    (Ecuación D.8-3).

    Ecuación D.8-3:
        K_i^Circ [MPa√m] = 29.9 + 0.0647 * T(°C)

    Parámetros:
    - T: temperatura en °C

    Retorna:
    - K_i^Circ en MPa√m
    """

    return 29.9 + 0.0647 * float(T)

def invertir_tabla(df):

    if (inlet_outlet == 'Outlet'):
        for col in df.columns:
            # Si todos los elementos de la columna son listas
            if df[col].apply(lambda x: isinstance(x, list)).all():
                df[col] = df[col].apply(lambda x: x[::-1])
    
    return df


def profile_scale(
    df_ref,                              # Tabla de referencia
    df_conv_p,                             # Tabla  con los datos para conversión de presión
    df_t,                                  # Tabla  con los datos para conversión de temperatura
):


    perfiles_por_tiempo = {}
    for j in range(len(df_conv_p)):
        Pconv_xi = []
        Tconv_xi = []
        X = []

        for i in range(len(df_ref)):
            
            # Interpolación de la presión

            Pref_xi= df_ref.loc[i,'Presión (MPa(a))']-0.1013
            Pconv_x0= df_conv_p.loc[j ,'Pressure (MPa(g))']
            Pref_x0= df_ref.loc[0,'Presión (MPa(a))']-0.1013
            Pconv_xi.append(Pref_xi*Pconv_x0/Pref_x0)
            X.append(df_ref.loc[i,'Distancia desde entrada F/C (m)'])

            # Interpolación de la temperatura

            for k in range(len(df_t)):
            
                if df_conv_p.loc[j ,'Time (sec)'] == df_t.loc[k ,'Time (sec)']:
                    Tref_xi= df_ref.loc[i,'Temperatura (°C)']
                    Tconv_x0= df_t.loc[k ,'Temperature (°C)']
                    Tref_x0= df_ref.loc[0,'Temperatura (°C)']
                    Tconv_xi.append(Tref_xi*Tconv_x0/Tref_x0)
                    break
                    

                elif df_conv_p.loc[j ,'Time (sec)'] < df_t.loc[k ,'Time (sec)']:
                    Tref_xi= df_ref.loc[i,'Temperatura (°C)']
                    Tconv_x0= df_t.loc[k-1 ,'Temperature (°C)']
                    Tref_x0= df_ref.loc[0,'Temperatura (°C)']
                    Tconv_x0= df_conv_p.loc[j ,'Time (sec)']*df_t.loc[k-1 ,'Temperature (°C)']/df_t.loc[k-1 ,'Time (sec)']
                    Tconv_xi.append(Tref_xi*Tconv_x0/Tref_x0)
                    break


        df_save = pd.DataFrame({
        "Distancia desde entrada F/C (m)": X,
        "Presión (MPa(g))": Pconv_xi,
        "Temperatura (°C)": Tconv_xi
        })

        t_key = df_conv_p.loc[j,'Time (sec)']  
        perfiles_por_tiempo[t_key] = df_save

    return perfiles_por_tiempo


    




    '''

    # DataFrame de temperatura (°C)
    df_t = pd.DataFrame({
    "Time (sec)": t_time,
    "Temperature (°C)": t_c
    })

    datos = {
    "presion": df_presion,
    "temperatura": df_temperatura,
    "caudal": df_caudal,
    }

    q_ref_req = np.interp(x_req_mm, x_ref_mm, q_ref, left=q_ref[0], right=q_ref[-1])

    

    if mode not in {"pressure", "temperature"}:
        raise ValueError("mode debe ser 'pressure' o 'temperature'.")

    if Q_in_new is None:
        unidad = "MPa(a)" if mode == "pressure" else "°C"
        raise ValueError(f"Debes indicar Q_in_new [{unidad}].")

    # --- Selección de columna y metadatos según modo ---
    if mode == "pressure":
        table_q_col = table_p_col
        unidades = "MPa(a)"
        name_suffix = "(scale, P)"
    else:
        table_q_col = table_t_col
        unidades = "°C"
        name_suffix = "(scale, T)"

    if table_q_col not in table.columns:
        raise ValueError(f"La columna '{table_q_col}' no está en 'table' para mode='{mode}'.")

    # --- 1) Perfil de referencia ---
    # x_ref_mm: distancias del perfil de referencia convertidas de [m] a [mm]
    # q_ref: valores del perfil de referencia [MPa(a)] o [°C]
    x_ref_mm = table[table_x_col].to_numpy() * 1000.0  # [mm]
    q_ref    = table[table_q_col].to_numpy()           # [unidades según modo]

    # Ordenar por seguridad
    order = np.argsort(x_ref_mm)
    x_ref_mm = x_ref_mm[order]
    q_ref    = q_ref[order]

    # --- 2) Posiciones objetivo ---
    # x_req_mm: posiciones donde queremos evaluar, llevadas al sistema del perfil de referencia [mm]
    x_req_mm = df_points[x_col].to_numpy() - offset_mm  # [mm]

    # --- 3) Interpolación del perfil de referencia ---
    # q_ref_req: valor de referencia interpolado en x_req_mm [unidades según modo]
    if extrapolate:
        q_ref_req = np.interp(x_req_mm, x_ref_mm, q_ref, left=q_ref[0], right=q_ref[-1])
    else:
        x_lo, x_hi = x_ref_mm[0], x_ref_mm[-1]
        x_req_mm_clip = np.clip(x_req_mm, x_lo, x_hi)
        q_ref_req = np.interp(x_req_mm_clip, x_ref_mm, q_ref)

    # --- 4) Valor de referencia en la entrada ---
    # Q_in_ref: valor del perfil de referencia en x=0 [MPa(a) o °C]
    Q_in_ref = np.interp(0.0, x_ref_mm, q_ref, left=q_ref[0], right=q_ref[-1])
    if Q_in_ref == 0:
        raise ZeroDivisionError("Q_in_ref = 0 en la tabla; no puede escalarse (división por cero).")

    # --- 5) Escalado ---
    # k: factor de escala (adimensional)
    # q_new: valor escalado en las posiciones objetivo [MPa(a) o °C]
    k = Q_in_new / Q_in_ref     # [-]
    q_new = k * q_ref_req       # [unidades según modo]

    # SALIDA: Serie con nombre informativo y el índice de df_points
    return pd.Series(q_new, index=df_points.index, name=f"{table_q_col} {name_suffix}")  # [MPa(a) o °C]

    '''
