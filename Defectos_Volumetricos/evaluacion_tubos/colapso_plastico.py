"""Evaluación de colapso plástico — CSA N285.8, sección A.5.5.

Código modularizado a partir de ``Versión final(3).ipynb``.
Las ecuaciones, unidades y comentarios técnicos se preservaron.
"""

import numpy as np

def evaluar_colapso_plastico_axial(a, c, w, rm, Sy, Su, sigma_theta_p, SF_C=None, nivel_servicio=None, infinita=False):
    """
    Evalúa si una falla axial part-through-wall cumple el criterio de colapso plástico.

    Parámetros:
    ------------
    a              : float
        Profundidad de la falla [m]
    c              : float
        Semilongitud axial de la falla [m]
    w              : float
        Espesor de pared del tubo [m]
    rm             : float
        Radio medio del tubo [m]
    Sy             : float
        Límite elástico del material [MPa]
    Su             : float
        Resistencia última del material [MPa]
    sigma_theta_p  : float
        Tensión circunferencial primaria aplicada [MPa]
    SF_C           : float, opcional
        Factor de seguridad contra colapso plástico
    nivel_servicio : str, opcional
        Nivel de servicio: 'A', 'B', 'C', 'D'
    infinita       : bool
        Si la falla es axial infinitamente larga (usa A.5-45)

    Retorna:
    ---------
    cumple        : bool
        True si la falla es aceptable, False si colapsa
    margen        : float
        Margen respecto al criterio (positivo = seguro)
    sigma_theta_f : float
        Tensión circunferencial límite de colapso plástico [MPa]
    """
    # Valores por defecto de SF_C (Tabla 2)
    SF_C_por_nivel = {'A': 3.0, 'B': 2.7, 'C': 1.7, 'D': 1.5}
    if SF_C is None:
        if nivel_servicio is not None:
            SF_C = SF_C_por_nivel.get(nivel_servicio.upper(), 3.0)
        else:
            SF_C = 3.0  # por defecto, el más conservador

    # Tensión de flujo (flow stress)
    sigma_f = 0.5 * (Sy + Su)

    # Cálculo de la tensión límite
    if infinita:
        # Ecuación A.5-45 (falla infinitamente larga)
        sigma_theta_f = sigma_f * (1 - (a / w))
    else:
        # Ecuación A.5-42 (falla axial general)
        M = (1 + 1.255 * ((c ** 2) / (rm * w)) - 0.0135 * ((c ** 2) / (rm * w))**2) ** 0.5
        sigma_theta_f = sigma_f * (1 - (a / w)) / (1 - (a / (M * w)))

    # Evaluación
    sigma_theta_f_limite = sigma_theta_f / SF_C
    margen = sigma_theta_f_limite - sigma_theta_p
    cumple = sigma_theta_p <= sigma_theta_f_limite

    return cumple, margen, sigma_theta_f


def evaluacion_colapso_plastico_circunferencial(
    a, w, b, r_i, sigma_f, SF_Lc,
    sigma_0a_r, sigma_0a_F, sigma_0a_b
):
    """
    Evalúa el colapso plástico por falla circunferencial part-through-wall
    bajo tensión axial de membrana y flexión.

    Parámetros
    ----------
    a : float
        Profundidad de la falla [mm]
    w : float
        Espesor de la pared del tubo [mm]
    b : float
        Ancho de la falla [mm]
    r_i : float
        Radio interno del tubo [mm]
    sigma_f : float
        Tensión de fluencia del material [MPa]
    SF_Lc : float
        Factor de seguridad contra colapso plástico
    sigma_0a_r : float
        Tensión axial primaria por presión interna [MPa]
    sigma_0a_F : float
        Tensión axial primaria por carga axial [MPa]
    sigma_0a_b : float
        Tensión axial de flexión en el sitio de la falla [MPa]

    Retorna
    -------
    dict
        Resultados con estado de aceptación y tensiones límite.
    """
    # Ángulo de la falla
    theta_c = b / r_i  # radianes
    gamma = np.arcsin((a / (2 * w)) * np.sin(theta_c))

    # Tensión límite para membrana
    sigma_m_lim = sigma_f * (1 - (a / w) * (theta_c / np.pi) - 2 * (gamma / np.pi))

    # Tensión axial total
    sigma_0a_m = sigma_0a_r + sigma_0a_F

    # Verificación membrana
    criterio_m = sigma_0a_m <= sigma_m_lim / SF_Lc

    # Cálculo de eta y tensión límite de flexión
    eta = 0.5 * (np.pi - (theta_c / (a / w)) - np.pi * sigma_0a_m / sigma_f)
    if (theta_c + eta) <= np.pi:
        sigma_b_lim = (2 * sigma_f / np.pi) * (2 * np.sin(eta) - (a / w) * np.sin(theta_c))
    else:
        eta = np.pi - (np.pi / w) * (1 - (a / w) * (sigma_0a_m / sigma_f))
        sigma_b_lim = (2 * sigma_f / np.pi) * (2 - (a / w)) * np.sin(eta)

    # Verificación flexión
    sigma_b_aceptable = sigma_b_lim / SF_Lc - sigma_0a_m * (1 - 1 / SF_Lc)
    criterio_b = sigma_0a_b <= sigma_b_aceptable

    return {
        "theta_c_rad": theta_c,
        "gamma_rad": gamma,
        "sigma_m_lim_MPa": sigma_m_lim,
        "sigma_0a_m_MPa": sigma_0a_m,
        "criterio_membrana": criterio_m,
        "eta_rad": eta,
        "sigma_b_lim_MPa": sigma_b_lim,
        "sigma_b_aceptable_MPa": sigma_b_aceptable,
        "criterio_flexion": criterio_b
    }
