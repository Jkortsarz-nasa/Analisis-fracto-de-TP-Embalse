"""Criterio de iniciación de fractura — CSA N285.8, sección A.5.4.

Código modularizado a partir de ``Versión final(3).ipynb``.
Las ecuaciones, unidades y comentarios técnicos se preservaron.
"""

def chequeo_iniciacion_fractura(KI_aplicado, KI_critico, SF=None, nivel_servicio=None):
    """
    Evalúa si la grieta axial inicia fractura según el criterio de la ecuación A.5-41,
    usando el factor de seguridad más conservador si no se especifica.

    Parámetros:
    ------------
    KI_aplicado    : float
        Valor aplicado de K_I [MPa√m]
    KI_critico     : float
        Tenacidad a la fractura del material K_Ic [MPa√m]
    SF             : float, opcional
        Factor de seguridad contra iniciación. Si no se da, se usará el del nivel_servicio o el más conservador.
    nivel_servicio : str, opcional
        Nivel de carga de servicio: 'A', 'B', 'C' o 'D'. Se ignora si se da SF explícitamente.

    Retorna:
    ---------
    cumple : bool
        True si se cumple la condición de no fractura.
    margen : float
        Diferencia entre el límite permitido y el valor aplicado [MPa√m]
    SF_utilizado : float
        Valor del factor de seguridad realmente aplicado
    """
    # Tabla 2 – factores por nivel
    factores_tabla = {'A': 3.0, 'B': 2.7, 'C': 1.7, 'D': 1.5}

    if SF is None:
        if nivel_servicio is not None:
            SF_utilizado = factores_tabla.get(nivel_servicio.upper(), 3.0)
        else:
            SF_utilizado = 3.0  # más conservador por defecto
    else:
        SF_utilizado = SF

    KI_limite = KI_critico / SF_utilizado
    margen = KI_limite - KI_aplicado
    cumple = KI_aplicado <= KI_limite

    return cumple, margen, SF_utilizado
