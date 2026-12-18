"""Revisión de pares después del paso 6. Requiere SciPy >= 1.9.

    revision = analizar_pares_2024(resultados_2024, ciclos_2024)
    display(revision["resumen"])
    display(revision["pares"].query("aumenta"))
    display(revision["asignaciones"].query("escenario == 'max_periodo'"))

Se parte de los ciclos individuales, antes de aplicar el plan del paso 6.
El máximo de CUF es una sensibilidad por indicación con pares disjuntos
por ocurrencia. La secuencia física requiere evidencia independiente.
"""

from itertools import permutations
from math import isclose

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, milp

from evaluacion_tubos.fatigue_A6_2 import (
    asignar_curva_material_A_6_2_1,
    calcular_S_por_condiciones_A_6_2_1,
    evaluar_uso_acumulado_A_6_2_4,
    generar_cycle_types_propuestos_A_6_2_4_3,
)


def _conteo(valor):
    numero = float(valor)
    if not numero.is_integer() or numero < 0:
        raise ValueError(f"Se esperaba un número entero de ciclos no negativo. Se recibió {valor}.")
    return int(numero)


def _tipos_evaluados(ciclos, detalle):
    """Mismas funciones de S y N que el ejecutor del paso 6, sin extrapolación."""
    radio_um = 1000 * detalle["rho_efectivo_D4_mm"]
    con_s = calcular_S_por_condiciones_A_6_2_1(ciclos, rho_um_por_defecto=radio_um)
    curva = asignar_curva_material_A_6_2_1(
        con_s,
        orientacion_falla=detalle["orientacion_falla"],
        modelo_curva_axial="deterministico",
        parametros_curva={"rho_um": radio_um, "permitir_extrapolacion_superior": False},
    )
    return curva["ciclos_con_N_i"]


def _examinar_pares(detalle, originales, periodo, secuencias):
    # A.6.2.4.3. Se ensayan ambos sentidos. El motor del proyecto verifica
    # el incremento estricto de rango y combina los extremos de tensión y KI.
    # Un ensayo unitario por par evita consumir ciclos de otras combinaciones.
    unitarios = {c["nombre"]: dict(c, n_i=1) for c in detalle["ciclos_individuales"]}
    individuales = _tipos_evaluados(list(unitarios.values()), detalle)
    simples = {c["nombre"]: c for c in individuales}
    filas, candidatos = {}, {}
    for a, b in permutations(sorted(unitarios), 2):
        bajo, alto = unitarios[a], unitarios[b]
        ensayo = generar_cycle_types_propuestos_A_6_2_4_3(
            [bajo, alto],
            metodo_S=detalle["metodo_S_seleccionado"],
            plan_superposicion=[{"origen_minimo": a, "origen_maximo": b}],
        )
        rango_a = bajo["sigma_max_MPa"] - bajo["sigma_min_MPa"]
        rango_b = alto["sigma_max_MPa"] - alto["sigma_min_MPa"]
        combinado = alto["sigma_max_MPa"] - bajo["sigma_min_MPa"]
        aplica = ensayo["auditoria_superposicion"][0]["aplicada"]
        n, fuente = secuencias.get((a, b), (0, ""))
        filas[a, b] = {
            "origen_minimo": a, "origen_maximo": b,
            "rango_a_MPa": rango_a, "rango_b_MPa": rango_b,
            "rango_par_MPa": combinado, "margen_MPa": combinado - max(rango_a, rango_b),
            "aumenta": aplica, "n_max_periodo": min(periodo[a], periodo[b]),
            "n_max_total": min(originales[a], originales[b]),
            "n_documentado": n, "fuente": fuente,
            "estado": "Descartado por rango",
        }
        if aplica:
            filas[a, b]["estado"] = "Documentado" if n else "Secuencia pendiente"
            candidatos[a, b] = ensayo["ciclos_superpuestos"][0]
        elif n:
            raise ValueError(f"El par {a} / {b} con conteo documentado no aumenta el rango.")

    pares = {}
    if candidatos:
        evaluados = _tipos_evaluados(list(candidatos.values()), detalle)
        for par, ciclo in zip(candidatos, evaluados, strict=True):
            a, b = par
            pares[par] = ciclo
            # Al formar un par se retiran dos aportes individuales.
            ganancia = 1 / ciclo["N_i"] - 1 / simples[a]["N_i"] - 1 / simples[b]["N_i"]
            filas[par].update(S_MPa=ciclo["S_MPa"], N_i=ciclo["N_i"], delta_U_por_par=ganancia)
    return filas, simples, pares


def _maximizar(filas, disponibles):
    """Maximiza el CUF con cantidades enteras y un único saldo por transitorio."""
    opciones = [par for par, f in filas.items() if f.get("delta_U_por_par", 0) > 0]
    if not opciones:
        return {}
    # Cada columna consume un ciclo de ambos orígenes. El saldo es compartido
    # aunque el mismo transitorio contribuya como mínimo y como máximo.
    matriz = np.array([[float(nombre in par) for par in opciones] for nombre in disponibles])
    saldo = np.array(list(disponibles.values()))
    beneficio = np.array([filas[par]["delta_U_por_par"] for par in opciones])
    solucion = milp(
        c=-beneficio / beneficio.max(),
        integrality=1,
        bounds=Bounds(0, np.inf),
        constraints=LinearConstraint(matriz, 0, saldo),
        options={"mip_rel_gap": 0.0},
    )
    if not solucion.success:
        raise RuntimeError(solucion.message)
    cantidades = np.rint(solucion.x).astype(int)
    if (np.max(abs(solucion.x - cantidades)) > 1e-6 or np.any(cantidades < 0)
            or np.any(matriz @ cantidades > saldo)):
        raise ArithmeticError("El reparto calculado viola la integridad o el saldo de ciclos.")
    return {par: int(n) for par, n in zip(opciones, cantidades) if n}


def _repartir_plan(plan, disponibles):
    """Repite la prioridad del plan anterior para aislar el efecto del período."""
    saldo = disponibles.copy()
    reparto = {}
    for par in plan:
        a, b = par
        n = min(saldo[a], saldo[b])
        if n:
            reparto[par] = n
            saldo[a] -= n
            saldo[b] -= n
    return reparto


def _evaluar_reparto(reparto, disponibles, originales, simples, pares):
    saldo = disponibles.copy()
    tipos = []
    for (a, b), n in reparto.items():
        saldo[a] -= n
        saldo[b] -= n
        if min(saldo[a], saldo[b]) < 0:
            raise ValueError(f"Se excedieron los ciclos disponibles para {a} / {b}.")
        tipos.append(dict(pares[a, b], n_i=n))
    for nombre, total in originales.items():
        # Las ocurrencias previas a la inspección siguen aportando al CUF.
        resto = total - disponibles[nombre] + saldo[nombre]
        if resto:
            tipos.append(dict(simples[nombre], n_i=resto))
    uso = evaluar_uso_acumulado_A_6_2_4(tipos)
    return uso["U_acumulado"], uso["detalle_por_tipo_ciclo"]


def analizar_pares_2024(resultados_2024, ciclos_2024, secuencias=None):
    """Calcula los escenarios y devuelve tablas con auditoría por indicación.

    secuencias es opcional. Cada clave (origen_minimo, origen_maximo) se
    asocia a (cantidad_observada, referencia) para el período posterior a la
    inspección. La corrida 'documentado' usa esas cantidades exactas.
    Sin secuencias, queda pendiente y su CUF se informa como NaN.

    'max_periodo' admite cuentas post-ISI y 'max_total' habilita todos los
    ciclos de entrada para emparejar. Ambos ensayan todos los candidatos de
    rango sin exigir una secuencia observada. El máximo es por indicación.
    Varias asignaciones pueden dar el mismo CUF. El plan anterior solo se
    utiliza en 'paso6' y 'plan_periodo' cuando está disponible.
    """
    # 18-31100-ASD-016 Rev. 0, §5.4, p. 14 y Tabla 8, p. 32. Para el caso
    # de referencia el paso 4 incluye 62 Warmup en el CUF y 38 desde la ISI.
    base = ciclos_2024.set_index("Loading Condition", verify_integrity=True)
    originales = base["n_CUF_2024"].map(_conteo).to_dict()
    periodo = base["n_42254_105000"].map(_conteo).to_dict()
    if not resultados_2024 or not originales or any(periodo[k] > n for k, n in originales.items()):
        raise ValueError("Revisar las indicaciones y los conteos por período.")
    # DS-001 Rev. 2, Tabla 4, notas 5 y 20, pp. 44–45 y Apéndice C.
    # Las curvas por evento y las envolventes no acreditan repeticiones
    # compartidas entre dos transitorios diferentes.
    evidencia = {}
    for (a, b), (n, fuente) in (secuencias or {}).items():
        if a == b or a not in originales or b not in originales:
            raise ValueError(f"Orígenes de secuencia inválidos para {a} / {b}.")
        if not isinstance(fuente, str) or not fuente.strip() or _conteo(n) == 0:
            raise ValueError("Cada secuencia requiere una referencia y un conteo positivo.")
        evidencia[a, b] = (_conteo(n), fuente.strip())

    resumen, combinaciones, asignaciones, aportes = [], [], [], []
    for clave, resultado in resultados_2024.items():
        detalle, = resultado["resultados_por_indicacion"]
        ciclos = detalle["ciclos_individuales"]
        conteos = {c["nombre"]: _conteo(c["n_i"]) for c in ciclos}
        if (detalle["clave_indicacion"] != clave or len(conteos) != len(ciclos)
                or conteos != originales):
            raise ValueError(f"{clave}. Actualizá el paso 6 con los mismos ciclos de entrada.")
        filas, simples, pares = _examinar_pares(detalle, originales, periodo, evidencia)
        escenarios = {"individual": ({}, originales)}
        referencia = detalle["superposicion_A_6_2_4_3"]
        if referencia is not None:
            plan = [(p["origen_minimo"], p["origen_maximo"])
                    for p in referencia["auditoria_superposicion"] if p["aplicada"]]
            escenarios["paso6"] = (_repartir_plan(plan, originales), originales)
            escenarios["plan_periodo"] = (_repartir_plan(plan, periodo), periodo)
        escenarios["max_periodo"] = (_maximizar(filas, periodo), periodo)
        escenarios["max_total"] = (_maximizar(filas, originales), originales)
        if evidencia:
            escenarios["documentado"] = ({par: n for par, (n, _) in evidencia.items()}, periodo)
        control = {
            "indicacion": clave, "combinaciones": len(filas), "aumentan": len(pares),
            "pares_documentados": len(evidencia), "U_documentado": np.nan,
        }
        for escenario, (reparto, disponibles) in escenarios.items():
            u, desglose = _evaluar_reparto(reparto, disponibles, originales, simples, pares)
            n_pares = sum(reparto.values())
            n_evaluados = sum(f["n_i"] for f in desglose)
            if n_evaluados + n_pares != sum(originales.values()):
                raise ArithmeticError(f"Balance de ciclos incorrecto en {clave} / {escenario}.")
            if escenario == "paso6":
                previo = resultado["resumen"][0]["U_acumulado"]
                if previo is None or not isclose(u, previo, rel_tol=1e-10, abs_tol=1e-12):
                    raise ValueError(f"{clave}. Revisá el resultado de referencia del paso 6.")
            control[f"U_{escenario}"] = u
            control[f"n_pares_{escenario}"] = n_pares
            control[f"n_evaluados_{escenario}"] = int(n_evaluados)
            for par, n in reparto.items():
                asignaciones.append({
                    "indicacion": clave, "escenario": escenario, "n_i": n,
                    **filas[par], "delta_U": n * filas[par]["delta_U_por_par"],
                })
            aportes.extend(dict(indicacion=clave, escenario=escenario, **f) for f in desglose)
        resumen.append(control)
        combinaciones.extend(dict(indicacion=clave, **f) for f in filas.values())
    return {
        "resumen": pd.DataFrame(resumen),
        "pares": pd.DataFrame(combinaciones),
        "asignaciones": pd.DataFrame(asignaciones),
        "aportes": pd.DataFrame(aportes),
    }
