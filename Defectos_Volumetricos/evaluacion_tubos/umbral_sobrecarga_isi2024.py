"""Paso 7. Umbrales de Nivel A y de sobrecarga de regiones hidruradas, ISI 2024.

Alcance: componentes axiales de debris fretting, condición non-ratcheting,
radio de 15 µm y geometría de fin de evaluación. Se usa CSA N285.8-15.
El 18-31100-ASD-016 Rev. 0 cita la edición 2023. La Tabla 15 sirve para
el contraste en el cuaderno. Los límites de predicción se calculan aquí.

Referencias del informe de 2024, páginas impresas:
  §§4.1–4.5, pp. 11–12. Material, K_IH y criterio de sobrecarga.
  Tabla 6, p. 30, y §5.9.3. Umbral base de Nivel A y factor de no ratcheting.
  §§5.4–5.7 y Tablas 10 a 12, pp. 34–36. Hidrógeno y transitorios.
  §§5.9.1, 5.9.3 y 5.9.4, pp. 18–19. Geometría y estado de hidruros.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from . import dhc_iniciacion_A6_3 as a63
from . import iniciacion_hidruros_D5 as d5
from .dhc import calcular_KIH
from .presiones_locales_por_indicacion import leer_perfiles, presion_perfil
from .propiedades_materiales import sigma_y_transverse_lb
from .tensiones_axiales import sigma_a_p
from .tensiones_punta_isi2024 import LONGITUD_PERFIL_M, _estado_elastico_falla_axial, _pico

# CSA N285.8-15, Tabla D.5 y D.2-2. Para TSSD el módulo A.6.3 usa D.2-1.
NU = 0.40
C_P_PPM = 4.11e4
Q_P_J_MOL = 28_000.0


def _leer_transitorios(datos):
    """ASD-016, Tablas 11 y 12. Tiempo en minutos desde el inicio de cada tabla."""
    tabla = pd.read_csv(datos / "ASD016_tablas_11_12.csv")
    columnas = ["t_min", "T_entrada_C", "T_salida_C", "P_entrada_MPa", "P_salida_MPa"]
    if len(tabla) != 19 or tabla["tabla"].value_counts().to_dict() != {11: 13, 12: 6}:
        raise ValueError("Se requieren las 13 filas de la Tabla 11 y las 6 de la Tabla 12.")
    tramos = {}
    for numero, grupo in tabla.groupby("tabla"):
        valores = grupo[columnas].to_numpy(dtype=float)
        if not np.isfinite(valores).all() or (valores[:, 3:] <= 0).any():
            raise ValueError(f"Tabla {numero}. Revisá las temperaturas, presiones y tiempos.")
        if valores[0, 0] != 0 or np.any(np.diff(valores[:, 0]) <= 0):
            raise ValueError(f"Tabla {numero}. Los tiempos deben crecer desde cero.")
        tramos[numero] = valores.T
    return tramos


def _tensiones(ciclo, presion, residual):
    """A.6-14, A.6-18 y A.6-19. Misma geometría, Fp y Fm que en el paso 6."""
    nominal, ki = _estado_elastico_falla_axial(ciclo, presion, residual)
    pico = _pico(nominal, ki, ciclo["rho_mm"])
    axial = sigma_a_p(presion, ciclo["r_final_mm"], ciclo["w_final_mm"])
    remota = a63.calcular_sigma_hyd1_A_6_18(
        sigma_h_MPa=nominal, sigma_a_MPa=axial, en_region_rolled_joint=False
    )["sigma_hyd1_MPa"]
    punta = a63.calcular_sigma_hyd2_A_6_19(sigma_p_MPa=pico, nu=NU)["sigma_hyd2_MPa"]
    return nominal, pico, remota, punta


def _evento(tabla, x_m, ciclo, residual, heq, *, enfriamiento):
    """Primer cruce de T con Tp o Td, interpolando dentro de cada tramo original."""
    tiempos, t_in, t_out, p_in, p_out = tabla
    peso = x_m / LONGITUD_PERFIL_M
    temperaturas = (1 - peso) * t_in + peso * t_out
    presiones = (1 - peso) * p_in + peso * p_out
    # Las Tablas 11 y 12 se toman en MPa(a) según la hipótesis del escenario.
    # En la Tabla 11 la presión cae o se mantiene. La máxima durante
    # precipitación se alcanza al inicio del primer intervalo con hidruro.
    if enfriamiento and np.any(np.diff(presiones) > 1e-10):
        raise ValueError("Revisá la máxima presión durante precipitación en la Tabla 11.")

    def estado(t_min):
        temp = np.interp(t_min, tiempos, temperaturas)
        presion = np.interp(t_min, tiempos, presiones)
        sn, sp, s1, s2 = _tensiones(ciclo, presion, residual)
        args = dict(H_eq_ppm=heq, T_C=temp, sigma_hyd1_MPa=s1, sigma_hyd2_MPa=s2)
        if enfriamiento:
            control = a63.evaluar_precipitacion_cooldown_A_6_3_3_3_2(
                **args, T_max_C=temperaturas.max(), C_p_ppm=C_P_PPM, Q_p_J_mol=Q_P_J_MOL
            )
            diferencia = temp - control["T_p"]["T_p_C"]
            solubilidad = control["TSSP"]["TSSP_ppm"]
        else:
            control = a63.evaluar_disolucion_heatup_A_6_3_3_4_2(**args)
            diferencia = control["T_d"]["T_d_C"] - temp
            solubilidad = control["TSSD"]["TSSD_ppm"]
        return diferencia, control["H_tip"]["H_tip_ppm"], solubilidad, temp, presion, sn, sp

    def balance(t_min):
        return estado(t_min)[0]

    nombre = "precipitación" if enfriamiento else "disolución"
    if balance(tiempos[0]) <= 0:
        raise ValueError(f"La condición de {nombre} ya está presente al inicio de la tabla.")
    # Bajo respuesta elástica lineal el balance es afín dentro de cada tramo.
    for inicio, fin in zip(tiempos[:-1], tiempos[1:]):
        if balance(fin) <= 0:
            tiempo = brentq(balance, inicio, fin)
            _, punta, solubilidad, temp, presion, sn, sp = estado(tiempo)
            # Verificación por concentración, A.6-23 y A.6-24 o A.6-20 y A.6-26.
            if not np.isclose(punta, solubilidad, rtol=1e-9, atol=1e-10):
                raise ValueError(f"El balance de {nombre} en la punta no cierra.")
            return tiempo, temp, presion, sn, sp
    raise ValueError(f"Sin cruce de {nombre} dentro de la historia suministrada.")


def _umbral_nivel_a(ciclo, heq, pico_en_pp):
    """CSA N285.8-15, D.5.3.1 y A.6.3.1.3(b). Control elástico en p_p."""
    tabla = d5.calcular_sigma_th_tabla_D8_D_5_3_1(
        rho_um=1000 * ciclo["rho_mm"],
        a_mm=ciclo["profundidad_falla_mm"],
        tipo_falla="debris_fretting",
        no_ratcheting=True,
        H_eq_ppm=heq,
        comportamiento="elastico",
        direccion_falla="axial",
    )
    # A.6-29 aplica F_NR a la base de D.8. El campo sigma_th_MPa de la
    # tabla ya incluye el factor, por lo que se pasa la base sin corregir.
    control = a63.evaluar_criterio_tension_umbral_A_6_28_A_6_29(
        sigma_p_MPa=pico_en_pp,
        sigma_th_MPa=tabla["sigma_th_ratcheting_MPa"],
        hydride_ratcheting=False,
        F_NR_el=tabla["F_NR"],
    )
    return {
        "a_mm": tabla["a_mm"],
        "rho_mm": tabla["rho_mm"],
        "base_D8_MPa": tabla["sigma_th_ratcheting_MPa"],
        "F_NR_A": tabla["F_NR"],
        "umbral_A_calculado_MPa": control["umbral_aplicable_MPa"],
        "margen_A_en_pp_MPa": control["margen_MPa"],
        "cumple_A_6_29_en_pp": control["cumple_prevencion_iniciacion_DHC"],
    }


def _umbral_dhc(ciclo, heq, temperatura, comportamiento):
    """σth para D.5-14. D.5.3.2 y Tabla D.9, con F_NR determinista una vez."""
    rho_um = 1000 * ciclo["rho_mm"]
    a = ciclo["profundidad_falla_mm"]
    pc = d5.obtener_pc_D_5_1()["pc_MPa"]
    # ASD-016 §4.1. Dirección transversal para la componente axial.
    sy = sigma_y_transverse_lb(temperatura)
    limites = d5.validar_limites_D_5_3_2_3(
        a_mm=a, rho_um=rho_um, pc_MPa=pc, sigma_y_MPa=sy,
        condicion_no_ratcheting=True, H_eq_ppm=heq,
    )
    if not limites["cumple_limites_D_5_3_2_3"] or not 20 <= temperatura <= 280:
        raise ValueError("Revisá aplicabilidad de D.5.3.2.3 y K_IH radial-axial (Tabla D.1).")
    parametros = dict(
        a_mm=a, w_mm=ciclo["w_final_mm"], rho_um=rho_um,
        K_IH_MPa_sqrt_m=calcular_KIH(direccion="axial"), pc_MPa=pc,
    )
    tipo = "debris_fretting"
    if comportamiento == "elastico":
        base = d5.calcular_sigma_th_D_5_2(
            **parametros, parametros=d5.obtener_parametros_tabla_D_9(tipo, "elastico")
        )
    elif comportamiento == "elastoplastico":
        base = d5.evaluar_sigma_th_tabla_D9_D_5_3_2_1(
            **parametros, tipo_falla=tipo, sigma_y_MPa=sy, nu=NU
        )
    else:
        raise ValueError("Usá 'elastico' o 'elastoplastico' para D.5.3.2.1.")
    rama = base.get("comportamiento_usado", "elastico")
    factor = d5.obtener_F_NR_tabla_6(
        rho_um=rho_um, H_eq_ppm=heq, comportamiento=rama, direccion_falla="axial"
    )
    if not factor["cumple_condiciones_tabla_6"]:
        raise ValueError("Revisá las condiciones del factor de no ratcheting de la Tabla 6.")
    ajuste = d5.calcular_sigma_th_no_ratcheting_D_5_3_2_2(
        base["sigma_th_MPa"], factor["F_NR"]
    )
    return {
        "rama_D5_3": rama, "sigma_y_MPa": sy, "K_IH_MPa_sqrt_m": parametros["K_IH_MPa_sqrt_m"],
        "sigma_th_base_MPa": base["sigma_th_MPa"], "F_NR": factor["F_NR"],
        "sigma_th_D5_14_MPa": ajuste["sigma_th_no_ratcheting_MPa"],
    }


def _umbrales_sobrecarga(kt, sigma_hf, sigma_n_prec, indice, rho_um, n_hf, sigma_th, cl):
    """Media D.5-14 y dos pares de límites con un mismo CL bilateral."""
    limites = d5.validar_limites_D_5_4(
        kt, sigma_n_prec, rho_um=rho_um, I_LR=indice
    )
    reduccion = limites["condiciones_D_5_4_4"]
    # D.5-14 usa β6 de D.5-16 como parámetro del modelo para [NR]=1.
    # β4=0 elimina el efecto de N_HF en la versión de 2015.
    completo = d5.evaluar_sigma_ocr_multivariable_D_5_4_3(
        sigma_hf_MPa=sigma_hf, k_t=kt, I_LR=reduccion["I_LR_efectivo"],
        no_ratcheting=True, N_HF=n_hf, sigma_th_MPa=sigma_th, CL=cl,
    )
    media = completo["sigma_ocr_M_MPa"]
    ingenieria = d5.calcular_limites_sigma_ocr_D_5_18_D_5_20(media, CL=cl)
    return {
        "CL_bilateral": cl,
        "I_LR": reduccion["I_LR_efectivo"],
        "I_LR_sin_recorte": indice,
        "N_HF": n_hf,
        "F_beta": completo["media"]["F_beta"],
        "sigma_ocr_media_MPa": media,
        "PI_ing": ingenieria["PI_sigma"],
        "PI_multi": completo["PI_o"],
        "inferior_ing_MPa": ingenieria["sigma_ocr_L_MPa"],
        "superior_ing_MPa": ingenieria["sigma_ocr_U_MPa"],
        "inferior_multi_MPa": completo["sigma_ocr_L_MPa"],
        "superior_multi_MPa": completo["sigma_ocr_U_MPa"],
        "garantia_conservadurismo_ing": limites["cumple_limites_mostrados_D_5_4"],
    }


def calcular_umbral_sobrecarga_2024(
    datos, resultados_2024, presiones_2024, h_eq_bulk_ppm, *,
    cl=0.95, comportamiento="elastico", picos_nivel_a=None,
):
    """Calcula los umbrales de Nivel A y sobrecarga por indicación.

    Nivel A siempre usa la Tabla D.8 y el pico elástico en p_p para A.6-29.
    Si se suministran los máximos del paso 6 en picos_nivel_a, también
    devuelve su margen frente al umbral de Nivel A. Tanto los picos (MPa)
    como H_eq (ppm) se indexan por clave UT. El argumento comportamiento
    selecciona la rama de D.5.3.2 que alimenta el cálculo de sobrecarga.

    Presión normal: B-1 de DS-001. Transitorios: Tablas 11 y 12 de ASD-016.
    Se usan las posiciones, geometrías y factores de los pasos 4 a 6.
    CL es bilateral y se usa como hipótesis de comparación. La función
    estima los umbrales sin tomar como entradas los valores de la Tabla 15.
    """
    if not np.isfinite(cl) or not 0 < cl < 1:
        raise ValueError("El nivel de confianza bilateral debe estar entre 0 y 1.")
    datos = Path(datos)
    perfiles = leer_perfiles(datos)
    tablas = _leer_transitorios(datos)
    posiciones = presiones_2024[["indicacion", "x_m"]].drop_duplicates()
    posiciones = posiciones.set_index("indicacion", verify_integrity=True)["x_m"]
    hidrogeno = pd.Series(h_eq_bulk_ppm, dtype=float)
    if not hidrogeno.index.is_unique or not resultados_2024:
        raise ValueError("Se necesita un valor de H_eq por indicación.")
    if set(resultados_2024) != set(hidrogeno.index) or set(posiciones.index) != set(resultados_2024):
        raise ValueError("Revisá la correspondencia entre las indicaciones, las posiciones y H_eq.")

    filas = []
    for clave, resultado in resultados_2024.items():
        (caso,) = resultado["resultados_por_indicacion"]
        heq = float(hidrogeno.loc[clave])
        x = float(posiciones.loc[clave])
        if not np.isfinite(heq) or not 0 < heq <= 40 or not 0 <= x <= LONGITUD_PERFIL_M:
            raise ValueError(f"{clave}. Revisá H_eq y la distancia desde la entrada.")
        if caso["clave_indicacion"] != clave or caso["orientacion_falla"] != "axial":
            raise ValueError(f"{clave}. Se requiere una única componente axial coincidente.")
        ciclos = caso["ciclos_individuales"]
        ciclo = ciclos[0]
        residual = caso["sigma_res_MPa"]
        rho = caso["rho_original_mm"]
        if residual != 0 or not np.isclose(rho, 0.015, rtol=0, atol=1e-12):
            raise ValueError(f"{clave}. El escenario del ASD-016 requiere residual nula y ρ de 15 µm.")
        if not np.isclose(ciclo["rho_mm"], rho, rtol=0, atol=1e-12):
            raise ValueError(f"{clave}. Revisá el radio que recibió el cálculo de KI.")
        if ciclo["metodo_S"] != "delta_K" or not {"Fp", "Fm"}.issubset(ciclo):
            raise ValueError(f"{clave}. Revisá la evaluación axial de los pasos 3 y 5.")

        # ASD-016 §5.9.3 y Tabla 10. Control de la hipótesis non-ratcheting
        # en ZPH, a 260 °C y con las presiones de la meseta de la Tabla 11.
        _, t_in, t_out, p_in, p_out = tablas[11]
        meseta = (t_in == 260) & (t_out == 260)
        if not meseta.any():
            raise ValueError("Falta la meseta ZPH de 260 °C de la Tabla 11.")
        u = x / LONGITUD_PERFIL_M
        p_zph = ((1 - u) * p_in[meseta] + u * p_out[meseta]).max()
        _, _, s1, s2 = _tensiones(ciclo, p_zph, residual)
        h_zph = a63.calcular_H_th_A_6_21(
            T_op_C=260, sigma_hyd1_MPa=s1, sigma_hyd2_MPa=s2
        )["H_th_ppm"]
        if heq > h_zph:
            raise ValueError(f"{clave}. H_eq excede el umbral ZPH de este escenario.")

        t_prec, tp, pp, sn, hf = _evento(tablas[11], x, ciclo, residual, heq, enfriamiento=True)
        t_dis, td, pd_dis, _, pico_dis = _evento(tablas[12], x, ciclo, residual, heq, enfriamiento=False)
        ruta = a63.seleccionar_ruta_precipitacion_cooldown_A_6_3_1_3(
            hydride_ratcheting=False, p_p_MPa=pp, p_d_MPa=pd_dis
        )

        # A.6-14 se usa como modelo elástico lineal. El cociente es un kt
        # equivalente para D.5-14. D.5-17 requiere tensiones por presión.
        p_normal = presion_perfil("B-1", x, perfiles)
        sn_normal, _ = _estado_elastico_falla_axial(ciclo, p_normal, residual)
        kt = hf / sn
        indice = d5.calcular_indice_reduccion_carga_D_5_17(
            sigma_n_prec_app_MPa=sn - residual,
            sigma_n_full_app_MPa=sn_normal - residual,
            sigma_n_res_MPa=residual,
        )["I_LR"]
        nivel_a = _umbral_nivel_a(ciclo, heq, hf)
        dhc = _umbral_dhc(ciclo, heq, tp, comportamiento)
        # El escenario representa N_HF con los W/C anteriores a la superposición.
        (wc,) = [c for c in ciclos if c["nombre"] == "Warmup/Cooldown"]
        limites = _umbrales_sobrecarga(
            kt, hf, sn, indice, 1000 * rho, wc["n_i"], dhc["sigma_th_D5_14_MPa"], cl
        )
        filas.append({
            "indicacion": clave, "x_m": x, "H_eq_bulk_ppm": heq, "H_limite_ZPH_ppm": h_zph,
            "t_prec_min": t_prec, "T_p_C": tp, "p_p_MPa": pp,
            "t_dis_min": t_dis, "T_d_C": td, "p_d_MPa": pd_dis,
            "evaluar_OL_A_en_pd": ruta["requiere_sobrecarga_region_hidrurada_nivel_A"],
            "p_OL_A_MPa": ruta["presion_sobrecarga_MPa"], "pico_en_pd_MPa": pico_dis,
            "p_normal_B1_MPa": p_normal, "sigma_n_full_MPa": sn_normal,
            "sigma_n_prec_MPa": sn, "sigma_hf_MPa": hf, "kt_equivalente": kt,
            **nivel_a, **dhc, **limites,
        })
    resultado = pd.DataFrame(filas).set_index("indicacion")
    if picos_nivel_a is not None:
        picos = pd.Series(picos_nivel_a, dtype=float)
        if not picos.index.is_unique or set(picos.index) != set(resultado.index):
            raise ValueError("Se requiere un único pico de Nivel A por indicación.")
        if not np.isfinite(picos.to_numpy()).all():
            raise ValueError("Revisá los valores de tensión pico de Nivel A.")
        resultado["pico_A_MPa"] = picos
        resultado["margen_A_MPa"] = resultado["umbral_A_calculado_MPa"] - picos
    return resultado
