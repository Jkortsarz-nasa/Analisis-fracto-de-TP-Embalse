"""Parámetros generales de una corrida de evaluación."""

from dataclasses import dataclass


@dataclass(frozen=True)
class ParametrosEvaluacion:
    """Valores que antes estaban dispersos al inicio del notebook."""

    espesor_minimo_diseno_mm: float = 4.29
    diametro_interno_minimo_diseno_mm: float = 103.38
    efph_diseno: float = 232_000.0
    horas_por_efph: float = 1.08
    corrosion_total_mm: float = 0.008 * 25.4
    deformacion_creep_tubo: float = 0.011 / 0.165
    deformacion_creep_radio: float = 0.042
    ovalidad_mm: float = 0.005 * 25.4


# Los ejecutores de 2012 usan ambos nombres para la misma configuración.
ParametrosEvaluacion2012 = ParametrosEvaluacion


@dataclass(frozen=True)
class ParametrosEvaluacion2024(ParametrosEvaluacion):
    """Parámetros de la corrida de la ISI 2024."""

    efph_diseno: float = 210_000.0
    horas_por_efph: float = 1.03
    corrosion_total_mm: float = 0.0082 * 25.4
    deformacion_creep_tubo: float = 0.38 / 4.29
    deformacion_creep_radio: float = 0.051
    ovalidad_mm: float = 0.0


PARAMETROS_ISI2024 = ParametrosEvaluacion2024()