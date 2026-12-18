"""Ejecuta A.6.2 con los cuatro Excel de entrada y guarda JSON/CSV."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from evaluacion_tubos.datos_referencia import service_conditions
from evaluacion_tubos.ejecucion_fatiga_A6_2 import (
    cargar_tablas_A_6_2,
    ejecutar_A_6_2_desde_tablas,
)


def _json_default(valor):
    """Convierte escalares/arreglos de NumPy sin perder precisión útil."""
    if hasattr(valor, "item"):
        return valor.item()
    if hasattr(valor, "tolist"):
        return valor.tolist()
    raise TypeError(
        f"El objeto de tipo {type(valor).__name__} no es serializable."
    )


def crear_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Evaluación de iniciación de fisura por fatiga A.6.2 para "
            "las indicaciones incluidas en Root radius."
        )
    )
    parser.add_argument("--isi", required=True, type=Path)
    parser.add_argument("--root-radius", required=True, type=Path)
    parser.add_argument("--sigma-res", required=True, type=Path)
    parser.add_argument("--cycles", required=True, type=Path)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("salidas"),
    )
    grupo_superposicion = parser.add_mutually_exclusive_group()
    grupo_superposicion.add_argument(
        "--superposition-checked",
        action="store_true",
        help=(
            "Declara que la superposición de ciclos de A.6.2.4.3 fue "
            "revisada externamente."
        ),
    )
    grupo_superposicion.add_argument(
        "--proposed-superposition",
        action="store_true",
        help=(
            "Genera y evalúa el plan conservador completo propuesto para "
            "A.6.2.4.3: Warmup/Reactor Trip y F/M/Loss of Class IV."
        ),
    )
    parser.add_argument(
        "--allow-upper-extrapolation",
        action="store_true",
        help=(
            "Permite extrapolar la curva D.4 por encima de su límite "
            "superior. No se activa por defecto."
        ),
    )
    return parser


def main() -> None:
    args = crear_parser().parse_args()
    tablas = cargar_tablas_A_6_2(
        ruta_inspeccion=args.isi,
        ruta_radios_raiz=args.root_radius,
        ruta_tensiones_residuales=args.sigma_res,
        ruta_ciclos=args.cycles,
    )
    resultado = ejecutar_A_6_2_desde_tablas(
        df=tablas["df"],
        df_root_radius=tablas["df_root_radius"],
        sigma_res=tablas["sigma_res"],
        df_cycles=tablas["df_cycles"],
        service_conditions=service_conditions,
        superposicion_ciclos_evaluada=args.superposition_checked,
        usar_plan_superposicion_propuesto=args.proposed_superposition,
        permitir_extrapolacion_superior=args.allow_upper_extrapolation,
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    ruta_json = args.output_dir / "resultados_A6_2.json"
    ruta_csv = args.output_dir / "resumen_A6_2.csv"
    ruta_json.write_text(
        json.dumps(
            resultado,
            indent=2,
            ensure_ascii=False,
            default=_json_default,
        )
        + "\n",
        encoding="utf-8",
    )
    pd.DataFrame(resultado["resumen"]).to_csv(ruta_csv, index=False)

    evaluados = sum(
        fila["estado"].startswith("evaluado")
        for fila in resultado["resumen"]
    )
    cumplen_uso_individual = sum(
        fila["cumple_uso_individual"] is True
        for fila in resultado["resumen"]
    )
    cumplen_conclusion = sum(
        fila["cumple_A_6_2"] is True for fila in resultado["resumen"]
    )
    print(f"Indicaciones incluidas: {len(resultado['resumen'])}")
    print(f"Evaluaciones completas: {evaluados}")
    print(f"U individual <= 1: {cumplen_uso_individual}")
    print(f"Conclusiones A.6.2 emitidas: {cumplen_conclusion}")
    if args.proposed_superposition:
        print(
            "Superposiciones propuestas: Warmup mínimo + Reactor Trip "
            "máximo; F/M mínimo + Loss of Class IV máximo."
        )
        print(
            "La conclusión queda condicionada a justificar la coincidencia "
            "temporal con el historial o el Stress Report."
        )
    elif not args.superposition_checked:
        print(
            "Pendiente: confirmar la superposición de ciclos de A.6.2.4.3."
        )
    print(f"JSON: {ruta_json.resolve()}")
    print(f"CSV: {ruta_csv.resolve()}")


if __name__ == "__main__":
    main()
