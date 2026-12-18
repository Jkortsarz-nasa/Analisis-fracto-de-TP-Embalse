"""Carga validada de los archivos Excel utilizados por la evaluación."""

from pathlib import Path

import pandas as pd


ARCHIVOS_REQUERIDOS = {
    "inspeccion": "ISI2012.xlsx",
    "ciclos": "loading_cycles_summary.xlsx",
    "tensiones_residuales": "Sigma_res_save.xlsx",
    "configuracion_canales": "canales_hi_lattice_site.xlsx",
    "hidrogeno_equivalente": "tssd_bulk_hydrogen_data.xlsx",
}


def validar_archivos(directorio: str | Path) -> dict[str, Path]:
    """Resuelve las rutas de entrada y reporta juntas las que falten."""
    base = Path(directorio)
    rutas = {clave: base / nombre for clave, nombre in ARCHIVOS_REQUERIDOS.items()}
    faltantes = [ruta.name for ruta in rutas.values() if not ruta.is_file()]
    if faltantes:
        detalle = "\n - ".join(faltantes)
        raise FileNotFoundError(
            f"Faltan archivos de entrada en {base.resolve()}:\n - {detalle}"
        )
    return rutas


def cargar_entradas(directorio: str | Path) -> dict[str, object]:
    """Carga las cuatro tablas requeridas al iniciar la evaluación."""
    rutas = directorio
    return {
        "rutas": rutas,
        "df": pd.read_excel(rutas["inspeccion"]),
        "df_cycles": pd.read_excel(rutas["ciclos"]),
        "sigma_a_res": pd.read_excel(rutas["tensiones_residuales"]),
        "df_in_out": pd.read_excel(rutas["configuracion_canales"]),
    }
