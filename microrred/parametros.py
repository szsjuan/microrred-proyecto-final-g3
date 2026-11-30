"""
Lectura de los parámetros de entrada desde entradas/<caso>/parametros.csv.
"""
from pathlib import Path

import pandas as pd

CARPETA_ENTRADAS = Path(__file__).resolve().parent.parent / "entradas"
ENTEROS = {"pob", "semilla_nsga", "gen_max", "hv_cada", "ventana_aplanamiento"}
TEXTO = {"modo"}


def cargar_parametros(ruta):
    df = pd.read_csv(ruta, dtype=str, keep_default_na=False)
    p = {}
    for _, fila in df.iterrows():
        k, v = fila["parametro"].strip(), fila["valor"].strip()
        if k == "venta":
            p[k] = v.lower() in ("si", "sí", "true", "1")
        elif k in TEXTO:
            p[k] = v
        elif v == "":
            p[k] = None
        elif k in ENTEROS:
            p[k] = int(float(v))
        else:
            p[k] = float(v)
    p["hv_ref"] = (p.pop("hv_ref_f1"), p.pop("hv_ref_f2"))
    return p