"""Genera docs/index.html a partir de la plantilla y los resultados guardados."""
import json
from pathlib import Path
import pandas as pd

raiz = Path(__file__).resolve().parent.parent
datos = {}
for k in ["representativo_con_venta", "representativo_sin_venta"]:
    d = raiz / "resultados" / k
    f = pd.read_csv(d / "frente_pareto.csv")
    h = pd.read_csv(d / "experimento_generaciones.csv")
    datos[k] = dict(resumen=json.loads((d / "resumen.json").read_text()),
                    frente=f[["Cap_PV_kW", "Cap_WT_kW", "Cap_BSS_kWh", "f1_COP", "f2_kW"]].round(2).values.tolist(),
                    hv=h[["n_gen", "hypervolume_norm_01"]].round(5).values.tolist())
nota = (raiz / "docs" / "nota_anual.txt")
nota = nota.read_text().strip() if nota.exists() else ""
html = (raiz / "docs" / "plantilla.html").read_text()
html = html.replace("__DATOS__", json.dumps(datos)).replace("<p>__NOTA_ANUAL__</p>", f"<p>{nota}</p>" if nota else "")
(raiz / "docs" / "index.html").write_text(html)
print("docs/index.html", len(html) // 1024, "KB")
