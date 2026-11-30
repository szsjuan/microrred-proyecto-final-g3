"""
Ejecuta NSGA-II sobre el modelo de microrred (Proyecto Final — Grupo 3).

Uso:
    python optimizar.py --caso industrial --pob 100 --gen_max 1500
    python optimizar.py --caso residencial --pob 50 --gen_max 1500
    python optimizar.py --caso comercial --modo representativo --pob 100
"""
import argparse
import json
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pymoo.algorithms.moo.nsga2 import NSGA2

from microrred.analisis_hv import analizar
from microrred.datos import construir_serie
from microrred.modelo import (CruceMixto, Microrred, MutacionMixta, Muestreo,
                              ReparacionBSS, trayectoria_soc)
from microrred.parametros import CARPETA_ENTRADAS, cargar_parametros


def leer_argumentos():
    ap = argparse.ArgumentParser()
    ap.add_argument("--caso", required=True, choices=["industrial", "residencial", "comercial"],
                    help="Microrred a optimizar (lee desde entradas/<caso>/)")
    ap.add_argument("--modo", choices=["representativo", "anual"])
    ap.add_argument("--venta", choices=["si", "no"])
    for k in ["pob", "gen_max", "hv_cada", "ventana_aplanamiento", "semilla_nsga"]:
        ap.add_argument(f"--{k}", type=int)
    for k in ["umbral_aplanamiento", "sbx_eta", "sbx_prob", "pm_eta", "pm_prob_cap",
              "pm_prob_var", "bf_prob_var", "presupuesto"]:
        ap.add_argument(f"--{k}", type=float)
    a = vars(ap.parse_args())
    caso = a.pop("caso")
    carpeta_entradas = CARPETA_ENTRADAS / caso
    p = cargar_parametros(carpeta_entradas / "parametros.csv")
    p["caso"] = caso
    for k, v in a.items():
        if v is None:
            continue
        p[k] = (v == "si") if k == "venta" else v
    return p, carpeta_entradas


def frente_factible(pop):
    CV = pop.get("CV").ravel()
    rank = pop.get("rank")
    return (CV <= 0) & (rank == 0)


def optimizar(p, carpeta_entradas, carpeta_salida=None, verbose=True):
    serie = construir_serie(p, carpeta_entradas)
    prob = Microrred(serie, p)
    alg = NSGA2(
        pop_size=p["pob"],
        sampling=Muestreo(),
        crossover=CruceMixto(p["sbx_eta"], p["sbx_prob"]),
        mutation=MutacionMixta(p["pm_eta"], p["pm_prob_var"], p["bf_prob_var"], p["pm_prob_cap"]),
        repair=ReparacionBSS(),
        eliminate_duplicates=False,
    )
    alg.setup(prob, seed=p["semilla_nsga"], verbose=False)

    capturas, hist, t0 = [], [], time.time()
    while alg.n_gen is None or alg.n_gen < p["gen_max"]:
        alg.next()
        pop = alg.pop
        CV = pop.get("CV").ravel()
        hist.append(dict(gen=alg.n_gen, n_factibles=int((CV <= 0).sum()), cv_min=float(CV.min())))
        if alg.n_gen % p["hv_cada"] == 0 or alg.n_gen == p["gen_max"]:
            m = frente_factible(pop)
            X = pop.get("X")[m]
            r = prob.simular(X) if len(X) else dict(C_inv=[], C_om=[])
            capturas.append(dict(gen=alg.n_gen, F=pop.get("F")[m], C_inv=r["C_inv"], C_om=r["C_om"]))
        if verbose and (alg.n_gen % 100 == 0 or alg.n_gen == 1):
            print(f"[{p['caso']}] gen {alg.n_gen:5d} | factibles {hist[-1]['n_factibles']:4d} "
                  f"| CV min {hist[-1]['cv_min']:.2e} | {time.time()-t0:7.1f} s")

    pop = alg.pop
    m = frente_factible(pop)
    X = pop.get("X")[m]
    r = prob.simular(X) if len(X) else None
    tabla_hv, aplan = analizar(capturas, p) if r is not None else (None, None)
    res = dict(prob=prob, serie=serie, X=X, r=r, hist=pd.DataFrame(hist), tabla_hv=tabla_hv,
               aplanamiento=aplan, tiempo=time.time() - t0)
    if carpeta_salida is not None:
        guardar(res, p, Path(carpeta_salida))
    return res


def guardar(res, p, carpeta):
    carpeta.mkdir(parents=True, exist_ok=True)
    prob, serie, X, r, hist = res["prob"], res["serie"], res["X"], res["r"], res["hist"]
    hist.to_csv(carpeta / "historial_factibilidad.csv", index=False)
    tabla, aplan = res["tabla_hv"], res["aplanamiento"]
    resumen = dict(caso=p["caso"], modo=p["modo"], venta=p["venta"], pob=p["pob"],
                   semilla=p["semilla_nsga"], generaciones=int(hist.gen.max()),
                   evaluaciones=int(p["pob"] * (hist.gen.max() + 1)),
                   tiempo_s=round(res["tiempo"], 1), soluciones_pareto=int(len(X)))
    if tabla is not None:
        tabla.to_csv(carpeta / "experimento_generaciones.csv", index=False)
        aplan.to_csv(carpeta / "analisis_aplanamiento_hv.csv", index=False)
        a = aplan.iloc[0]
        resumen.update(hv_norm_01_final=float(tabla.hypervolume_norm_01.iloc[-1]),
                       ventana=f"{int(a.start_gen)}-{int(a.end_gen)}",
                       hv_crec=float(a.delta_hv_percent) / 100,
                       max_delta_hv_percent_ventana=float(a.max_delta_hv_percent),
                       hv_aplanado=bool(a.hv_aplanado))
        fig, ax = plt.subplots(figsize=(6.5, 3.8))
        ax.plot(tabla.n_gen, tabla.hypervolume_norm_01, marker="o", ms=2.5, lw=1.2)
        ax.axvspan(a.start_gen, a.end_gen, color="tab:green", alpha=.08, label="ventana de aplanamiento")
        ax.set_title(f"HV — {p['caso'].capitalize()} (pob={p['pob']}, G={p['gen_max']})")
        ax.set_xlabel("Generación"); ax.set_ylabel("HV normalizado (HV / 1.21)")
        ax.set_ylim(0, 1.02); ax.grid(alpha=.3); ax.legend(loc="lower right", fontsize=8)
        fig.tight_layout(); fig.savefig(carpeta / "hv.png", dpi=150); plt.close(fig)
    (carpeta / "resumen.json").write_text(json.dumps(resumen, indent=2, ensure_ascii=False))

    if r is None:
        print("Sin soluciones factibles."); return
    orden = np.argsort(r["f2"])
    df = pd.DataFrame(dict(Cap_PV_kW=r["Cap_PV"], Cap_WT_kW=r["Cap_WT"], Cap_BSS_kWh=r["Cap_BSS"],
                           C_inv_COP=r["C_inv"], C_om_COP=r["C_om"], f1_COP=r["f1"],
                           f2_kgCO2e=r["f2"], f2_tCO2e=r["f2"] / 1000.0)).iloc[orden]
    df.to_csv(carpeta / "frente_pareto.csv", index=False)

    # Selección rodilla: solución más cercana al punto ideal (0, 0) en [min f1, min f2]
    F_pareto = np.column_stack([r["f1"], r["f2"]])
    Fn = (F_pareto - F_pareto.min(0)) / np.maximum(F_pareto.max(0) - F_pareto.min(0), 1e-12)
    k = int(np.argmin(np.linalg.norm(Fn, axis=1)))

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.scatter(df.f2_tCO2e, df.f1_COP / 1e6, s=18, label="Frente de Pareto")
    ax.scatter(r["f2"][k] / 1000.0, r["f1"][k] / 1e6, s=70, color="tab:red", marker="*",
               zorder=5, label="Solución rodilla")
    ax.set_title(f"Frente de Pareto — {p['caso'].capitalize()}")
    ax.set_xlabel("f2: emisiones anuales [t CO2e/año]"); ax.set_ylabel("f1: costo total [M COP]")
    ax.grid(alpha=.3); ax.legend(fontsize=8); fig.tight_layout()
    fig.savefig(carpeta / "frente_pareto.png", dpi=150); plt.close(fig)

    E = trayectoria_soc(prob, X[k])
    desp = pd.DataFrame(dict(fecha=serie.fecha, A=serie.A, D_C=serie.D_C, D_NC=serie.D_NC,
                             C_EG=serie.C_EG, EF_EG=serie.EF_EG,
                             x_NC=X[k, prob.ix.xnc], P_PV=r["P_PV"][k], P_WT=r["P_WT"][k],
                             P_ch=r["P_ch"][k], P_dis=r["P_dis"][k], P_EG=r["P_EG"][k],
                             E_t_kgCO2e=r["E_t"][k], E_BSS=E))
    desp.to_csv(carpeta / "despacho_rodilla.csv", index=False)

    n = min(len(desp), 72)
    d = desp.iloc[:n]
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(10, 7.5), sharex=True,
                                     gridspec_kw={"height_ratios": [2.2, 1.3, 1.0]})
    h = np.arange(n)
    a1.plot(h, d.P_PV, label="PV"); a1.plot(h, d.P_WT, label="WT"); a1.plot(h, d.P_EG, label="Red")
    a1.plot(h, d.P_dis - d.P_ch, label="BSS (+desc / −carga)")
    a1.plot(h, d.D_C + d.D_NC * d.x_NC, "k--", label="Demanda atendida")
    a1.fill_between(h, a1.get_ylim()[0], a1.get_ylim()[1], where=d.A == 0, color="r", alpha=.12, label="Falla")
    a1.set_ylabel("kW"); a1.legend(ncol=3, fontsize=8); a1.grid(alpha=.3)
    a2.plot(h, d.E_BSS, color="tab:blue"); a2.set_ylabel("E_BSS [kWh]"); a2.grid(alpha=.3)
    a3.step(h, d.C_EG, where="post", color="tab:purple", label="Tarifa C_EG [COP/kWh]")
    a3.set_ylabel("COP/kWh", color="tab:purple"); a3.set_xlabel("Hora"); a3.grid(alpha=.3)
    a3b = a3.twinx()
    a3b.step(h, d.EF_EG, where="post", color="tab:gray", ls="--", label="EF_EG [kg CO2e/kWh]")
    a3b.set_ylabel("kg CO2e/kWh", color="tab:gray")
    fig.suptitle(f"{p['caso'].capitalize()} — Rodilla: PV {r['Cap_PV'][k]:.0f} kW, "
                 f"WT {r['Cap_WT'][k]:.0f} kW, BSS {r['Cap_BSS'][k]:.0f} kWh | "
                 f"f1={r['f1'][k]/1e6:.1f} M COP, f2={r['f2'][k]/1e3:.1f} t CO2e/año")
    fig.tight_layout(); fig.savefig(carpeta / "despacho_rodilla.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    p, carpeta_entradas = leer_argumentos()
    nombre = f"{p['modo']}_pob{p['pob']}_g{p['gen_max']}"
    carpeta_salida = Path("resultados") / p["caso"] / nombre
    res = optimizar(p, carpeta_entradas, carpeta_salida)
    print(f"Fin [{p['caso']}]: {len(res['X'])} soluciones de Pareto | {res['tiempo']:.1f} s")
    if res["aplanamiento"] is not None:
        print(res["aplanamiento"].drop(columns="criterio").T.to_string(header=False))