import os
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11.2,
    "axes.labelsize": 10,
    "legend.fontsize": 8.8,
})

GANADORAS = {
    "comercial": ("Comercial (250 kW, 70% D_C)", "resultados/comercial/anual_pob100_g1500"),
    "industrial": ("Industrial (500 kW, 80% D_C)", "resultados/industrial/anual_pob100_g2000"),
    "residencial": ("Residencial (100 kW, 50% D_C)", "resultados/residencial/anual_pob100_g1500"),
}

SEIS_CORRIDAS = [
    ("comercial",   "anual_pob50_g1500"),
    ("comercial",   "anual_pob100_g1500"),
    ("industrial",  "anual_pob50_g2500"),
    ("industrial",  "anual_pob100_g2000"),
    ("residencial", "anual_pob50_g3500"),
    ("residencial", "anual_pob100_g1500"),
]

# 1. Regenerar despachos de 72 h (14-16 feb 2024) sin recorte de título ni solape de leyenda
for caso, (titulo, carpeta) in GANADORAS.items():
    df = pd.read_csv(os.path.join(carpeta, "despacho_rodilla.csv"))
    fp = pd.read_csv(os.path.join(carpeta, "frente_pareto.csv"))
    df["fecha"] = pd.to_datetime(df["fecha"])

    f1 = fp["f1_COP"].values
    f2 = fp["f2_kgCO2e"].values
    fn1 = (f1 - f1.min()) / (f1.max() - f1.min() + 1e-12)
    fn2 = (f2 - f2.min()) / (f2.max() - f2.min() + 1e-12)
    k = fp.iloc[int(np.argmin(np.sqrt(fn1**2 + fn2**2)))]

    win = df[(df["fecha"] >= "2024-02-14 00:00:00") & (df["fecha"] <= "2024-02-16 23:00:00")].reset_index(drop=True)
    x = np.arange(len(win))
    dem_at = win["D_C"] + win["D_NC"] * win["x_NC"]
    bss_net = win["P_dis"] - win["P_ch"]

    fig, (ax1, ax2, ax3) = plt.subplots(
        3, 1, figsize=(12.5, 7.6), sharex=True,
        gridspec_kw={"height_ratios": [2.2, 1.0, 1.15]}
    )

    fallas_idx = win.index[win["A"] < 0.5].tolist()
    for i, idx in enumerate(fallas_idx):
        for ax in (ax1, ax2, ax3):
            ax.axvspan(
                idx - 0.5, idx + 0.5, color="#ef4444", alpha=0.22,
                label="Falla de red (A = 0, 15-feb 19:00)" if (ax is ax1 and i == 0) else None
            )

    ax1.plot(x, win["P_PV"], color="#2563eb", lw=1.8, label="PV")
    ax1.plot(x, win["P_WT"], color="#f59e0b", lw=1.5, label="WT")
    ax1.plot(x, win["P_EG"], color="#16a34a", lw=1.6, label="Red (+compra / -venta)")
    ax1.plot(x, bss_net, color="#dc2626", lw=1.5, label="BSS (+desc / -carga)")
    ax1.plot(x, dem_at, color="#0f172a", lw=1.7, ls="--", label="Demanda atendida")
    ax1.set_ylabel("Potencia [kW]")
    ax1.set_title(
        f"{caso.capitalize()} (14–16 feb 2024) — Rodilla: PV {k['Cap_PV_kW']:.1f} kW, "
        f"WT {k['Cap_WT_kW']:.1f} kW, BSS {k['Cap_BSS_kWh']:.1f} kWh | "
        f"f1 = {k['f1_COP']/1e6:.1f} M COP, f2 = {k['f2_tCO2e']:.1f} t CO2e/año",
        pad=12
    )
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=3, frameon=True)

    ax2.plot(x, win["E_BSS"], color="#0f4c81", lw=1.8, label="Energía almacenada E_BSS")
    ax2.set_ylabel("E_BSS [kWh]")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="upper right", frameon=True)

    l1 = ax3.step(x, win["C_EG"], where="mid", color="#7c3aed", lw=1.8, label="Tarifa C_EG [COP/kWh]")
    ax3.set_ylabel("Tarifa [COP/kWh]", color="#7c3aed")
    ax3.tick_params(axis="y", labelcolor="#7c3aed")
    ax3.set_ylim(550, 1780)
    ax3.grid(True, alpha=0.3)

    ax3b = ax3.twinx()
    l2 = ax3b.step(x, win["EF_EG"], where="mid", color="#475569", lw=1.6, ls="--", label="Factor EF_EG [kg CO2e/kWh]")
    ax3b.set_ylabel("EF_EG [kg CO2e/kWh]", color="#475569")
    ax3b.tick_params(axis="y", labelcolor="#475569")
    ax3b.set_ylim(0.14, 0.43)

    lines = l1 + l2
    ax3.legend(lines, [l.get_label() for l in lines], loc="upper center", ncol=2, frameon=True)
    ax3.set_xlabel("Hora dentro de la ventana (0 = 14-feb 00:00 | 43 = 15-feb 19:00 falla | 71 = 16-feb 23:00)")
    ax3.set_xticks(np.arange(0, 73, 6))

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out = f"docs/despacho_falla_{caso}.png"
    plt.savefig(out, dpi=200, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)
    print(f"OK -> {out}")

# 2. Extraer menor G* de aplanamiento desde analisis_aplanamiento_hv.csv
print("\n=== ANALISIS_APLANAMIENTO_HV.CSV (6 CORRIDAS) ===")
for idx, (caso, corrida) in enumerate(SEIS_CORRIDAS):
    carpeta = os.path.join("resultados", caso, corrida)
    ap_path = os.path.join(carpeta, "analisis_aplanamiento_hv.csv")
    df_ap = pd.read_csv(ap_path)
    if idx == 0:
        print("Columnas:", df_ap.columns.tolist())

    g_col = [c for c in df_ap.columns if "gen" in c.lower()][0]
    hv_col = [c for c in df_ap.columns if "hv" in c.lower() and "norm" in c.lower()]
    hv_col = hv_col[0] if hv_col else [c for c in df_ap.columns if "hv" in c.lower()][0]

    df_ap = df_ap[[g_col, hv_col]].dropna().sort_values(g_col).reset_index(drop=True)
    gens = df_ap[g_col].values
    hvs = df_ap[hv_col].values

    # Calcular crecimiento en ventana móvil de 300 generaciones
    ventanas = []
    for i in range(len(gens)):
        if gens[i] < 300:
            continue
        j = int(np.argmin(np.abs(gens - (gens[i] - 300))))
        if abs((gens[i] - gens[j]) - 300) <= 20 and hvs[j] > 0:
            pct = (hvs[i] - hvs[j]) / hvs[j] * 100.0
            ventanas.append((int(gens[i]), pct))

    # Primer G* desde el cual se mantiene < 1.0% hasta el final (aplanamiento sostenido)
    g_sostenido = None
    pct_sostenido = None
    for k in range(len(ventanas)):
        if all(p < 1.0 for _, p in ventanas[k:]):
            g_sostenido, pct_sostenido = ventanas[k]
            break

    # Primer G donde cruza < 1.0% por primera vez
    primer_cruce = next(((g, p) for g, p in ventanas if p < 1.0), (None, None))
    ult_g, ult_pct = ventanas[-1] if ventanas else (None, None)

    print(
        f"{caso:11s} | {corrida:18s} | primer_<1%: G={primer_cruce[0]} ({primer_cruce[1]}) | "
        f"sostenido_<1%: G*={g_sostenido} ({pct_sostenido}) | final: G={ult_g} ({ult_pct:.3f}%)"
        if ult_pct is not None else f"{caso} | {corrida} | SIN DATOS"
    )