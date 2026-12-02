import os
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11.5,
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

# 1. Figura de perfiles horarios de demanda (día hábil vs fin de semana)
fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), sharex=True)
horas = np.arange(24)

for ax, (caso, (titulo, carpeta)) in zip(axes, GANADORAS.items()):
    df = pd.read_csv(os.path.join(carpeta, "despacho_rodilla.csv"))
    df["fecha"] = pd.to_datetime(df["fecha"])
    df["hora"] = df["fecha"].dt.hour
    df["habil"] = df["fecha"].dt.dayofweek < 5
    df["D_tot"] = df["D_C"] + df["D_NC"]

    hab_tot = df[df["habil"]].groupby("hora")["D_tot"].mean()
    hab_dc  = df[df["habil"]].groupby("hora")["D_C"].mean()
    fds_tot = df[~df["habil"]].groupby("hora")["D_tot"].mean()

    ax.plot(horas, hab_tot, color="#0f4c81", lw=2.2, label="Día hábil — Total ($D_C + D_{NC}$)")
    ax.fill_between(horas, 0, hab_dc, color="#0f4c81", alpha=0.14, label="Día hábil — Crítica ($D_C$)")
    ax.plot(horas, fds_tot, color="#d97706", lw=2.0, ls="--", label="Fin de semana — Total")
    ax.set_title(titulo)
    ax.set_xlabel("Hora del día")
    ax.set_xticks([0, 4, 8, 12, 16, 20, 23])
    ax.grid(True, alpha=0.3)

axes[0].set_ylabel("Demanda [kW]")
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=3, frameon=True, bbox_to_anchor=(0.5, 1.02))
plt.tight_layout(rect=[0, 0, 1, 0.92])
plt.savefig("docs/perfiles_demanda.png", dpi=200, bbox_inches="tight")
plt.close(fig)
print("OK -> docs/perfiles_demanda.png")

# 2. Despachos de 72 h centrados en falla real (14-16 feb 2024; falla 15-feb 19:00)
for caso, (titulo, carpeta) in GANADORAS.items():
    df = pd.read_csv(os.path.join(carpeta, "despacho_rodilla.csv"))
    fp = pd.read_csv(os.path.join(carpeta, "frente_pareto.csv"))
    df["fecha"] = pd.to_datetime(df["fecha"])

    # Solución rodilla para título
    f1 = fp["f1_COP"].values
    f2 = fp["f2_kgCO2e"].values
    fn1 = (f1 - f1.min()) / (f1.max() - f1.min() + 1e-12)
    fn2 = (f2 - f2.min()) / (f2.max() - f2.min() + 1e-12)
    k = fp.iloc[int(np.argmin(np.sqrt(fn1**2 + fn2**2)))]

    win = df[(df["fecha"] >= "2024-02-14 00:00:00") & (df["fecha"] <= "2024-02-16 23:00:00")].reset_index(drop=True)
    x = np.arange(len(win))
    dem_at = win["D_C"] + win["D_NC"] * win["x_NC"]
    bss_net = win["P_dis"] - win["P_ch"]

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(12.5, 7.2), sharex=True,
                                        gridspec_kw={"height_ratios": [2.2, 1.0, 1.0]})

    # Sombrear horas de falla A == 0
    fallas_idx = win.index[win["A"] < 0.5].tolist()
    for i, idx in enumerate(fallas_idx):
        for ax in (ax1, ax2, ax3):
            ax.axvspan(idx - 0.5, idx + 0.5, color="#ef4444", alpha=0.22,
                       label="Falla de red (A = 0, 15-feb 19:00)" if (ax is ax1 and i == 0) else None)

    ax1.plot(x, win["P_PV"], color="#2563eb", lw=1.8, label="PV")
    ax1.plot(x, win["P_WT"], color="#f59e0b", lw=1.5, label="WT")
    ax1.plot(x, win["P_EG"], color="#16a34a", lw=1.6, label="Red (+compra / -venta)")
    ax1.plot(x, bss_net, color="#dc2626", lw=1.5, label="BSS (+desc / -carga)")
    ax1.plot(x, dem_at, color="#0f172a", lw=1.7, ls="--", label="Demanda atendida")
    ax1.set_ylabel("Potencia [kW]")
    ax1.set_title(
        f"{caso.capitalize()} (14–16 feb 2024) — Rodilla: PV {k['Cap_PV_kW']:.1f} kW, "
        f"WT {k['Cap_WT_kW']:.1f} kW, BSS {k['Cap_BSS_kWh']:.1f} kWh | "
        f"f1 = {k['f1_COP']/1e6:.1f} M COP, f2 = {k['f2_tCO2e']:.1f} t CO2e/año"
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
    ax3.grid(True, alpha=0.3)

    ax3b = ax3.twinx()
    l2 = ax3b.step(x, win["EF_EG"], where="mid", color="#475569", lw=1.6, ls="--", label="Factor EF_EG [kg CO2e/kWh]")
    ax3b.set_ylabel("EF_EG [kg CO2e/kWh]", color="#475569")
    ax3b.tick_params(axis="y", labelcolor="#475569")

    lines = l1 + l2
    ax3.legend(lines, [l.get_label() for l in lines], loc="upper left", ncol=2, frameon=True)
    ax3.set_xlabel("Hora dentro de la ventana (0 = 14-feb 00:00 | 43 = 15-feb 19:00 falla | 71 = 16-feb 23:00)")
    ax3.set_xticks(np.arange(0, 73, 6))

    plt.tight_layout()
    out = f"docs/despacho_falla_{caso}.png"
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"OK -> {out}")

# 3. Menor G de aplanamiento (< 1.0% en ventana de 300 generaciones) para las 6 corridas
print("\n=== MENOR G DE APLANAMIENTO (ventana 300 gen, umbral < 1.0%) ===")
for caso, corrida in SEIS_CORRIDAS:
    carpeta = os.path.join("resultados", caso, corrida)
    exp_path = os.path.join(carpeta, "experimento_generaciones.csv")
    res_path = os.path.join(carpeta, "resumen.json")
    with open(res_path, "r", encoding="utf-8") as f:
        res = json.load(f)
    df_e = pd.read_csv(exp_path)
    g_col = [c for c in df_e.columns if "gen" in c.lower()][0]
    hv_col = [c for c in df_e.columns if "hv" in c.lower() and "norm" in c.lower()]
    hv_col = hv_col[0] if hv_col else [c for c in df_e.columns if "hv" in c.lower()][0]

    df_e = df_e[[g_col, hv_col]].dropna().sort_values(g_col).reset_index(drop=True)
    gens = df_e[g_col].values
    hvs  = df_e[hv_col].values

    menor_g = None
    menor_pct = None
    for i in range(len(gens)):
        g_fin = gens[i]
        if g_fin < 300:
            continue
        # Buscar captura más cercana a g_fin - 300
        j = int(np.argmin(np.abs(gens - (g_fin - 300))))
        if abs((g_fin - gens[j]) - 300) <= 20 and hvs[j] > 0:
            pct = (hvs[i] - hvs[j]) / hvs[j] * 100.0
            if pct < 1.0:
                menor_g = int(g_fin)
                menor_pct = pct
                break

    print(
        f"{caso:11s} | {corrida:18s} | pob={res['pob']:3d} | G_final={res['generaciones']:4d} | "
        f"evals={res['evaluaciones']:6d} | menor_G_aplan={str(menor_g):>5s} "
        f"({menor_pct:.3f}%)" if menor_g else
        f"{caso:11s} | {corrida:18s} | pob={res['pob']:3d} | G_final={res['generaciones']:4d} | "
        f"evals={res['evaluaciones']:6d} | menor_G_aplan=NO_APLANA"
    )