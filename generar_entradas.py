"""
Genera perfiles.csv y parametros.csv completamente sustentados para las tres microrredes
del Grupo 3 (Bogotá) en modo anual (8760 h):
  - Tarifa horaria C_t^EG calibrada a Enel NT1 ene. 2025 (853.92 COP/kWh)
  - Emisiones horarias EF_t^EG calibradas a Res. UPME 000085/2026 (0.220 kg CO2e/kWh)
  - Fallas A_t: 7 eventos/año de 1 h (SSPD 2025 Enel: SAIDI 7.4 h, SAIFI 7.38)
  - Costos unitarios (IRENA 2024 / NREL ATB 2024 @ TRM 2025 = 4,052.86 COP/USD),
    C_ENS = CRO1 UPME/XM (2,469.05 COP/kWh), WACC CREG (11.5%), fichas técnicas comerciales.
"""
import io
from pathlib import Path

import numpy as np
import pandas as pd

RAIZ = Path(__file__).resolve().parent
ENTRADAS = RAIZ / "entradas"


def leer_fechas_bogota():
    ruta = ENTRADAS / "industrial" / "clima.csv"
    lineas = ruta.read_text(encoding="utf-8", errors="ignore").splitlines()
    ini = next(i for i, l in enumerate(lineas) if l.strip().upper().startswith("YEAR"))
    df = pd.read_csv(io.StringIO("\n".join(lineas[ini:])))
    df = df[~((df.MO == 2) & (df.DY == 29))].reset_index(drop=True)
    fecha = pd.to_datetime(dict(year=df.YEAR, month=df.MO, day=df.DY, hour=df.HR))
    return df[["MO", "DY", "HR"]].copy(), fecha


def bloques_a_vector(h, habil, vals_habil, vals_fds):
    conds = [
        (h <= 5),
        (h >= 6) & (h <= 7),
        (h >= 8) & (h <= 11),
        (h >= 12) & (h <= 13),
        (h >= 14) & (h <= 17),
        (h >= 18) & (h <= 21),
        (h >= 22),
    ]
    return np.where(habil, np.select(conds, vals_habil), np.select(conds, vals_fds))


def construir_tarifa_y_emisiones(h, habil):
    es_valle = (~habil) | (h <= 5)
    es_punta = habil & (h >= 18) & (h <= 21)
    C_EG = np.where(es_valle, 666.30, np.where(es_punta, 1435.10, 896.94))
    EF_EG = np.where(es_valle, 0.170, np.where(es_punta, 0.338, 0.242))
    return C_EG, EF_EG


def construir_perfiles(fecha):
    h = fecha.dt.hour.values
    habil = fecha.dt.dayofweek.values < 5

    # 7 fallas/año de 1 h (19:00-19:59), concentradas en temporadas de lluvias (abr-may, sep-nov)
    A = np.ones(len(fecha), dtype=int)
    for mes, dia in [(2, 15), (4, 14), (5, 16), (7, 14), (9, 15), (10, 17), (11, 15)]:
        A[(fecha.dt.month == mes) & (fecha.dt.day == dia) & (h == 19)] = 0

    curvas = {
        "industrial": dict(
            P_pico=500.0, dc_frac=0.80,
            hab=[0.78, 0.88, 1.00, 0.95, 0.98, 0.90, 0.82],
            fds=[0.65, 0.72, 0.78, 0.76, 0.78, 0.72, 0.66],
        ),
        "residencial": dict(
            P_pico=100.0, dc_frac=0.50,
            hab=[0.28, 0.58, 0.38, 0.42, 0.45, 1.00, 0.52],
            fds=[0.30, 0.48, 0.65, 0.72, 0.62, 0.95, 0.55],
        ),
        "comercial": dict(
            P_pico=250.0, dc_frac=0.70,
            hab=[0.22, 0.55, 0.95, 1.00, 0.95, 0.55, 0.24],
            fds=[0.20, 0.25, 0.35, 0.40, 0.35, 0.28, 0.20],
        ),
    }

    perfiles = {}
    for caso, cfg in curvas.items():
        total = cfg["P_pico"] * bloques_a_vector(h, habil, cfg["hab"], cfg["fds"])
        dc = np.round(total * cfg["dc_frac"], 3)
        dnc = np.round(total * (1.0 - cfg["dc_frac"]), 3)
        perfiles[caso] = (dc, dnc, A)
    return perfiles


# Parámetros globales sustentados (aplican a las 3 microrredes)
PARAMETROS_GLOBALES = {
    "modo": "anual",
    "tasa_anual": "0.115",        # WACC CREG real antes de impuestos (11.5%)
    "C_PV": "4050000",            # ~1000 USD/kW PV comercial @ TRM 2025 (4052.86)
    "C_WT": "10130000",           # ~2500 USD/kW WT distribuida NREL ATB @ TRM 2025
    "C_BSS": "1820000",           # 450 USD/kWh LFP comercial incl. PCS @ TRM 2025
    "Com_PV": "55",               # NREL 19 USD/kW-yr / 1400 kWh/kW-yr
    "Com_WT": "80",               # NREL ATB distributed wind O&M equivalente
    "Com_BSS_ch": "35",           # O&M variable / ciclado carga
    "Com_BSS_dis": "35",          # O&M variable / ciclado descarga
    "C_ENS": "2469.05",           # CRO1 oficial UPME/XM 2025
    "G_STC": "1000",              # Condiciones estándar STC
    "gamma": "-0.0029",           # Canadian Solar TOPHiKu6 (-0.29 %/C)
    "NOCT": "42",                 # Canadian Solar TOPHiKu6 (NMOT 42 C)
    "eta_PE_PV": "0.984",         # Huawei SUN2000 eficiencia europea 98.4%
    "v_ci": "2.5",                # Bergey Excel 15 cut-in 2.5 m/s
    "v_r": "11.0",                # Bergey Excel 15 rated 11.0 m/s
    "v_co": "25.0",               # Corte operativo conservador 25 m/s
    "eta_PE_WT": "0.95",          # Convertidor Powersync 95%
    "eta_PE_BSS": "0.95",         # Eficiencia por sentido LFP (RTE ~90.25%)
    "c_rate_ch": "0.5",           # LFP comercial 0.5C (sistema 2 h)
    "c_rate_dis": "0.5",          # LFP comercial 0.5C (sistema 2 h)
    "SOC_min": "0.2",             # DoD útil 80%
    "SOC_max": "1.0",
    "SOC_0": "0.5",
    "venta": "si",                # Escenario Grupo 3 (tarifa simétrica aprobada)
}

CONFIG_POR_CASO = {
    "industrial": {
        "presupuesto": "2828500000",   # 65% de 4351.5 M COP
        "Cap_PV_max": "500",
        "Cap_WT_max": "50",
        "Cap_BSS_max": "1000",
        "P_EG_max": "625",
    },
    "residencial": {
        "presupuesto": "598600000",    # 65% de 921.0 M COP
        "Cap_PV_max": "100",
        "Cap_WT_max": "15",
        "Cap_BSS_max": "200",
        "P_EG_max": "120",
    },
    "comercial": {
        "presupuesto": "1414200000",   # 65% de 2175.8 M COP
        "Cap_PV_max": "250",
        "Cap_WT_max": "25",
        "Cap_BSS_max": "500",
        "P_EG_max": "300",
    },
}

FACTORES_EMISION = pd.DataFrame([
    {"grupo": "Emisiones", "parametro": "EF_PV", "valor": "0.041", "unidad": "kgCO2e/kWh",
     "descripcion": "Factor ciclo de vida PV en cubierta (IPCC AR5 mediana)"},
    {"grupo": "Emisiones", "parametro": "EF_WT", "valor": "0.011", "unidad": "kgCO2e/kWh",
     "descripcion": "Factor ciclo de vida WT terrestre (IPCC AR5 / NREL 2021)"},
    {"grupo": "Emisiones", "parametro": "EF_BSS_dis", "valor": "0.055", "unidad": "kgCO2e/kWh",
     "descripcion": "Factor ciclo de vida por descarga BSS (LCA estacionario)"},
])


def main():
    base_tiempo, fecha = leer_fechas_bogota()
    h = fecha.dt.hour.values
    habil = fecha.dt.dayofweek.values < 5
    C_EG, EF_EG = construir_tarifa_y_emisiones(h, habil)
    perfiles = construir_perfiles(fecha)

    print(f"Tarifa C_EG media anual: {C_EG.mean():.2f} COP/kWh | EF_EG media anual: {EF_EG.mean():.5f} kg CO2e/kWh")

    for caso, (dc, dnc, A) in perfiles.items():
        carpeta = ENTRADAS / caso

        df_pf = base_tiempo.copy()
        df_pf["D_C_kW"] = dc
        df_pf["D_NC_kW"] = dnc
        df_pf["A"] = A
        df_pf["C_EG_COP_kWh"] = C_EG
        df_pf["EF_EG_kg_kWh"] = EF_EG
        df_pf.to_csv(carpeta / "perfiles.csv", index=False)

        df_par = pd.read_csv(carpeta / "parametros.csv", dtype=str, keep_default_na=False)
        df_par = df_par[~df_par["parametro"].isin(["C_EG", "EF_PV", "EF_WT", "EF_BSS_dis"])].copy()
        for k, v in {**PARAMETROS_GLOBALES, **CONFIG_POR_CASO[caso]}.items():
            df_par.loc[df_par["parametro"] == k, "valor"] = v
        df_par = pd.concat([df_par, FACTORES_EMISION], ignore_index=True)
        df_par.to_csv(carpeta / "parametros.csv", index=False)

        tot = dc + dnc
        print(f"[{caso:11s}] OK | Modo: anual | Pico: {tot.max():5.1f} kW | D_C: {dc.sum()/tot.sum()*100:4.1f}% "
              f"| Energía: {tot.sum():>10,.0f} kWh/año | Fallas: {(A==0).sum()} h")


if __name__ == "__main__":
    main()