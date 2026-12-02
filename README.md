# Optimización Multiobjetivo (NSGA-II) de Microrredes en Bogotá — Grupo 3

* **Autores:** Juan Diego Pinilla Reinoso y Julián Duarte
* **Curso:** Distribución y Almacenamiento de Energía — Universidad de América
* **Ubicación de estudio:** Bogotá D.C., Colombia (corredor occidental / Aeropuerto El Dorado)
* **Horizonte de simulación:** Modo anual (8.760 horas)

---

## 1. Propósito del proyecto

Este repositorio implementa la optimización multiobjetivo mediante **NSGA-II** para el dimensionamiento y despacho horario de tres microrredes urbanas en Bogotá (**Industrial, Residencial y Comercial**) integradas por generación solar fotovoltaica (**PV**), eólica (**WT**), almacenamiento en baterías (**BSS**) y conexión a la red externa (**EG**).

El modelo minimiza simultáneamente dos funciones objetivo en conflicto:

1. **$f_1(x)$ — Costo anualizado total [COP/año]:** Suma la inversión anualizada (CAPEX) de PV, WT y BSS, los costos de operación y mantenimiento (O&M), la penalización por energía no suministrada ($C^{ENS}$) y el balance económico horario de compra/venta con la red bajo la **extensión del Grupo 3 (tarifa horaria por franjas $C_t^{EG}$ simétrica)**.
2. **$f_2(x)$ — Emisiones anuales totales de $\text{CO}_2\text{e}$ [kg $\text{CO}_2\text{e}$/año]:** Cuantifica la huella de carbono real de la operación anual a partir de la energía comprada a la red externa y los factores de emisión de ciclo de vida (LCA) de cada tecnología.

---

## 2. Modificaciones frente al código base

El núcleo matemático y algorítmico del modelo raíz se mantuvo intacto para garantizar rigor y comparabilidad. **No se agregó ni eliminó ninguna variable de decisión** (el cromosoma conserva las mismas $3 + 5T$ variables), y permanecen sin cambios las tres restricciones (`G`: presupuesto, límite de red y balance en isla), la reparación de batería (`ReparacionBSS`) y los operadores de NSGA-II (`CruceMixto`, `MutacionMixta` y cálculo de hipervolumen).

### A. Cambios matemáticos y de parámetros
* **Tarifa horaria por franjas ($C_t^{EG}$):** El valor escalar `C_EG` de `parametros.csv` se sustituye por el vector horario `C_EG_COP_kWh` en `perfiles.csv`. En la **Ecuación (4)** ($C_t^{om}$), únicamente el primer término cambia a $P_t^{EG} \cdot C_t^{EG}$, conservando remuneración simétrica en venta de excedentes ($P_t^{EG} < 0$).
* **Filtro de compras a la red ($P_t^{EG,+}$):** Como $P_t^{EG}$ es positivo al **comprar** y negativo al **vender** (requerido para el signo económico en $f_1$), se define $P_t^{EG,+} = \max(0, P_t^{EG})$ exclusivamente para $f_2$. Así, las exportaciones a la red no restan emisiones artificialmente y su huella queda contabilizada en la generación propia (PV/WT/BSS).
* **Nueva función objetivo $f_2$ (Ecuación 5):** Reemplaza la maximización de capacidad renovable por la minimización de emisiones anuales:

$$f_2(x) = \sum_{t=0}^{8759} \left( P_t^{EG,+} EF_t^{EG} + P_t^{PV} EF^{PV} + P_t^{WT} EF^{WT} + P_t^{BSS,dis} EF^{BSS,dis} \right) \Delta t$$

donde `EF_EG_kg_kWh` es el factor horario de la red y `EF_PV`, `EF_WT`, `EF_BSS_dis` son los factores de ciclo de vida por tecnología (`EF_BSS_dis` se aplica únicamente sobre la descarga para evitar doble conteo). El vector de optimización pasa de $\min[f_1, -f_2]$ a $\min[f_1, f_2]$.

### B. Cambios en el código y arquitectura
| Archivo | Modificación realizada |
| :--- | :--- |
| `microrred/parametros.py` | Acepta rutas dinámicas por escenario (`entradas/<caso>/parametros.csv`) y valida `EF_PV`, `EF_WT` y `EF_BSS_dis`. |
| `microrred/datos.py` | Lee y valida las columnas horarias `C_EG_COP_kWh` y `EF_EG_kg_kWh` de `perfiles.csv` dentro del objeto `Serie`. |
| `microrred/modelo.py` | Aplica $C_t^{EG}$ en la Ecuación (4), implementa la nueva Ecuación (5) de emisiones y optimiza $\min[f_1, f_2]$. |
| `microrred/analisis_hv.py` | Ajusta signo y etiquetas de $f_2$ (`kgCO2e`) manteniendo el punto de referencia normalizado `(1.1, 1.1)`. |
| `optimizar.py` | Incorpora `--caso` para aislar entradas y salidas por microrred, ajusta la selección de rodilla para `min [f1, f2]` y grafica `C_EG` y `EF_EG` en `despacho_rodilla.png`. |
| `generar_entradas.py` | Script nuevo que construye `perfiles.csv` y actualiza `parametros.csv` automáticamente sin editar CSVs en Excel. |

---

## 3. Estructura del repositorio

```text
microrred-proyecto-final-g3/
├── docs/                   # Documentación y notas técnicas del curso
├── entradas/
│   ├── comercial/          # clima.csv, perfiles.csv, parametros.csv
│   ├── industrial/         # clima.csv, perfiles.csv, parametros.csv
│   └── residencial/        # clima.csv, perfiles.csv, parametros.csv
├── microrred/
│   ├── __init__.py
│   ├── analisis_hv.py      # Cálculo de hipervolumen y criterio de aplanamiento
│   ├── datos.py            # Lectura de NASA POWER, perfiles horarios y series
│   ├── modelo.py           # Problema NSGA-II, ecuaciones f1/f2 y ReparacionBSS
│   └── parametros.py       # Carga y validación de parametros.csv por caso
├── resultados/
│   ├── comercial/          # Salidas en <modo>_pob<N>_g<G>/
│   ├── industrial/
│   └── residencial/
├── generar_entradas.py     # Genera perfiles.csv y actualiza parametros.csv
├── optimizar.py            # Ejecutor principal por línea de comandos (--caso)
├── requirements.txt        # Dependencias de Python
└── README.md
```

---

## 4. Requisitos e instalación

* **Python:** 3.10 o superior (probado en Python 3.12).
* **Librerías principales:** `numpy`, `pandas`, `matplotlib`, `pymoo`.

Para clonar el repositorio e instalar las dependencias en PowerShell o terminal:

```bash
git clone https://github.com/szsjuan/microrred-proyecto-final-g3.git
cd microrred-proyecto-final-g3
pip install -r requirements.txt
```

---

## 5. Preparación de datos de entrada y fuentes

Las carpetas `entradas/<caso>/` ya incluyen los archivos listos para ejecutar. Si se desea regenerarlos o modificar algún supuesto de forma reproducible (sin abrir ni dañar separadores CSV en Excel), basta con conservar el `clima.csv` crudo y ejecutar:

```bash
python generar_entradas.py
```

El script lee el calendario real desde `clima.csv`, construye las 8.760 horas de `perfiles.csv` y actualiza `parametros.csv` para las tres microrredes con base en fuentes verificables:

| Bloque | Parámetros calibrados | Fuente de respaldo |
| :--- | :--- | :--- |
| **Clima (`clima.csv`)** | Año 2024 (LST), El Dorado Bogotá (`4.7125° N, -74.1567° W`): irradiancia, temperatura y viento a 50 m (se remueve el 29-feb para 8.760 h). | NASA POWER (CERES / MERRA-2) |
| **Demanda y escalas** | Industrial (`500 kW`, 80% $D_C$), Comercial (`250 kW`, 70% $D_C$), Residencial (`100 kW`, 50% $D_C$). | Enel Colombia, DOE y literatura de microrredes |
| **Tarifa horaria ($C_t^{EG}$)** | Valle `666,30`, Intermedia `896,94`, Punta `1.435,10 COP/kWh` (media anual 2024: `854,13 COP/kWh`). | Enel NT1 (`853,92 COP/kWh`), curva pico XM y estructura 2.0TD |
| **Emisiones ($EF_t^{EG}$ y LCA)** | Red: `0,170` / `0,242` / `0,338` (media 2024: `0,22005`). LCA: `EF_PV = 0,041`, `EF_WT = 0,011`, `EF_BSS_dis = 0,055 kg CO2e/kWh`. | Resolución UPME 000085/2026 (`0,220`), XM, IPCC AR5 / NREL |
| **Fallas de red ($A_t$)** | 7 eventos anuales de 1 hora (19:00 h, temporadas de lluvias). | SSPD 2025 Enel Colombia (`SAIDI = 7,4 h`, `SAIFI = 7,38`) |
| **Costos y equipos** | CAPEX/O&M a TRM 2025 (`4.052,86 COP/USD`), `C_ENS = 2.469,05 COP/kWh`, `WACC = 11,5%`, presupuesto = 65% CAPEX máximo. | IRENA 2024, NREL ATB 2024, CRO1 UPME/XM, CREG y fichas técnicas (TOPHiKu6, SUN2000, Bergey Excel 15, LFP 0,5C) |

---

## 6. Guía de ejecución paso a paso

Todas las corridas se ejecutan desde la raíz del proyecto indicando la microrred con `--caso` (`comercial`, `industrial` o `residencial`). El modo `anual` (8.760 h) ya está fijado por defecto en `parametros.csv`.

### Paso 1 — Verificación rápida (opcional, ~2 min)
Permite comprobar que el entorno, las dependencias y los datos funcionan correctamente antes de lanzar corridas largas:

```bash
python optimizar.py --caso comercial --pob 50 --gen_max 200 --hv_cada 20
```

### Paso 2 — Sintonización de población (Comercial)
Compara `pob = 50` (~15 min) frente a `pob = 100` (~26 min) para evaluar densidad del frente y convergencia del hipervolumen:

```bash
python optimizar.py --caso comercial --pob 50 --gen_max 1500 --hv_cada 20
python optimizar.py --caso comercial --pob 100 --gen_max 1500 --hv_cada 20
```

### Paso 3 — Corridas definitivas por microrred
Ejecución con la configuración seleccionada (`pob = 100`, `gen_max = 1500`, ~26 min por microrred):

```bash
python optimizar.py --caso industrial --pob 100 --gen_max 1500 --hv_cada 20
python optimizar.py --caso residencial --pob 100 --gen_max 1500 --hv_cada 20
```

### Argumentos disponibles por consola
| Argumento | Función | Valores / Ejemplo |
| :--- | :--- | :--- |
| `--caso` | Selecciona la microrred a optimizar. | `comercial`, `industrial`, `residencial` |
| `--pob` | Define el tamaño de población de NSGA-II. | `--pob 100` |
| `--gen_max` | Número máximo de generaciones. | `--gen_max 1500` |
| `--hv_cada` | Frecuencia (en generaciones) de evaluación del hipervolumen. | `--hv_cada 20` |
| `--modo` | Sobrescribe el horizonte temporal configurado. | `--modo anual` o `--modo representativo` |

---

## 7. Archivos de salida y cómo interpretarlos

Cada corrida crea automáticamente una carpeta aislada en `resultados/<caso>/<modo>_pob<N>_g<G>/` con los siguientes archivos:

| Archivo generado | Qué contiene | Para qué sirve en el análisis |
| :--- | :--- | :--- |
| `frente_pareto.png` / `.csv` | Gráfica y tabla de todas las soluciones factibles no dominadas (`Cap_PV`, `Cap_WT`, `Cap_BSS`, `f1`, `f2`). | Evaluar el compromiso (*trade-off*) entre costo y emisiones y ubicar la **solución rodilla** (equilibrio más cercano al óptimo ideal normalizado). |
| `despacho_rodilla.csv` | Operación horaria completa (8.760 h) de la solución rodilla (`P_PV`, `P_WT`, `P_EG`, `P_ch`, `P_dis`, `E_BSS`, `x_NC`). | Calcular estadísticas anuales exactas (autoconsumo, energía comprada/vendida, ciclos de batería y horas de corte). |
| `despacho_rodilla.png` | Gráfica de una ventana de 72 horas con el despacho de fuentes, estado de carga (`E_BSS`) y franjas de `C_EG` y `EF_EG`. | Verificar visualmente la operación en falla (`A = 0`) y el arbitraje de la batería entre horas Valle y Punta. |
| `hv.png` y `analisis_aplanamiento_hv.csv` | Curva del hipervolumen normalizado y variación porcentual en la ventana final (300 generaciones). | Comprobar si el algoritmo convergió (crecimiento acumulado `< 1,0%`, sin justificar más generaciones). |
| `experimento_generaciones.csv` y `historial_factibilidad.csv` | Registro histórico de factibilidad (`CV min`) y evolución del frente en cada captura. | Auditar en qué generación se alcanza factibilidad total (`CV = 0`). |
| `resumen.json` | Ficha resumen en JSON con configuración, tiempo de cómputo, soluciones de Pareto, HV final y `hv_aplanado`. | Comparar rápidamente métricas entre corridas y poblaciones. |