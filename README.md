# Planeación multiobjetivo de una microrred con NSGA-II

Clase: Distribución y Almacenamiento de Energía.

Microrred conectada a la red externa con PV, turbina eólica (WT), baterías (BSS), demanda crítica
y demanda no crítica desconectable. Se resuelve el problema biobjetivo

    min [ f1 = C_inv + C_om ,  -f2 = -(Cap^PV + Cap^WT) ]

con NSGA-II (pymoo), usando datos horarios de NASA POWER para Bogotá (2023).

## Estructura

```
entradas/clima.csv            CSV de NASA POWER (ALLSKY_SFC_SW_DWN, T2M, WS50M), 8760 h
entradas/perfiles.csv         MO, DY, HR, D_C_kW, D_NC_kW, A (1 red disponible, 0 falla)
entradas/parametros.csv       TODOS los parámetros escalares (costos, cotas, NSGA-II, HV)
microrred/parametros.py       lee parametros.csv
microrred/analisis_hv.py      HV por generación y criterio de aplanamiento
microrred/datos.py            eficiencias, demanda, fallas, días representativos, descuento
microrred/modelo.py           problema, reparaciones y operadores mixtos (SBX+PM / UX+bit-flip)
optimizar.py                  ciclo NSGA-II, capturas del frente y gráficas
```

## Uso

```bash
pip install -r requirements.txt
python optimizar.py                                  # 12 días representativos, con venta
python optimizar.py --venta no                       # sin venta de excedentes
python optimizar.py --modo anual --gen_max 6000      # año completo (corrida larga)
python optimizar.py --pob 200 --gen_max 3000          # sintonización
```

Los resultados quedan en `resultados/<modo>_<con|sin>_venta/`:
`frente_pareto.csv/png`, `experimento_generaciones.csv`, `analisis_aplanamiento_hv.csv`, `hv.png`,
`despacho_rodilla.csv/png`, `resumen.json`.

## Tarea

1. Replicar con otros datos: clima de otra ubicación (NASA POWER, año no bisiesto) y perfiles y
   parámetros modificados en `entradas/`.
2. Sintonizar el número de generaciones para poblaciones de 50, 100 y 200: menor G con crecimiento
   acumulado del HV <= 1 % en las últimas 300 generaciones.
3. Correr el año completo con sus datos y discutir el resultado.
