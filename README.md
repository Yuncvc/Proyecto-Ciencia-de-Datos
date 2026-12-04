# Calibración del MAAP contra el AE33: black carbon en la Estación Portillo

Proyecto final de **INF396 Introducción a la Ciencia de Datos** (USM, 2026).
Autora: Yunis Vidal Catalán, Ingeniería Civil Matemática.

## Qué hace

Dos instrumentos miden black carbon (BC) en el mismo lugar: el **Magee AE33**
(referencia) y el **MAAP** (alternativo). El proyecto busca una regla que,
a partir de lo que mide el MAAP, entregue lo que habría medido el AE33, y
compara seis maneras de hacerlo con validación cruzada por meses:

| Método | Idea |
|---|---|
| Sin calibrar | usar el MAAP tal cual |
| M1 clásico | recta `MAAP = b0 + b1·AE33` y se despeja el AE33 |
| M2 clásico + ciclo | la recta más un perfil diario de 48 medias horas |
| M3a inversa | recta `AE33 = g0 + g1·MAAP` (regresión inversa) |
| M3b Kalman (filtro) | el AE33 como estado oculto que evoluciona en el tiempo; usa el MAAP de ahora y el de antes |
| M3c Kalman (suavizado) | lo mismo, pero usa también el MAAP de después |

Además se evalúa recalibrar con una ventana móvil (solo los últimos meses),
porque la relación entre los instrumentos cambia de un año a otro.

## Estructura

```
R/
  00_config.R                 rutas; elige datos reales o sintéticos
  01_relojes_portillo.R       tabla de cambios de reloj (la usan 02 y 03)
  02_generar_maap.R           lee y limpia el MAAP; bloques de 30 min
  03_generar_magee.R          lee y limpia el AE33; bloques de 30 min
  04_pares_maap_magee.R       pares AE33-MAAP -> dat_bc.rds
  05_datos_sinteticos.R       dat_bc.rds simulado (sin los datos reales)
  06_eda.R                    descriptivos
  07_motor_concordancia.R     funciones de concordancia (CCC de Lin, Bland-Altman)
  08_concordancia.R           concordancia antes de calibrar
  10_modelo1_lineal.R         Modelo 1 y diagnóstico de residuos
  11_modelo2_ciclo_diario.R   Modelo 2 y primera validación cruzada
  12_modelo3_inversa_kalman.R regresión inversa, filtro de Kalman, ventana móvil
  correr_todo.R               corre todo en orden
datos/LEEME.md                qué datos se necesitan y dónde van
report/                       informe y presentación en LaTeX
```

## Requisitos

R 4.1 o superior y los paquetes:

```r
install.packages(c("here", "tidyverse", "lubridate", "broom", "stringi",
                   "data.table", "moments", "epiR", "boot", "jsonlite"))
```

## Cómo correrlo

1. Abrir `inf396-calibracion-bc.Rproj` en RStudio (o fijar la carpeta del
   repositorio como directorio de trabajo).
2. Ejecutar:

   ```r
   source("R/correr_todo.R", encoding = "UTF-8")
   ```

`correr_todo.R` decide solo qué datos usar:

- **Sin los datos reales** (cualquier persona que clone el repositorio): genera
  datos sintéticos con `05_datos_sinteticos.R` y corre los modelos con ellos.
  Tarda unos minutos.
- **Con los datos reales**: poner los CSV en `datos/crudos/` (ver
  `datos/LEEME.md`); se preprocesan con 02-04 y luego corren los modelos.

Los resultados quedan en `resultados/reales/` o `resultados/sinteticos/`. La
consola indica al inicio de cada script qué datos se están usando.

## Informe y presentación

`report/informe.tex` y `report/presentacion.tex` se compilan con pdfLaTeX
(BibTeX para las referencias). Las figuras de `report/figs/` son las que generan
los scripts 10 a 12 con los datos reales. `report/informe.pdf` es el informe final.

## Datos y confidencialidad

Los datos están cubiertos por un acuerdo de confidencialidad y **no** están en
el repositorio. `.gitignore` excluye `datos/crudos/`, `resultados/` y todo
archivo `.rds`, `.csv` o `.html` (los gráficos interactivos llevan los datos
incrustados).
