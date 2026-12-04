# =====================================================================
# Configuración común: rutas y origen de los datos
# =====================================================================
# Todos los scripts parten con source(here("R", "00_config.R")).
#
#   datos/crudos/            CSV originales del MAAP y del Magee.
#                            NO se suben a GitHub (acuerdo de confidencialidad).
#   resultados/reales/       salidas calculadas con los datos reales (no se suben)
#   resultados/sinteticos/   salidas calculadas con datos simulados
#   report/                  informe y presentación (LaTeX)
#
# Los modelos (scripts 06 en adelante) usan los datos REALES si existe
# resultados/reales/dat_bc.rds; si no, usan los SINTÉTICOS que genera
# 05_datos_sinteticos.R. Para forzar uno u otro, reemplaza la línea de
# USAR_SINTETICOS por TRUE o FALSE.
# =====================================================================
suppressPackageStartupMessages(library(here))

DIR_CRUDOS     <- here("datos", "crudos")
DIR_REALES     <- here("resultados", "reales")
DIR_SINTETICOS <- here("resultados", "sinteticos")
DIR_INFORME    <- here("report")

USAR_SINTETICOS <- !file.exists(file.path(DIR_REALES, "dat_bc.rds"))

DIR_RES <- if (USAR_SINTETICOS) DIR_SINTETICOS else DIR_REALES
dir.create(DIR_RES, recursive = TRUE, showWarnings = FALSE)

message(">>> Datos para los modelos: ",
        if (USAR_SINTETICOS) "SINTETICOS (resultados/sinteticos)" else "REALES (resultados/reales)")
