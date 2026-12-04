# =====================================================================
# Corre el proyecto completo, en orden.
# Uso (con el proyecto .Rproj abierto en RStudio, o desde la raíz):
#   source("R/correr_todo.R", encoding = "UTF-8")
#
# - Si ya existe resultados/reales/dat_bc.rds: se usan los datos reales
#   y no se repite el preprocesamiento.
# - Si no existe pero hay CSV en datos/crudos/: se preprocesan (02-04).
# - Si no hay nada: se generan datos sintéticos (05).
# =====================================================================
source(here::here("R", "00_config.R"), encoding = "UTF-8")

correr <- function(archivo) {
  message("\n==================== ", archivo, " ====================")
  inicio <- Sys.time()
  source(here::here("R", archivo), local = new.env(), encoding = "UTF-8")
  message("(", archivo, ": ", round(as.numeric(difftime(Sys.time(), inicio, units = "mins")), 1), " min)")
}

hay_crudos <- length(list.files(DIR_CRUDOS, pattern = "\\.csv$")) > 0

if (file.exists(file.path(DIR_REALES, "dat_bc.rds"))) {
  message("Ya existe resultados/reales/dat_bc.rds: se usan los datos reales.")
} else if (hay_crudos) {
  correr("02_generar_maap.R")
  correr("03_generar_magee.R")
  correr("04_pares_maap_magee.R")
} else {
  message("No hay datos reales: se generan datos SINTÉTICOS.")
  correr("05_datos_sinteticos.R")
}

# Descriptivos y concordancia antes de calibrar (opcionales)
if (requireNamespace("moments", quietly = TRUE)) correr("06_eda.R") else
  message("Se omite 06_eda.R: falta el paquete 'moments'")
if (all(vapply(c("epiR", "boot", "jsonlite"), requireNamespace, logical(1), quietly = TRUE))) {
  correr("08_concordancia.R")
} else message("Se omite 08_concordancia.R: faltan 'epiR', 'boot' o 'jsonlite'")

# Modelos de calibración
correr("10_modelo1_lineal.R")
correr("11_modelo2_ciclo_diario.R")
correr("12_modelo3_inversa_kalman.R")

message("\nListo. Resultados y figuras en resultados/<reales|sinteticos>/.")
