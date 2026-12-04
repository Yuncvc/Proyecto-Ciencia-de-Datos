# =====================================================================
# MAAP (Portillo 2022-2024): lectura, consolidación y agregación a 30 min
# =====================================================================
# Decisiones verificadas en el diagnóstico:
#  - Solo se usan las columnas fecha / BC / time_resolution de cada año.
#    Las columnas sin nombre se ignoran:
#      * 2023, línea 9.423: BC desplazado al campo 11 (31,34 µg/m³,
#        implausible) -> queda BC = NA.
#      * 2024, líneas 25.453-26.570: copia exacta del bloque principal.
#  - time_resolution = minutos desde el registro anterior (no es el
#    período de promediado).
#  - MAAP 2024 es una concatenación de exportaciones: 30 min -> 1 min
#    (hasta 9-abr 15:35) -> 5 min. Hay una transición de 13 filas el
#    9-abr y un traslape 23-jul / 5-ago con registros idénticos.
#  - La serie se agrega a bloques de 30 min ponderando por el período de
#    configuración del instrumento, con cobertura mínima de 75 %.
#    Los negativos se promedian sin truncar.
#  - Reloj: el MAAP se atrasó 1 h el 9-abr-2024 (el salto de -55 min de la
#    "transición"). Se corrige con 01_relojes_portillo.R antes de deduplicar.
#  - Etiqueta "fin" confirmada en términos relativos: tras corregir el reloj,
#    el desfase de máxima correlación con Magee es k = 0 en todo el período.
#  - Salida congelada: rachas de valor constante >= 24 h se anulan (4 tramos;
#    vacío entre 9,5 h y 52 h). Las rachas nocturnas de 0 son censura, no
#    congelamiento: el MAAP recortaba en 0 hasta ~jul-2023.
# =====================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(stringi)
  library(here)
})
source(here("R", "00_config.R"), encoding = "UTF-8")   # rutas y origen de los datos

# UTC-4 fijo, sin horario de verano. Ojo: en la notación Etc/ el signo va
# invertido, "Etc/GMT+4" significa UTC-4. NO usar "America/Santiago".
TZ_MAAP <- "Etc/GMT+4"

dir_maap   <- DIR_CRUDOS            # CSV originales (no se suben)
dir_salida <- DIR_REALES
dir_diag   <- file.path(dir_salida, "Diagnostico maap")
dir.create(dir_diag, recursive = TRUE, showWarnings = FALSE)

source(here("R", "01_relojes_portillo.R"), encoding = "UTF-8")

# Solo estas columnas se usan
specs <- tribble(
  ~year, ~archivo,                     ~col_fecha,   ~col_bc,    ~col_res,
  2022,  "BC_Portillo_2022(csv).csv",  "Date_UCT-4", "BC",       "time_resolution",
  2023,  "BC_portillo_2023(csv).csv",  "date_UCT-4", "BC_ug/m3", "time_resolution",
  2024,  "BC_Portillo_2024(csv).csv",  "date UTC-4", "BC_ug/m3", "time_resolution"
)

# Parámetros de consolidación
LINEAS_TRANSICION_2024 <- 21251:21263   # transición 1/5 min del 9-abr-2024
RES_VALIDAS            <- c(1, 5, 30)   # períodos de promediado posibles
MIN_RACHA              <- 10            # largo mínimo de un período de configuración
COB_MIN                <- 0.75          # cobertura mínima de un bloque de 30 min
ETIQUETA_MAAP          <- "fin"         # confirmada contra Magee (k = 0 tras corregir el reloj)

# ---------------------------------------------------------------------
# Auxiliares de parseo
# ---------------------------------------------------------------------
limpiar_txt <- function(x) {
  x <- trimws(gsub('"', "", x, fixed = TRUE))
  x[x == ""] <- NA_character_
  x
}

# Sirve para coma decimal (2022-2023) y punto decimal (2024)
a_num <- function(x) {
  suppressWarnings(as.numeric(sub(",", ".", limpiar_txt(x), fixed = TRUE)))
}

# "dmy" de lubridate acepta año de 2 y 4 dígitos ("1-1-24" y "25/04/2024")
a_fecha <- function(x) {
  parse_date_time(limpiar_txt(x), orders = c("dmy HM", "dmy HMS"),
                  tz = TZ_MAAP, quiet = TRUE)
}

# "30 min", "5 h", "13 days", "-55 min" -> minutos
res_a_min <- function(x) {
  x      <- tolower(limpiar_txt(x))
  patron <- "^-?[0-9]+(\\.[0-9]+)?"
  valor  <- suppressWarnings(as.numeric(str_extract(x, patron)))
  unidad <- str_trim(str_remove(x, patron))
  factor <- case_when(
    unidad %in% c("s", "sec", "secs")   ~ 1 / 60,
    unidad %in% c("min", "mins")        ~ 1,
    unidad %in% c("h", "hour", "hours") ~ 60,
    unidad %in% c("day", "days")        ~ 1440,
    TRUE                                ~ NA_real_
  )
  valor * factor
}

# Agrupa números de línea consecutivos en rangos "a-b (n)"
resumir_rachas <- function(lin) {
  if (length(lin) == 0) return("ninguna")
  r <- cumsum(c(1, diff(lin) != 1))
  tapply(lin, r, function(x) sprintf("%d-%d (%d)", min(x), max(x), length(x))) |>
    paste(collapse = ", ")
}

# ---------------------------------------------------------------------
# Lector de un archivo MAAP
# ---------------------------------------------------------------------
leer_maap <- function(year, archivo, col_fecha, col_bc, col_res) {
  cat("\n==== MAAP", year, "-", archivo, "====\n")
  con <- file(file.path(dir_maap, archivo), encoding = "UTF-8-BOM")
  on.exit(close(con))
  lineas <- readLines(con, warn = FALSE)
  
  # Matriz de campos por posición; los campos inexistentes quedan NA
  M          <- stri_split_fixed(lineas, ";", simplify = NA)
  encabezado <- limpiar_txt(M[1, ])
  idx <- match(c(col_fecha, col_bc, col_res), encabezado)
  if (anyNA(idx)) stop("No encontré las columnas en ", archivo, ": ",
                       paste(c(col_fecha, col_bc, col_res)[is.na(idx)], collapse = ", "))
  
  M     <- M[-1, , drop = FALSE]
  linea <- seq_len(nrow(M)) + 1L                 # línea física en el archivo
  
  # Control: contenido en columnas sin nombre (se ignora)
  sin_nombre <- which(is.na(encabezado))
  if (length(sin_nombre) > 0) {
    X     <- M[, sin_nombre, drop = FALSE]
    extra <- rowSums(matrix(!is.na(limpiar_txt(X)), nrow = nrow(X))) > 0
    cat("Filas con contenido en columnas sin nombre (ignoradas):", sum(extra),
        "| líneas:", resumir_rachas(linea[extra]), "\n")
  }
  
  df <- tibble(
    instrument = "MAAP",
    year       = year,
    linea_csv  = linea,
    fecha_txt  = M[, idx[1]],
    date       = a_fecha(M[, idx[1]]),
    bc         = a_num(M[, idx[2]]),             # µg/m³, sin truncar negativos
    res_txt    = limpiar_txt(M[, idx[3]]),
    res_min    = res_a_min(M[, idx[3]])
  )
  
  vacias    <- is.na(limpiar_txt(df$fecha_txt)) & is.na(df$bc)
  no_parsea <- !vacias & is.na(df$date)
  otro_anio <- !is.na(df$date) & year(df$date) != year
  cat("Filas totales:", nrow(df),
      "| vacías:", sum(vacias), "(líneas", resumir_rachas(linea[vacias]), ")",
      "| fecha no parseable:", sum(no_parsea),
      "| año distinto al del archivo:", sum(otro_anio), "\n")
  
  # Control: time_resolution = minutos desde el registro anterior
  dif_prev <- as.numeric(difftime(df$date, lag(df$date), units = "mins"))
  ok <- !is.na(df$res_min) & !is.na(dif_prev)
  cat("time_resolution coincide con diff(date):",
      round(100 * mean(abs(df$res_min[ok] - dif_prev[ok]) < 1e-6), 2), "%\n")
  
  df %>% filter(!vacias)
}

# =====================================================================
# 1. Lectura y unión
# =====================================================================
maap_todo <- pmap_dfr(specs, leer_maap)

# Fechas no parseables: se guardan aparte y no entran al análisis
maap_no_parseadas <- maap_todo %>% filter(is.na(date))

maap <- maap_todo %>%
  filter(!is.na(date)) %>%
  select(-fecha_txt) %>%
  arrange(date)

cat("\nValores de BC negativos:", sum(maap$bc < 0, na.rm = TRUE),
    "| BC faltante:", sum(is.na(maap$bc)), "\n")

# =====================================================================
# 2. Controles de estructura (justifican las decisiones de consolidación)
# =====================================================================

# Resumen por año y tipo de resolución
resumen_resolucion <- maap %>%
  mutate(res_cat = case_when(
    is.na(res_min) ~ "sin dato",
    res_min == 30  ~ "30 min",
    res_min <  30  ~ "< 30 min",
    TRUE           ~ "> 30 min"
  )) %>%
  count(year, res_cat) %>%
  group_by(year) %>%
  mutate(pct = round(100 * n / sum(n), 2)) %>%
  ungroup()
print(resumen_resolucion)

# Mapa de tramos: dónde el tiempo retrocede dentro de cada archivo
tramos <- maap %>%
  arrange(year, linea_csv) %>%
  group_by(year) %>%
  mutate(
    salto = as.numeric(difftime(date, lag(date), units = "mins")),
    tramo = cumsum(is.na(salto) | salto <= 0)
  ) %>%
  group_by(year, tramo) %>%
  summarise(
    lineas   = paste(min(linea_csv), max(linea_csv), sep = "-"),
    desde    = min(date), hasta = max(date), n = n(),
    salto_in = first(salto),
    pct_1    = round(100 * mean(res_min == 1,  na.rm = TRUE), 1),
    pct_5    = round(100 * mean(res_min == 5,  na.rm = TRUE), 1),
    pct_30   = round(100 * mean(res_min == 30, na.rm = TRUE), 1),
    .groups  = "drop"
  )
print(tramos, n = Inf, width = Inf)

# Naturaleza de los timestamps repetidos
duplicados <- maap %>%
  group_by(date) %>%
  filter(n() > 1) %>%
  summarise(
    year      = first(year),
    n_rep     = n(),
    mismo_bc  = n_distinct(bc) == 1,
    res_combo = paste(sort(res_txt), collapse = " | "),
    lineas    = paste(linea_csv, collapse = ", "),
    .groups   = "drop"
  )
cat("\nTimestamps repetidos:", nrow(duplicados), "\n")
duplicados %>% count(year, n_rep, mismo_bc) %>% print()

# =====================================================================
# 3. Consolidación
# =====================================================================

# --- 3.1 Excluir la transición del 9-abr-2024 ------------------------
# 13 filas previas al ajuste de reloj que mezclan 1 y 5 min
maap_limpio <- maap %>%
  filter(!(year == 2024 & linea_csv %in% LINEAS_TRANSICION_2024))

# --- 3.1b Corrección de reloj ------------------------------------------
maap_limpio <- maap_limpio %>%
  mutate(
    offset_h  = offset_reloj(year, linea_csv, reloj_maap),
    date_orig = date,
    date      = date + hours(offset_h)
  )

# --- 3.2 Duplicados ----------------------------------------------------
# Los que difieren en BC. Esperado: 0 (los 3 del 9-abr eran el ajuste de
# reloj y desaparecen al corregirlo). Quedan los duplicados idénticos del
# traslape 23-jul / 5-ago-2024.
conflictos <- maap_limpio %>%
  group_by(date) %>%
  filter(n() > 1, n_distinct(bc) > 1) %>%
  ungroup() %>%
  arrange(date, linea_csv)
cat("\nTimestamps en conflicto tras excluir la transición:",
    n_distinct(conflictos$date), "\n")
print(conflictos %>% select(date, linea_csv, bc, res_txt), n = Inf)

# Regla: se conserva la primera aparición en el archivo
maap_limpio <- maap_limpio %>%
  arrange(date, linea_csv) %>%
  distinct(date, .keep_all = TRUE)
stopifnot(!anyDuplicated(maap_limpio$date))

# --- 3.3 Resolución nominal = configuración del período ----------------
# Una racha de >= MIN_RACHA registros consecutivos con la misma resolución
# válida define un período de configuración. Las filas fuera de rachas
# largas (primer registro tras un hueco, etc.) toman la configuración de
# la racha siguiente, que es a la que pertenecen.
maap_limpio <- maap_limpio %>%
  arrange(date) %>%
  mutate(r = if_else(res_min %in% RES_VALIDAS, res_min, -1))

rachas <- rle(maap_limpio$r)
largas <- rachas$lengths >= MIN_RACHA & rachas$values > 0

maap_limpio <- maap_limpio %>%
  mutate(res_nom = rep(if_else(largas, rachas$values, NA_real_), rachas$lengths)) %>%
  fill(res_nom, .direction = "updown") %>%
  select(-r)

# Control: deberían salir 3 períodos (30 min -> 1 min -> 5 min)
periodos_config <- maap_limpio %>%
  mutate(periodo = cumsum(res_nom != lag(res_nom, default = first(res_nom)))) %>%
  group_by(periodo, res_nom) %>%
  summarise(desde = min(date), hasta = max(date), n = n(), .groups = "drop")
print(periodos_config)


# --- 3.4 Salida congelada ------------------------------------------------
# Rachas de valores idénticos en registros contiguos. Vacío observado entre
# 9,5 h (rachas de 0 nocturnas: censura, no congelamiento) y 52 h.
UMBRAL_CONGELADO_H <- 24

maap_limpio <- maap_limpio %>%
  arrange(date) %>%
  mutate(
    dif_rep   = as.numeric(difftime(date, lag(date), units = "mins")),
    igual     = !is.na(bc) & bc == lag(bc) & dif_rep <= res_nom,
    racha_rep = cumsum(!coalesce(igual, FALSE))
  ) %>%
  group_by(racha_rep) %>%
  mutate(congelado = as.numeric(difftime(last(date), first(date), units = "hours")) +
           first(res_nom) / 60 >= UMBRAL_CONGELADO_H) %>%
  ungroup() %>%
  select(-dif_rep, -igual, -racha_rep)

congelados <- maap_limpio %>%
  filter(congelado) %>%
  mutate(tramo = cumsum(c(1, diff(as.numeric(date)) > 3600 * 24))) %>%
  group_by(tramo) %>%
  summarise(desde = min(date), hasta = max(date), n = n(), valor = first(bc), .groups = "drop")
print(congelados)                       # esperado: 4 tramos
stopifnot(nrow(congelados) == 4)

maap_limpio <- maap_limpio %>% mutate(bc = if_else(congelado, NA_real_, bc))

# =====================================================================
# 4. Agregación a 30 min
# =====================================================================
# etiqueta = "inicio": el timestamp marca el inicio del intervalo -> floor
# etiqueta = "fin"   : el timestamp marca el fin del intervalo    -> ceiling
# Cada registro pesa según los minutos que cubre (res_nom), de modo que
# los bloques con resoluciones mezcladas quedan bien ponderados.
agregar_30min <- function(df, etiqueta = c("inicio", "fin"), cob_min = COB_MIN) {
  etiqueta <- match.arg(etiqueta)
  df %>%
    mutate(
      bloque = if (etiqueta == "inicio") {
        floor_date(date, "30 mins")
      } else {
        ceiling_date(date, "30 mins", change_on_boundary = FALSE)
      },
      peso = if_else(!is.na(bc) & !is.na(res_nom), res_nom, 0)
    ) %>%
    group_by(bloque) %>%
    summarise(
      n_obs     = sum(peso > 0),
      minutos   = sum(peso),
      res_mixta = n_distinct(res_nom[peso > 0]) > 1,
      bc        = if (minutos > 0) sum(bc[peso > 0] * peso[peso > 0]) / minutos else NA_real_,
      .groups   = "drop"
    ) %>%
    mutate(
      cobertura = minutos / 30,
      valido    = cobertura >= cob_min,
      bc        = if_else(valido, bc, NA_real_)          # negativos intactos
    ) %>%
    transmute(
      instrument = "MAAP",
      # con "fin", el bloque 00:00 del 1-ene pertenece al año anterior
      year = if (etiqueta == "fin") year(bloque - 1) else year(bloque),
      date = bloque, bc, n_obs, minutos, cobertura, res_mixta, valido
    )
}

maap_30 <- agregar_30min(maap_limpio, etiqueta = ETIQUETA_MAAP)
attr(maap_30, "etiqueta") <- ETIQUETA_MAAP
attr(maap_30, "reloj") <- REFERENCIA_RELOJ
attr(maap_30, "umbral_congelado_h") <- UMBRAL_CONGELADO_H

# Controles: ningún bloque puede cubrir más de 30 min; mixtos esperados: 1
stopifnot(all(maap_30$minutos <= 30))
maap_30 %>% filter(res_mixta) %>% print()

# Cobertura mensual (bloques válidos / bloques esperados)
cobertura_mensual <- maap_30 %>%
  mutate(mes = floor_date(if (ETIQUETA_MAAP == "fin") date - 1 else date, "month")) %>%
  group_by(mes) %>%
  summarise(
    bloques_validos = sum(valido),
    esperados       = days_in_month(first(mes)) * 48,
    pct             = round(100 * bloques_validos / esperados, 1),
    hay_mixtos      = any(res_mixta),
    .groups         = "drop"
  )
print(cobertura_mensual, n = Inf)

# =====================================================================
# 5. Guardado
# =====================================================================
saveRDS(maap_limpio, file.path(dir_salida, "maap.rds"))        # resolución nativa, sin duplicados
saveRDS(maap_30,     file.path(dir_salida, "maap_30min.rds"))  # agregado (ver attr "etiqueta")

write.csv2(resumen_resolucion, file.path(dir_diag, "maap_resumen_resolucion.csv"),    row.names = FALSE)
write.csv2(tramos,             file.path(dir_diag, "maap_tramos.csv"),                row.names = FALSE)
write.csv2(duplicados,         file.path(dir_diag, "maap_duplicados.csv"),            row.names = FALSE)
write.csv2(conflictos,         file.path(dir_diag, "maap_conflictos_duplicados.csv"), row.names = FALSE)
write.csv2(periodos_config,    file.path(dir_diag, "maap_periodos_config.csv"),       row.names = FALSE)
write.csv2(cobertura_mensual,  file.path(dir_diag, "maap_cobertura_mensual.csv"),     row.names = FALSE)
write.csv2(maap_no_parseadas,  file.path(dir_diag, "maap_no_parseadas.csv"),          row.names = FALSE)
write.csv2(congelados, file.path(dir_diag, "maap_congelados.csv"), row.names = FALSE)



