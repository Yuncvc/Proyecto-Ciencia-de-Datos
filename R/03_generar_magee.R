# =====================================================================
# MAGEE AE33 (Portillo 2022-2024): lectura, reloj, agregación a 30 min
# =====================================================================
# Columnas canónicas (µg/m³, convertidas desde ng/m³):
#   bc880, bc660         -> BC crudo a 1 min (ancla analítica: bc880)
#   bc880_ona, bc660_ona -> BC suavizado (solo chequeo de sensibilidad)
# Trampa semántica: "BC 880 nm" es SUAVIZADO en 2022 (crudo = BC6) pero
# CRUDO en 2023-2024 (suavizado = "BC_ONA 880 nm"). Verificado: el crudo
# repite el valor anterior en ~0,3 % de las filas; el ONA en ~86-91 %.
#
# Reloj: 4 cambios manuales de 1 h en Magee (ver 01_relojes_portillo.R).
# Se corrigen por fila del archivo, lo que separa la hora repetida.
# El hueco de 60 min del 29-abr-2024 NO es cambio de reloj (validado:
# k = 0 hasta octubre de 2024).
#
# Salida fija: el crudo a 1 min tiene ruido de cientos de ng/m³, así que
# 3 o más valores idénticos seguidos no son una medición (rachas de ceros
# de 8-19 min, compatibles con avances de cinta). Se anulan antes de
# agregar. El ONA no se toca: es escalonado por construcción.
#
# REQUISITO: correr antes 02_generar_maap.R con corrección de reloj y
# detección de congelados (este script valida la alineación contra
# maap_30min.rds).
# =====================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(here)
})
source(here("R", "00_config.R"), encoding = "UTF-8")   # rutas y origen de los datos
# data.table se usa solo con data.table::fread (cargarlo enmascararía
# year(), month(), hour() de lubridate)

source(here("R", "01_relojes_portillo.R"), encoding = "UTF-8")

TZ_MAGEE <- "Etc/GMT+4"   # el texto se lee tal cual; el offset se aplica después

dir_datos  <- DIR_CRUDOS            # CSV originales (no se suben)
dir_salida <- DIR_REALES
dir_diag   <- file.path(dir_salida, "Diagnostico magee")
dir.create(dir_diag, recursive = TRUE, showWarnings = FALSE)

maap_30 <- readRDS(file.path(dir_salida, "maap_30min.rds"))
if (is.null(attr(maap_30, "reloj")) || is.null(attr(maap_30, "umbral_congelado_h"))) {
  stop("maap_30min.rds está desactualizado: corre primero 02_generar_maap.R")
}
ETIQUETA <- attr(maap_30, "etiqueta")
COB_MIN  <- 0.75
MIN_REP  <- 3      # valores crudos idénticos consecutivos que se consideran salida fija

specs_magee <- tribble(
  ~year, ~archivo,                          ~fecha,     ~raw880,     ~raw660,     ~ona880,         ~ona660,
  2022,  "Datos_Magee_2022_suavizados.csv", "partes",   "BC6",       "BC5",       "BC 880 nm",     "BC 660 nm",
  2023,  "Magee2023_suavizados.csv",        "Datetime", "BC 880 nm", "BC 660 nm", "BC_ONA 880 nm", "BC_ONA 660 nm",
  2024,  "Magee2024_suavizados.csv",        "Datetime", "BC 880 nm", "BC 660 nm", "BC_ONA 880 nm", "BC_ONA 660 nm"
)

# ---------------------------------------------------------------------
# Auxiliares
# ---------------------------------------------------------------------
a_num <- function(x) {
  suppressWarnings(as.numeric(sub(",", ".", trimws(x), fixed = TRUE)))
}

leer_magee <- function(year, archivo, fecha, raw880, raw660, ona880, ona660) {
  cat("\n==== MAGEE", year, "-", archivo, "====\n")
  ruta <- file.path(dir_datos, archivo)
  
  # Encabezado: se compara sin espacios (2023-24 traen " BC 880 nm")
  hdr <- trimws(names(data.table::fread(ruta, nrows = 0, check.names = FALSE)))
  cols_fecha <- if (fecha == "partes") c("Year", "Month", "Day", "Hour", "Minute") else fecha
  cols <- c(cols_fecha, raw880, raw660, ona880, ona660)
  idx  <- match(cols, hdr)
  if (anyNA(idx)) stop("No encontré en ", archivo, ": ",
                       paste(cols[is.na(idx)], collapse = ", "))
  
  dt <- data.table::fread(ruta, select = idx, colClasses = "character",
                          check.names = FALSE, showProgress = FALSE) |>
    as_tibble()
  names(dt) <- trimws(names(dt))
  
  date <- if (fecha == "partes") {
    make_datetime(as.integer(dt$Year), as.integer(dt$Month), as.integer(dt$Day),
                  as.integer(dt$Hour), as.integer(dt$Minute), tz = TZ_MAGEE)
  } else {
    parse_date_time(dt[[fecha]], orders = c("dmy HM", "dmy HMS"),
                    tz = TZ_MAGEE, quiet = TRUE)
  }
  
  df <- tibble(
    instrument = "MAGEE",
    year       = year,
    fila       = seq_len(nrow(dt)),              # orden original en el archivo
    date       = date,
    bc880      = a_num(dt[[raw880]]) / 1000,     # ng/m³ -> µg/m³
    bc660      = a_num(dt[[raw660]]) / 1000,
    bc880_ona  = a_num(dt[[ona880]]) / 1000,
    bc660_ona  = a_num(dt[[ona660]]) / 1000
  )
  
  cat("Filas:", nrow(df),
      "| fecha no parseable:", sum(is.na(df$date)),
      "| año distinto al del archivo:", sum(year(df$date) != year, na.rm = TRUE),
      "| BC880 no numérico:", sum(is.na(df$bc880)), "\n")
  df
}

# Marca registros dentro de rachas de >= n_min valores idénticos en
# minutos contiguos (df debe venir ordenado por fecha)
salida_fija <- function(x, date, n_min) {
  dif   <- as.numeric(difftime(date, lag(date), units = "mins"))
  igual <- !is.na(x) & x == lag(x) & dif == 1
  racha <- cumsum(!coalesce(igual, FALSE))
  ave(racha, racha, FUN = length) >= n_min
}

# =====================================================================
# 1. Lectura
# =====================================================================
magee <- pmap_dfr(specs_magee, leer_magee)

cat("\nNegativos a 1 min (ruido del AE33):",
    "bc880 =", sum(magee$bc880 < 0, na.rm = TRUE),
    "| bc660 =", sum(magee$bc660 < 0, na.rm = TRUE), "\n")

# =====================================================================
# 2. Controles de estructura
# =====================================================================

# --- 2.1 Crudo vs suavizado: % de filas iguales a la anterior -----------
repeticion <- magee %>%
  arrange(year, fila) %>%
  group_by(year) %>%
  summarise(across(c(bc880, bc660, bc880_ona, bc660_ona),
                   ~ round(100 * mean(.x == lag(.x), na.rm = TRUE), 1)),
            .groups = "drop")
print(repeticion)

# --- 2.2 Eventos de reloj en el orden del archivo -----------------------
# Retrocesos y huecos de 60-70 min. Cada fila de reloj_magee debe tener su
# evento; los eventos extra son huecos reales (p. ej. 29-abr-2024).
espaciado <- magee %>%
  arrange(year, fila) %>%
  group_by(year) %>%
  mutate(dif = as.numeric(difftime(date, lag(date), units = "mins"))) %>%
  ungroup()

eventos_reloj <- espaciado %>%
  filter(dif <= 0 | between(dif, 60, 70)) %>%
  select(year, fila, date, dif)
print(eventos_reloj)

cambios_tabla <- reloj_magee %>% filter(desde > 1L) %>% select(year, fila = desde)
faltan <- anti_join(cambios_tabla, eventos_reloj, by = c("year", "fila"))
if (nrow(faltan) > 0) {
  print(faltan)
  stop("Hay cambios de la tabla de reloj sin evento en el archivo")
}

# =====================================================================
# 3. Corrección de reloj
# =====================================================================
magee <- magee %>%
  mutate(
    offset_h  = offset_reloj(year, fila, reloj_magee),
    date_orig = date,
    date      = date + hours(offset_h)
  )

# Tras corregir no puede haber repetidos ni retrocesos
stopifnot(!anyDuplicated(magee$date))
retrocesos <- magee %>%
  arrange(year, fila) %>%
  group_by(year) %>%
  filter(date <= lag(date)) %>%
  ungroup()
stopifnot(nrow(retrocesos) == 0)

magee %>% count(year, offset_h) %>% print()

# =====================================================================
# 4. Salida fija en el crudo
# =====================================================================
magee <- magee %>%
  arrange(date) %>%
  mutate(
    fija880 = salida_fija(bc880, date, MIN_REP),
    fija660 = salida_fija(bc660, date, MIN_REP)
  )

cat("\nRegistros con salida fija (>=", MIN_REP, "valores idénticos):",
    "bc880 =", sum(magee$fija880), "| bc660 =", sum(magee$fija660), "\n")
magee %>%
  filter(fija880) %>%
  count(valor = bc880, name = "registros") %>%
  arrange(desc(registros)) %>%
  print(n = 10)

magee <- magee %>%
  mutate(
    bc880 = if_else(fija880, NA_real_, bc880),
    bc660 = if_else(fija660, NA_real_, bc660)
  )

# =====================================================================
# 5. Agregación a 30 min (misma convención que MAAP)
# =====================================================================
agregar_30min_magee <- function(df, etiqueta = c("inicio", "fin"), cob_min = COB_MIN) {
  etiqueta <- match.arg(etiqueta)
  vars <- c("bc880", "bc660", "bc880_ona", "bc660_ona")
  df %>%
    mutate(bloque = if (etiqueta == "inicio") {
      floor_date(date, "30 mins")
    } else {
      ceiling_date(date, "30 mins", change_on_boundary = FALSE)
    }) %>%
    group_by(bloque) %>%
    summarise(
      n_obs = sum(!is.na(bc880)),
      across(all_of(vars), ~ if (all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    mutate(
      cobertura = n_obs / 30,
      valido    = cobertura >= cob_min,
      across(all_of(vars), ~ if_else(valido, .x, NA_real_))   # negativos intactos
    ) %>%
    transmute(
      instrument = "MAGEE",
      year = if (etiqueta == "fin") year(bloque - 1) else year(bloque),
      date = bloque, bc880, bc660, bc880_ona, bc660_ona,
      n_obs, cobertura, valido
    )
}

magee_30 <- agregar_30min_magee(magee, etiqueta = ETIQUETA)
attr(magee_30, "etiqueta") <- ETIQUETA
attr(magee_30, "reloj")    <- REFERENCIA_RELOJ
attr(magee_30, "min_rep")  <- MIN_REP
stopifnot(all(magee_30$n_obs <= 30))

cobertura_mensual <- magee_30 %>%
  mutate(mes = floor_date(if (ETIQUETA == "fin") date - 1 else date, "month")) %>%
  group_by(mes) %>%
  summarise(
    bloques_validos = sum(valido),
    esperados       = days_in_month(first(mes)) * 48,
    pct             = round(100 * bloques_validos / esperados, 1),
    .groups         = "drop"
  )
print(cobertura_mensual, n = Inf)

# =====================================================================
# 6. Validación de alineación contra MAAP (esperado: k = 0)
# =====================================================================
# k = desfase (bloques de 30 min) que maximiza cor(ΔMAAP_t, ΔMagee_{t+k}).
# Una correlación baja SOLO señala dónde mirar: no justifica excluir datos.
rango <- range(c(maap_30$date, magee_30$date))
serie <- tibble(date = seq(rango[1], rango[2], by = "30 min")) %>%
  left_join(maap_30  %>% select(date, maap  = bc),    by = "date") %>%
  left_join(magee_30 %>% select(date, magee = bc880), by = "date") %>%
  arrange(date) %>%
  mutate(
    d_maap  = maap  - lag(maap),
    d_magee = magee - lag(magee),
    dia     = as_date(if (ETIQUETA == "fin") date - 1 else date)
  )

LAGS <- -6:6
for (k in LAGS) {
  serie[[paste0("g", k)]] <- if (k >= 0) lead(serie$d_magee, k) else lag(serie$d_magee, -k)
}

cor_segura <- function(x, y, n_min) {
  ok <- !is.na(x) & !is.na(y)
  if (sum(ok) < n_min || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok])
}

desfase_en <- function(w, n_min) {
  rs <- sapply(LAGS, function(k) cor_segura(w$d_maap, w[[paste0("g", k)]], n_min))
  if (all(is.na(rs))) return(NULL)
  tibble(k_max = LAGS[which.max(rs)], r_max = round(max(rs, na.rm = TRUE), 3),
         r_k0 = round(rs[LAGS == 0], 3), n = sum(!is.na(w$d_maap) & !is.na(w$d_magee)))
}

# Por mes
desfase_mensual <- serie %>%
  mutate(mes = floor_date(dia, "month")) %>%
  group_split(mes) %>%
  map_dfr(~ { r <- desfase_en(.x, n_min = 200); if (!is.null(r)) mutate(r, mes = first(.x$mes), .before = 1) })
print(desfase_mensual, n = Inf)

# Por día (ventana móvil de 3 días)
dias <- sort(unique(serie$dia))
desfase_diario <- map_dfr(dias, function(d) {
  r <- desfase_en(serie[serie$dia >= d - 1 & serie$dia <= d + 1, ], n_min = 60)
  if (!is.null(r)) mutate(r, dia = d, .before = 1)
})

# Rachas de desfase (ventanas con señal clara)
rachas_desfase <- desfase_diario %>%
  filter(r_max >= 0.5) %>%
  mutate(racha = cumsum(k_max != lag(k_max, default = first(k_max)))) %>%
  group_by(racha, k_max) %>%
  summarise(desde = min(dia), hasta = max(dia), dias = n(),
            r_mediana = round(median(r_max), 2), .groups = "drop")
print(rachas_desfase, n = Inf)

# Rachas de ventanas con correlación baja en k = 0 (para revisión, no exclusión).
# Una racha de ventanas d1..d2 apunta a los días d1+1 .. d2-1.
dias_bajos <- desfase_diario %>%
  filter(n >= 100, r_k0 < 0.5) %>%
  arrange(dia) %>%
  mutate(racha = cumsum(c(1, diff(dia) > 1))) %>%
  group_by(racha) %>%
  summarise(
    ventanas_desde = min(dia),
    ventanas_hasta = max(dia),
    n_ventanas     = n(),
    r_k0_min       = round(min(r_k0), 2),
    k_max          = paste(sort(unique(k_max)), collapse = ","),
    .groups        = "drop"
  )
print(dias_bajos, n = Inf)

# =====================================================================
# 7. Guardado
# =====================================================================
attr(magee, "reloj")   <- REFERENCIA_RELOJ
attr(magee, "min_rep") <- MIN_REP
saveRDS(magee,    file.path(dir_salida, "magee.rds"))        # 1 min, reloj corregido, salida fija anulada
saveRDS(magee_30, file.path(dir_salida, "magee_30min.rds"))  # agregado

write.csv2(repeticion,        file.path(dir_diag, "magee_repeticion_crudo_vs_ona.csv"), row.names = FALSE)
write.csv2(eventos_reloj,     file.path(dir_diag, "magee_eventos_reloj.csv"),           row.names = FALSE)
write.csv2(cobertura_mensual, file.path(dir_diag, "magee_cobertura_mensual.csv"),       row.names = FALSE)
write.csv2(desfase_mensual,   file.path(dir_diag, "validacion_desfase_mensual.csv"),    row.names = FALSE)
write.csv2(desfase_diario,    file.path(dir_diag, "validacion_desfase_diario.csv"),     row.names = FALSE)
write.csv2(rachas_desfase,    file.path(dir_diag, "validacion_rachas_desfase.csv"),     row.names = FALSE)
write.csv2(dias_bajos,        file.path(dir_diag, "validacion_dias_bajos.csv"),         row.names = FALSE)


