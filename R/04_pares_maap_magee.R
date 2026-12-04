# =====================================================================
# Pares MAAP-Magee (Portillo 2022-2024) a 30 min, formato largo
# =====================================================================
# Análogo a dat.rds de GRIMM-TOPAS: la columna "canal" cumple el papel de
# "fraction".
#   canal "880"      -> análisis principal (eBC operacional)
#   canal "660"      -> sensibilidad (longitud de onda más cercana a 637 nm)
#   canal "880_ONA", "660_ONA" -> sensibilidad (Magee suavizado)
# Magee es el instrumento de REFERENCIA y MAAP el alternativo:
# D = Magee - MAAP (referencia - alternativo), M = promedio.
#
# Censura: el MAAP recortaba en 0 hasta ~jul-2023 (0 % de negativos en
# 2022; los negativos aparecen desde jul-2023). Por eso ambos instrumentos
# se truncan en 0 DESPUÉS de promediar; *_raw conserva los valores sin
# truncar para el análisis de sensibilidad.
#
# Banderas (análisis de sensibilidad, NO exclusión automática):
#   bloque_mar2022: desfase intermitente k = +1 sin evento de reloj
#   bloque_oct2022: divergencia previa a un hueco compartido
# Los picos aislados (27-ago-2022, 17-ene-2024) quedan para la etapa de
# outliers (distancia de Cook), igual que en GRIMM-TOPAS.
#
# REQUISITO: 02_generar_maap.R y 03_generar_magee.R ya corridos.
# =====================================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(here)
})
source(here("R", "00_config.R"), encoding = "UTF-8")   # rutas y origen de los datos

dir_salida <- DIR_REALES
dir_diag   <- file.path(dir_salida, "Diagnostico pares")
dir.create(dir_diag, recursive = TRUE, showWarnings = FALSE)

maap_30  <- readRDS(file.path(dir_salida, "maap_30min.rds"))
magee_30 <- readRDS(file.path(dir_salida, "magee_30min.rds"))

# Ambos deben venir con la misma convención de etiqueta y el mismo reloj
stopifnot(
  identical(attr(maap_30, "etiqueta"), attr(magee_30, "etiqueta")),
  identical(attr(maap_30, "reloj"),    attr(magee_30, "reloj"))
)
ETIQUETA <- attr(maap_30, "etiqueta")

# Truncar en 0 DESPUÉS de promediar, a ambos instrumentos (confirmar con
# el chequeo de censura de la sección 1)
TRUNCAR_CERO <- TRUE

banderas <- tribble(
  ~bandera,          ~desde,       ~hasta,       ~motivo,
  "bloque_mar2022",  "2022-03-15", "2022-04-02", "desfase intermitente k = +1 sin evento de reloj",
  "bloque_oct2022",  "2022-10-30", "2022-10-31", "divergencia previa a hueco compartido"
) %>% mutate(across(c(desde, hasta), as_date))

# =====================================================================
# 1. Chequeo de censura en cero
# =====================================================================
# Si el MAAP reporta 0 (y no negativos) a baja concentración mientras
# Magee promedia sus negativos, a baja concentración aparece una
# diferencia que no es instrumental. Truncar ambos en 0 las iguala.
maap_nat <- readRDS(file.path(dir_salida, "maap.rds"))

censura_maap <- maap_nat %>%
  filter(!is.na(bc)) %>%
  group_by(year, res_nom) %>%
  summarise(
    n        = n(),
    pct_cero = round(100 * mean(bc == 0), 2),
    pct_neg  = round(100 * mean(bc < 0), 2),
    minimo   = min(bc),
    .groups  = "drop"
  )
cat("\nMAAP a resolución nativa:\n")
print(censura_maap)

censura_30 <- bind_rows(
  maap_30  %>% filter(valido) %>% transmute(instrumento = "MAAP",  year, bc),
  magee_30 %>% filter(valido) %>% transmute(instrumento = "Magee", year, bc = bc880)
) %>%
  group_by(instrumento, year) %>%
  summarise(
    n        = n(),
    pct_cero = round(100 * mean(bc == 0, na.rm = TRUE), 2),
    pct_neg  = round(100 * mean(bc < 0,  na.rm = TRUE), 2),
    .groups  = "drop"
  )
cat("\nBloques de 30 min válidos:\n")
print(censura_30)

# =====================================================================
# 2. Pares válidos y banderas
# =====================================================================
asignar_bandera <- function(dia) {
  out <- rep(NA_character_, length(dia))
  for (i in seq_len(nrow(banderas))) {
    out[dia >= banderas$desde[i] & dia <= banderas$hasta[i]] <- banderas$bandera[i]
  }
  out
}

pares <- inner_join(
  maap_30 %>%
    filter(valido) %>%
    transmute(date, maap_bc = bc,
              res_maap = round(minutos / n_obs)),   # configuración del MAAP: 30, 5 o 1 min
  magee_30 %>%
    filter(valido) %>%
    select(date, bc880, bc660, bc880_ona, bc660_ona),
  by = "date"
) %>%
  mutate(
    dia     = as_date(if (ETIQUETA == "fin") date - 1 else date),
    year    = year(dia),
    bandera = asignar_bandera(dia)
  )

# =====================================================================
# 3. Formato largo
# =====================================================================
dat_bc <- pares %>%
  pivot_longer(c(bc880, bc660, bc880_ona, bc660_ona),
               names_to = "canal", values_to = "magee_raw") %>%
  filter(!is.na(magee_raw), !is.na(maap_bc)) %>%
  mutate(
    canal = factor(recode(canal, bc880 = "880", bc660 = "660",
                          bc880_ona = "880_ONA", bc660_ona = "660_ONA"),
                   levels = c("880", "660", "880_ONA", "660_ONA")),
    maap_raw = maap_bc,
    maap     = if (TRUNCAR_CERO) pmax(maap_raw,  0) else maap_raw,
    magee    = if (TRUNCAR_CERO) pmax(magee_raw, 0) else magee_raw,
    D        = magee - maap,              # referencia - alternativo
    M        = (magee + maap) / 2
  ) %>%
  select(date, dia, year, canal, magee, maap, D, M,
         magee_raw, maap_raw, res_maap, bandera) %>%
  arrange(canal, date)

attr(dat_bc, "etiqueta")     <- ETIQUETA
attr(dat_bc, "reloj")        <- attr(maap_30, "reloj")
attr(dat_bc, "truncar_cero") <- TRUNCAR_CERO
attr(dat_bc, "banderas")     <- banderas

# =====================================================================
# 4. Resumen
# =====================================================================
resumen_pares <- dat_bc %>%
  count(canal, year, res_maap, bandera) %>%
  pivot_wider(names_from = canal, values_from = n, values_fill = 0)
print(resumen_pares, n = Inf)

cat("\nPares canal 880:", sum(dat_bc$canal == "880"),
    "| sin bandera:", sum(dat_bc$canal == "880" & is.na(dat_bc$bandera)), "\n")

# =====================================================================
# 5. Guardado
# =====================================================================
saveRDS(dat_bc, file.path(dir_salida, "dat_bc.rds"))

write.csv2(censura_maap,  file.path(dir_diag, "censura_maap_nativo.csv"), row.names = FALSE)
write.csv2(censura_30,    file.path(dir_diag, "censura_30min.csv"),       row.names = FALSE)
write.csv2(banderas,      file.path(dir_diag, "banderas.csv"),            row.names = FALSE)
write.csv2(resumen_pares, file.path(dir_diag, "resumen_pares.csv"),       row.names = FALSE)


