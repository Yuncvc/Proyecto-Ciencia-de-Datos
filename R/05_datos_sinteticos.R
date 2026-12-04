# =====================================================================
# Datos SINTÉTICOS con la misma estructura que dat_bc.rds
# =====================================================================
# Los datos reales no se pueden publicar (acuerdo de confidencialidad).
# Este script simula un dat_bc.rds con las mismas columnas y atributos que
# produce 04_pares_maap_magee.R, para que cualquiera pueda correr los
# modelos (scripts 06 a 13) sin los datos originales.
#
# La simulación imita los rasgos que encontramos en los datos reales:
#   - AE33 (referencia) persistente a 30 min, con ciclo diario y anual
#   - MAAP = b0 + b1(t) * AE33 + ciclo diario + error AR(1)
#   - pendiente b1 que sube de ~0,76 (2022) a ~0,89 (2024): deriva
#   - error que crece con la concentración
#   - el AE33 también tiene ruido propio
#   - huecos (bloques sin par), 4 canales y dos banderas
# Con estos valores se obtiene R2 ~ 0,9, autocorrelación del residuo
# ~ 0,4 a 30 min y un ciclo diario de ~ 0,07 µg/m3, como en los datos
# reales. Los valores NO son los reales: solo imitan su forma.
#
# Salida: resultados/sinteticos/dat_bc.rds
# =====================================================================
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(lubridate)
})
source(here("R", "00_config.R"), encoding = "UTF-8")

set.seed(396)
TZ <- "Etc/GMT+4"                         # UTC-4 fijo, como en los datos reales
dir.create(DIR_SINTETICOS, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 1. Rejilla de 30 min (etiqueta "fin": el bloque 00:30 cubre 00:00-00:30)
# ---------------------------------------------------------------------
fechas <- seq(as.POSIXct("2022-01-01 00:30", tz = TZ),
              as.POSIXct("2025-01-01 00:00", tz = TZ), by = "30 min")
n      <- length(fechas)
t_ini  <- fechas - 1800                    # inicio de cada bloque
hora   <- hour(t_ini) + minute(t_ini) / 60
anio_f <- decimal_date(t_ini)              # año con decimales

# AR(1) estacionario con desviación estándar marginal sd_marg
ar1 <- function(n, phi, sd_marg) {
  e <- rnorm(n, sd = sd_marg * sqrt(1 - phi^2))
  as.numeric(stats::filter(e, phi, method = "recursive",
                           init = rnorm(1, sd = sd_marg)))
}

# ---------------------------------------------------------------------
# 2. Black carbon "verdadero" y lo que mide el AE33
# ---------------------------------------------------------------------
log_x <- log(0.17) +
  0.35 * cos(2 * pi * (anio_f - 2022.10)) +      # ciclo anual
  0.45 * cos(2 * pi * (hora - 16) / 24) +        # ciclo diario: máximo en la tarde
  ar1(n, phi = 0.97, sd_marg = 0.95)             # persistencia a 30 min
x_ver <- exp(log_x)

magee880 <- x_ver        + rnorm(n) * (0.03 + 0.05 * x_ver)   # ruido propio del AE33
magee660 <- 1.10 * x_ver + rnorm(n) * (0.03 + 0.05 * x_ver)

suavizar <- function(v, k = 5) as.numeric(stats::filter(v, rep(1 / k, k), sides = 1))
magee880_ona <- suavizar(magee880)                            # imita el ONA (suavizado)
magee660_ona <- suavizar(magee660)

# ---------------------------------------------------------------------
# 3. MAAP: recta con pendiente que cambia + ciclo diario + error AR(1)
# ---------------------------------------------------------------------
b1_t <- approx(x = c(2022.5, 2023.5, 2024.5), y = c(0.76, 0.81, 0.89),
               xout = anio_f, rule = 2)$y                       # deriva de la pendiente
ciclo  <- 0.035 * cos(2 * pi * (hora - 15.5) / 24)            # MAAP sobre la recta en la tarde
sd_err <- 0.05 + 0.12 * x_ver                                  # error que crece con la concentración
maap   <- -0.005 + b1_t * x_ver + ciclo + sd_err * ar1(n, phi = 0.4, sd_marg = 1)

# ---------------------------------------------------------------------
# 4. Huecos: tramos sin par (fallas, mantenciones, cobertura < 75 %)
# ---------------------------------------------------------------------
disponible <- rep(TRUE, n)
inicio <- sort(sample.int(n, 420))                              # ~ una falla cada 2,6 días
largo  <- pmin(round(rexp(420, rate = 1 / 30)), 48 * 5)         # 15 h en promedio, tope 5 días
for (i in seq_along(inicio)) {
  disponible[inicio[i]:min(n, inicio[i] + largo[i])] <- FALSE
}
for (k in 1:3) {                                                 # tres huecos largos (2 a 4 semanas)
  i0 <- sample.int(n - 48 * 30, 1)
  disponible[i0:(i0 + 48 * sample(14:28, 1))] <- FALSE
}

# ---------------------------------------------------------------------
# 5. Pares en formato largo (mismas columnas que 04_pares_maap_magee.R)
# ---------------------------------------------------------------------
pares <- tibble(date = fechas, maap_bc = maap,
                bc880 = magee880, bc660 = magee660,
                bc880_ona = magee880_ona, bc660_ona = magee660_ona) %>%
  filter(disponible) %>%
  mutate(
    dia      = as_date(date - 1),
    year     = year(dia),
    res_maap = case_when(date < as.POSIXct("2024-04-09 16:00", tz = TZ) ~ 30,
                         date < as.POSIXct("2024-07-23 00:00", tz = TZ) ~ 1,
                         TRUE                                            ~ 5),
    bandera  = case_when(
      dia >= as_date("2022-03-15") & dia <= as_date("2022-04-02") ~ "bloque_mar2022",
      dia >= as_date("2022-10-30") & dia <= as_date("2022-10-31") ~ "bloque_oct2022",
      TRUE ~ NA_character_)
  )

dat_bc <- pares %>%
  pivot_longer(c(bc880, bc660, bc880_ona, bc660_ona),
               names_to = "canal", values_to = "magee_raw") %>%
  filter(!is.na(magee_raw), !is.na(maap_bc)) %>%
  mutate(
    canal = factor(recode(canal, bc880 = "880", bc660 = "660",
                          bc880_ona = "880_ONA", bc660_ona = "660_ONA"),
                   levels = c("880", "660", "880_ONA", "660_ONA")),
    maap_raw = maap_bc,
    maap     = pmax(maap_raw, 0),            # truncados en 0, igual que los reales
    magee    = pmax(magee_raw, 0),
    D        = magee - maap,                 # referencia - alternativo
    M        = (magee + maap) / 2
  ) %>%
  select(date, dia, year, canal, magee, maap, D, M,
         magee_raw, maap_raw, res_maap, bandera) %>%
  arrange(canal, date)

attr(dat_bc, "etiqueta")     <- "fin"
attr(dat_bc, "reloj")        <- "sintetico"
attr(dat_bc, "truncar_cero") <- TRUE
attr(dat_bc, "banderas")     <- tibble(bandera = c("bloque_mar2022", "bloque_oct2022"))
attr(dat_bc, "sintetico")    <- TRUE

saveRDS(dat_bc, file.path(DIR_SINTETICOS, "dat_bc.rds"))

# Resumen de los datos simulados (en los datos reales: b1 = 0,80; R2 = 0,895)
d880 <- filter(dat_bc, canal == "880", is.na(bandera))
m    <- lm(maap ~ magee, data = d880)
cat("\nDatos sintéticos:", nrow(d880), "pares (880, sin banderas)",
    "| b0 =", round(coef(m)[[1]], 3), "| b1 =", round(coef(m)[[2]], 3),
    "| R2 =", round(summary(m)$r.squared, 3), "\n")
cat("Guardado en:", file.path(DIR_SINTETICOS, "dat_bc.rds"), "\n")
