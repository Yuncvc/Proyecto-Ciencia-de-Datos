# Análisis exploratorio de datos: black carbon Magee AE33 vs MAAP
# Estación Portillo, 2022–2024
# Memoria
# ---------------------------------------------------------------------
# Convenciones (heredadas de 04_pares_maap_magee.R):
#   Magee AE33 = referencia ; MAAP = alternativo
#   D = magee - maap  (D > 0: Magee mide más) ; M = (magee + maap)/2
#   Bloques de 30 min, etiqueta al fin del intervalo, UTC-4 fijo (Etc/GMT+4)
#   Unidades: ug/m3. magee/maap truncados en 0; *_raw sin truncar.
#   canal: 880 (ancla), 660, 880_ONA, 660_ONA (sensibilidad)
# ---------------------------------------------------------------------

# Librerias
pkgs <- c("tidyverse","lubridate", "here")
invisible(lapply(pkgs, library, character.only=TRUE))
source(here("R", "00_config.R"), encoding = "UTF-8")   # rutas y origen de los datos

# Rutas ---------------------------------------------------------------
ruta_datos  <- DIR_RES                                          #Donde estan los datos (rds)
ruta_res    <- DIR_RES                                          #Donde quedarán los resultados
ruta_tablas <- file.path(ruta_res, "tablas")                    #Donde guardarán las tablas
dir.create(ruta_tablas, recursive = TRUE, showWarnings = FALSE)


# Datos (ya vienen en formato largo desde 04_pares_maap_magee.R) ---------
# ---------------------------------------------------------------------
niveles_canal <- c("880", "660", "880_ONA", "660_ONA")

dat_bc <- readRDS(file.path(ruta_datos, "dat_bc.rds")) %>%
  mutate(
    canal = factor(as.character(canal), levels = niveles_canal),
    # Estación del año (hemisferio sur)
    estacion = case_when(
      month(date) %in% c(12, 1, 2) ~ "verano",
      month(date) %in% 3:5         ~ "otoño",
      month(date) %in% 6:8         ~ "invierno",
      TRUE                         ~ "primavera"
    ),
    estacion = factor(estacion, levels = c("verano", "otoño", "invierno", "primavera"))
  ) %>%
  arrange(canal, date)

# Chequeos rápidos de consistencia
stopifnot(all(!is.na(dat_bc$canal)))                         # no quedaron canales fuera de los niveles
stopifnot(!anyDuplicated(dat_bc[, c("canal", "date")]))       # un par por canal y bloque
print(count(dat_bc, canal, sin_bandera = is.na(bandera)))

# Conjunto principal = sin banderas; "todos" queda como sensibilidad
dat_conj <- bind_rows(
  dat_bc %>% filter(is.na(bandera)) %>% mutate(conjunto = "sin_banderas"),
  dat_bc                            %>% mutate(conjunto = "todos")
) %>%
  mutate(conjunto = factor(conjunto, levels = c("sin_banderas", "todos")))


# Descriptivos por canal e instrumento --------------------------------
# ---------------------------------------------------------------------
# prop_ceros importa aquí: los valores en 0 vienen de la truncación
desc <- dat_conj %>%
  pivot_longer(c(magee, maap), names_to = "instrument", values_to = "value") %>%
  group_by(conjunto, canal, instrument) %>%
  summarise(
    n          = sum(!is.na(value)),
    media      = mean(value, na.rm = TRUE),
    sd         = sd(value, na.rm = TRUE),
    mediana    = median(value, na.rm = TRUE),
    IQR        = IQR(value, na.rm = TRUE),
    min        = min(value, na.rm = TRUE),
    max        = max(value, na.rm = TRUE),
    asimetria  = moments::skewness(value, na.rm = TRUE),
    prop_ceros = mean(value == 0, na.rm = TRUE),
    .groups    = "drop"
  )

readr::write_csv2(desc, file.path(ruta_tablas, "01descriptivo.csv"))
print(desc, n = Inf)


# Descriptivos de las diferencias -------------------------------------
# ---------------------------------------------------------------------
# log(magee/maap) solo existe si ambos > 0; n_logr muestra cuántos pares quedan
desc_dif <- dat_conj %>%
  mutate(logr = if_else(magee > 0 & maap > 0, log(magee / maap), NA_real_)) %>%
  group_by(conjunto, canal) %>%
  summarise(
    n            = sum(!is.na(D)),
    media        = mean(D, na.rm = TRUE),
    sd           = sd(D, na.rm = TRUE),
    mediana      = median(D, na.rm = TRUE),
    IQR          = IQR(D, na.rm = TRUE),
    asimetria    = moments::skewness(D, na.rm = TRUE),
    curtosis     = moments::kurtosis(D, na.rm = TRUE),
    prop_D_pos   = mean(D > 0, na.rm = TRUE),          # fracción de bloques donde Magee mide más
    r_pearson    = cor(magee, maap, use = "complete.obs"),
    n_logr       = sum(!is.na(logr)),
    media_logr   = mean(logr, na.rm = TRUE),
    sd_logr      = sd(logr, na.rm = TRUE),
    .groups      = "drop"
  )

readr::write_csv2(desc_dif, file.path(ruta_tablas, "02descriptivo_dif.csv"))
print(desc_dif, n = Inf)


# Diferencias por subgrupo (solo 880, sin banderas) -------------------
# ---------------------------------------------------------------------
# ¿El sesgo cambia según la configuración del MAAP, el año o la estación?
# (res_maap = 1 min es un grupo pequeño: leerlo solo como descriptivo)
dat_880 <- dat_bc %>% filter(canal == "880", is.na(bandera))

resumen_D <- function(df) {
  df %>% summarise(
    n         = sum(!is.na(D)),
    media_D   = mean(D, na.rm = TRUE),
    sd_D      = sd(D, na.rm = TRUE),
    mediana_D = median(D, na.rm = TRUE),
    media_M   = mean(M, na.rm = TRUE),
    r_pearson = cor(magee, maap, use = "complete.obs"),
    .groups   = "drop"
  )
}

desc_sub <- bind_rows(
  dat_880 %>% group_by(nivel = as.character(res_maap)) %>% resumen_D() %>% mutate(variable = "res_maap"),
  dat_880 %>% group_by(nivel = as.character(year))     %>% resumen_D() %>% mutate(variable = "year"),
  dat_880 %>% group_by(nivel = as.character(estacion)) %>% resumen_D() %>% mutate(variable = "estacion")
) %>%
  relocate(variable)

readr::write_csv2(desc_sub, file.path(ruta_tablas, "03descriptivo_dif_subgrupos_880.csv"))
print(desc_sub, n = Inf)


# Gráficos interactivos -----------------------------------------------
# ---------------------------------------------------------------------
# Los gráficos interactivos (dygraphs y plotly) se generan con scripts
# locales que incrustan los datos en archivos HTML. No se incluyen en el
# repositorio: esos HTML contienen los datos confidenciales.


# Pendiente OLS por canal (descriptiva) -------------------------------
# ---------------------------------------------------------------------
# Ojo: OLS atenúa la pendiente porque ambos equipos miden con error;
# la pendiente para calibración se estimará después con Deming/ortogonal.
pendientes <- dat_conj %>%
  group_by(conjunto, canal) %>%
  summarise(
    modelo = list(lm(magee ~ maap)),
    .groups = "drop"
  ) %>%
  mutate(
    intercepto    = map_dbl(modelo, ~ coef(.x)[1]),
    pendiente_ols = map_dbl(modelo, ~ coef(.x)[2])
  ) %>%
  select(-modelo)

readr::write_csv2(pendientes, file.path(ruta_tablas, "04pendientes_ols.csv"))
print(pendientes)
