# =====================================================================
# Calibración MAAP -> Magee AE33 (Portillo 2022-2024): Modelo 1 (OLS)
# =====================================================================
# Para cada canal (880, 880_ONA, 660, 660_ONA):
#   1. Ajuste:     maap = b0 + b1 * magee  (alternativo sobre referencia)
#   2. Calibrado:  magee_hat = (maap - b0) / b1   (inversión, calibrar())
#   3. Diagnóstico del ajuste: residuos vs ajustados, QQ, residuos vs tiempo
#   4. Análisis de residuos (estructura no capturada): ACF/PACF,
#      periodograma, residuo medio por hora, por mes y por mes calendario,
#      y coeficientes por año (estabilidad temporal)
#   5. Comparación entre canales
#
# Notas:
#   - OLS es la línea base descriptiva: con error en ambos instrumentos la
#     pendiente queda atenuada y la inversión arrastra ese sesgo.
#   - Los errores estándar de lm() suponen residuos independientes; con la
#     autocorrelación de 30 min son demasiado chicos (se reportan solo como
#     referencia).
#   - magee y maap vienen truncados en 0 (ver 04_pares_maap_magee.R).
#   - Hora y mes se asignan por el INICIO del bloque (la etiqueta de
#     dat_bc es "fin": el bloque 00:00 cubre 23:30-24:00 del día anterior).
#
# Salidas: resultados/<reales|sinteticos>/calibracion/<conjunto>/
#   tablas en la carpeta del conjunto, figuras en una subcarpeta por canal.
#
# REQUISITO: dat_bc.rds (04_pares_maap_magee.R o 05_datos_sinteticos.R).
# =====================================================================

# =====================================================================
# 0. Paquetes
# =====================================================================
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)   # dplyr, tidyr, ggplot2, purrr (y lubridate desde 2.0)
  library(lubridate)   # explícito por si tidyverse es anterior a 2.0
  library(broom)
})
source(here("R", "00_config.R"), encoding = "UTF-8")   # rutas y origen de los datos

# =====================================================================
# 1. Parámetros y rutas
# =====================================================================
EXCLUIR_BANDERAS <- TRUE      # TRUE: excluye bloque_mar2022 / bloque_oct2022
CANALES <- c("880", "880_ONA", "660", "660_ONA")
ETIQUETA_CANAL <- c("880"     = "880 nm (crudo)",
                    "880_ONA" = "880 nm (ONA)",
                    "660"     = "660 nm (crudo)",
                    "660_ONA" = "660 nm (ONA)")
BLOQUES_DIA <- 48              # 24 h / 30 min
LAG_MAX     <- 4 * BLOQUES_DIA # ACF/PACF hasta 4 días
N_TOP_HUECOS <- 20             # huecos más largos que se imprimen

conjunto <- if (EXCLUIR_BANDERAS) "sin_banderas" else "todos"
ruta_res <- DIR_RES
ruta_out <- file.path(DIR_RES, "calibracion", conjunto)
dir.create(ruta_out, recursive = TRUE, showWarnings = FALSE)

# =====================================================================
# 2. Datos
# =====================================================================
dat_bc <- readRDS(file.path(ruta_res, "dat_bc.rds"))

ETIQUETA <- attr(dat_bc, "etiqueta")
if (is.null(ETIQUETA)) stop("dat_bc.rds no trae el atributo 'etiqueta': corre 04_pares_maap_magee.R")
DESFASE_INI <- if (ETIQUETA == "fin") minutes(30) else minutes(0)   # fecha -> inicio del bloque

# =====================================================================
# 3. Funciones
# =====================================================================

# Pares de un canal, ordenados por fecha
datos_canal <- function(can) {
  d <- dat_bc %>%
    filter(as.character(canal) == can, is.finite(magee), is.finite(maap))
  if (EXCLUIR_BANDERAS) d <- filter(d, is.na(bandera))
  d %>% select(date, magee, maap) %>% arrange(date)
}

# Lleva un par a una rejilla completa de 30 min -> donde no hay dato queda NA
a_rejilla_30 <- function(d) {
  desfase <- as.numeric(d$date) %% 1800            # toda marca en :00 o :30
  if (any(desfase != 0)) stop("Hay ", sum(desfase != 0), " marcas fuera de :00/:30")
  if (anyDuplicated(d$date)) stop("Hay marcas de tiempo duplicadas")
  d %>%
    complete(date = seq(min(date), max(date), by = "30 min")) %>%
    arrange(date)
}

# Huecos (tramos consecutivos sin par) con inicio, fin y duración
listar_huecos <- function(g) {
  falta   <- is.na(g$maap) | is.na(g$magee)
  r       <- rle(falta)
  fin_idx <- cumsum(r$lengths)
  ini_idx <- fin_idx - r$lengths + 1
  tibble(inicio = g$date[ini_idx], fin = g$date[fin_idx],
         bloques = r$lengths, es_hueco = r$values) %>%
    filter(es_hueco) %>%
    mutate(horas = bloques * 0.5) %>%
    select(-es_hueco) %>%
    arrange(desc(bloques))
}

# Calibrado por inversión de maap = b0 + b1 * magee
calibrar <- function(y, b0, b1) (y - b0) / b1

# Guardado de figuras
guardar_gg <- function(p, dir, nombre, w = 8, h = 4) {
  ggsave(file.path(dir, nombre), p, width = w, height = h, dpi = 300, bg = "white")
}
png_base <- function(archivo, expr, width = 900, height = 500) {
  png(archivo, width = width, height = height)
  on.exit(dev.off())
  force(expr)
}

# =====================================================================
# 4. Ajuste del Modelo 1 por canal
# =====================================================================
ajustar_canal <- function(can) {
  d <- datos_canal(can)
  m <- lm(maap ~ magee, data = d)
  b <- coef(m)
  
  g <- a_rejilla_30(d) %>%
    mutate(
      ajustado = b[[1]] + b[[2]] * magee,
      residuo  = maap - ajustado,                 # NA donde falta cualquiera de los dos
      magee_cal = calibrar(maap, b[[1]], b[[2]]), # MAAP llevado a escala Magee
      t_ini = date - DESFASE_INI,                 # inicio del bloque
      dia   = as_date(t_ini),
      hora  = hour(t_ini) + minute(t_ini) / 60,
      mes   = month(t_ini),
      ym    = as_date(floor_date(t_ini, "month")),
      anio  = year(t_ini)
    )
  
  # Control: los residuos de la rejilla son exactamente los del modelo
  stopifnot(isTRUE(all.equal(unname(resid(m)), g$residuo[!is.na(g$residuo)])))
  
  list(canal = can, etiqueta = unname(ETIQUETA_CANAL[[can]]),
       modelo = m, rejilla = g, huecos = listar_huecos(g))
}

ajustes <- map(set_names(CANALES), ajustar_canal)

# --- Tablas del ajuste ------------------------------------------------
tabla_coef <- imap_dfr(ajustes, function(a, can) {
  co <- tidy(a$modelo)
  gl <- glance(a$modelo)
  tibble(canal = can, n = gl$nobs,
         b0 = co$estimate[1], b1 = co$estimate[2],
         ee_b0_iid = co$std.error[1], ee_b1_iid = co$std.error[2],  # suponen independencia
         r2 = gl$r.squared, sigma = gl$sigma)
})

# Coherencia con la tendencia de Bland-Altman D = a + b M (D = magee - maap)
# Despejando: maap = -a/(1 + b/2) + (1 - b/2)/(1 + b/2) * magee
# Esa pendiente implícita queda entre las dos OLS, así que debe cumplirse
# b1 (OLS maap ~ magee) <= b1_implicito.
coherencia_DM <- imap_dfr(ajustes, function(a, can) {
  p <- a$rejilla %>% filter(!is.na(residuo)) %>%
    mutate(D = magee - maap, M = (magee + maap) / 2)
  t <- coef(lm(D ~ M, data = p))
  tibble(canal = can, a_DM = t[[1]], b_DM = t[[2]],
         b0_implicito = -t[[1]] / (1 + t[[2]] / 2),
         b1_implicito = (1 - t[[2]] / 2) / (1 + t[[2]] / 2))
}) %>%
  left_join(select(tabla_coef, canal, b0, b1), by = "canal") %>%
  mutate(coherente = b1 <= b1_implicito & sign(b0) == sign(b0_implicito))
print(coherencia_DM, width = Inf)

# Estabilidad temporal: mismo modelo ajustado por año
coef_anual <- imap_dfr(ajustes, function(a, can) {
  a$rejilla %>%
    filter(!is.na(residuo)) %>%
    group_by(anio) %>%
    group_modify(~ {
      m <- lm(maap ~ magee, data = .x)
      tibble(n = nrow(.x), b0 = coef(m)[[1]], b1 = coef(m)[[2]],
             r2 = summary(m)$r.squared)
    }) %>%
    ungroup() %>%
    mutate(canal = can, .before = 1)
})

# Cobertura de la rejilla y huecos
resumen_huecos <- imap_dfr(ajustes, function(a, can) {
  g <- a$rejilla; h <- a$huecos
  tibble(canal           = can,
         n_bloques       = nrow(g),
         n_pares         = sum(!is.na(g$residuo)),
         pct_sin_par     = 100 * mean(is.na(g$residuo)),
         n_huecos        = nrow(h),
         hueco_max_h     = if (nrow(h) > 0) max(h$horas) else 0,
         hueco_max_ini   = if (nrow(h) > 0) h$inicio[1] else as.POSIXct(NA),
         huecos_mas_1dia = sum(h$bloques > BLOQUES_DIA))
})

cat("\n==== Modelo 1: maap = b0 + b1 * magee (", conjunto, ") ====\n", sep = "")
print(tabla_coef, width = Inf)
cat("\nCoeficientes por año:\n");      print(coef_anual, n = Inf)
cat("\nCobertura y huecos:\n");        print(resumen_huecos, width = Inf)
cat("\nHuecos más largos (880):\n");   print(head(ajustes[["880"]]$huecos, N_TOP_HUECOS))


# =====================================================================
# 5. Diagnóstico del ajuste (por canal)
# =====================================================================
diagnostico_ajuste <- function(a) {
  dir <- file.path(ruta_out, a$canal)
  dir.create(dir, showWarnings = FALSE)
  r <- a$rejilla %>%
    filter(!is.na(residuo)) %>%
    mutate(res_std = residuo / sd(residuo))
  
  # --- Residuos vs ajustados (forma funcional y varianza) ---
  por_tramo <- r %>%
    mutate(tramo = ntile(ajustado, 20)) %>%
    group_by(tramo) %>%
    summarise(ajustado = median(ajustado), media = mean(residuo),
              de = sd(residuo), .groups = "drop")
  
  p1 <- ggplot(r, aes(ajustado, residuo)) +
    geom_point(alpha = 0.08, size = 0.4, colour = "grey40") +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_ribbon(data = por_tramo, aes(x = ajustado, ymin = media - de, ymax = media + de),
                inherit.aes = FALSE, fill = "#2b7bba", alpha = 0.25) +
    geom_line(data = por_tramo, aes(ajustado, media), colour = "#2b7bba", linewidth = 0.9) +
    geom_point(data = por_tramo, aes(ajustado, media), colour = "#2b7bba", size = 1.5) +
    labs(title = paste("Residuos vs. valores ajustados ·", a$etiqueta),
         subtitle = "Línea: media por tramo (20 cuantiles) · banda: ± 1 desviación estándar",
         x = "MAAP ajustado (µg/m³)", y = "Residuo (µg/m³)") +
    theme_minimal(base_size = 13)
  
  # --- QQ-plot (colas) ---
  p2 <- ggplot(r, aes(sample = res_std)) +
    stat_qq(size = 0.5, alpha = 0.3, colour = "grey30") +
    geom_abline(intercept = 0, slope = 1, colour = "#2b7bba", linewidth = 0.9) +
    labs(title = "QQ-plot de los residuos estandarizados",
         subtitle = paste0(a$etiqueta, " · línea azul: lo esperado bajo normalidad"),
         x = "Cuantil teórico N(0,1)", y = "Cuantil observado") +
    theme_minimal(base_size = 13) +
    theme(aspect.ratio = 1)
  
  # Misma figura acotada a ±6 para ver el cuerpo de la distribución
  p2z <- p2 +
    coord_cartesian(ylim = c(-6, 6)) +
    labs(subtitle = paste0(a$etiqueta, " · eje y acotado a ±6 (las colas quedan fuera)"))
  
  # --- Residuos vs tiempo (deriva y varianza no constante) ---
  #   escalones o pendiente sostenida en la línea -> deriva
  #   ancho de la nube que cambia en el tiempo   -> varianza no constante
  semanal <- r %>%
    mutate(semana = floor_date(dia, "week", week_start = 1)) %>%
    group_by(semana) %>%
    summarise(media = mean(residuo), n = n(), .groups = "drop") %>%
    filter(n >= BLOQUES_DIA)                       # al menos 1 día de datos
  
  p3 <- ggplot(r, aes(dia, residuo)) +
    geom_point(alpha = 0.08, size = 0.3, colour = "grey40") +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_line(data = semanal, aes(semana, media), colour = "#2b7bba", linewidth = 0.8) +
    scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
    labs(title = paste("Residuos vs. tiempo ·", a$etiqueta),
         subtitle = "Puntos: bloques de 30 min · línea: media semanal",
         x = NULL, y = "Residuo (µg/m³)") +
    theme_minimal(base_size = 13)
  
  p4 <- ggplot(r, aes(res_std)) +
    geom_histogram(aes(y = after_stat(density)), bins = 80, fill = "grey70", colour = "white") +
    stat_function(fun = dnorm, colour = "#2b7bba", linewidth = 0.9) +
    coord_cartesian(xlim = c(-6, 6)) +
    labs(title = paste("Histograma de residuos estandarizados ·", a$etiqueta),
         subtitle = "Curva azul: densidad N(0,1)",
         x = "Residuo estandarizado", y = "Densidad") +
    theme_minimal(base_size = 13)
  guardar_gg(p4, dir, "hist_residuos.png")
  guardar_gg(p1, dir, "res_vs_ajustados.png")
  guardar_gg(p2,  dir, "qq_residuos.png",      w = 6, h = 6.5)
  guardar_gg(p2z, dir, "qq_residuos_zoom.png", w = 6, h = 6.5)
  guardar_gg(p3, dir, "res_vs_tiempo.png")
  invisible(list(res_vs_ajustados = p1, qq = p2, qq_zoom = p2z, res_vs_tiempo = p3, hist = p4))
}

graf_diagnostico <- map(ajustes, diagnostico_ajuste)

# =====================================================================
# 6. Análisis de residuos: estructura no capturada (por canal)
# =====================================================================
analisis_residuos <- function(a) {
  dir <- file.path(ruta_out, a$canal)
  g   <- a$rejilla
  
  # --- ACF / PACF sobre la rejilla (los huecos quedan como NA) ---
  ac  <- acf(g$residuo,  lag.max = LAG_MAX, na.action = na.pass, plot = FALSE)
  pac <- pacf(g$residuo, lag.max = LAG_MAX, na.action = na.pass, plot = FALSE)
  png_base(file.path(dir, "acf_residuos.png"), {
    plot(ac, main = paste("ACF de los residuos ·", a$etiqueta, "(lag en bloques de 30 min)"))
    abline(v = BLOQUES_DIA * 1:3, col = "red", lty = 2)          # 1, 2 y 3 días
  })
  png_base(file.path(dir, "pacf_residuos.png"), {
    plot(pac, main = paste("PACF de los residuos ·", a$etiqueta, "(lag en bloques de 30 min)"))
    abline(v = BLOQUES_DIA * 1:3, col = "red", lty = 2)
  })
  
  # --- Periodograma (ciclo diario y armónicos) ---
  # (a) tramo completo más largo, sin imputar: es el que se interpreta
  ok  <- !is.na(g$residuo)
  rl  <- rle(ok)
  i   <- which.max(ifelse(rl$values, rl$lengths, 0))
  fin <- cumsum(rl$lengths)[i]
  ini <- fin - rl$lengths[i] + 1
  seg <- g$residuo[ini:fin]
  # (b) serie completa con NA en 0 (= media del residuo): solo chequeo,
  #     los huecos largos distorsionan el espectro
  res0 <- replace(g$residuo, is.na(g$residuo), 0)
  
  png_base(file.path(dir, "periodograma_residuos.png"), width = 1000, height = 700, {
    par(mfrow = c(2, 1))
    spec.pgram(ts(seg, frequency = BLOQUES_DIA), taper = 0.1, detrend = TRUE,
               main = sprintf("%s · tramo completo más largo (%.1f días, desde %s)",
                              a$etiqueta, length(seg) / BLOQUES_DIA, format(g$date[ini], "%Y-%m-%d")),
               xlab = "Ciclos por día")
    abline(v = 1:4, col = "red", lty = 2)
    spec.pgram(ts(res0, frequency = BLOQUES_DIA), taper = 0.1, detrend = TRUE,
               main = paste(a$etiqueta, "· serie completa, NA en 0 (solo chequeo)"),
               xlab = "Ciclos por día")
    abline(v = 1:4, col = "red", lty = 2)
  })
  
  # --- Residuo medio por hora del día, por mes del año y por mes calendario ---
  r <- g %>% filter(!is.na(residuo))
  por_hora <- r %>% group_by(hora) %>%
    summarise(media = mean(residuo), sd = sd(residuo), n = n(), .groups = "drop") %>%
    mutate(canal = a$canal, .before = 1)
  por_mes <- r %>% group_by(mes) %>%
    summarise(media = mean(residuo), n = n(), .groups = "drop") %>%
    mutate(canal = a$canal, .before = 1)
  por_ym <- r %>% group_by(ym) %>%
    summarise(media = mean(residuo), n = n(), .groups = "drop") %>%
    mutate(canal = a$canal, .before = 1)
  
  p_hora <- ggplot(por_hora, aes(hora, media)) +
    geom_hline(yintercept = 0, color = "grey50") +
    geom_line() + geom_point(size = 1) +
    scale_x_continuous(breaks = seq(0, 24, 3)) +
    labs(title = paste("Residuo medio por hora del día ·", a$etiqueta),
         x = "Hora de inicio del bloque (UTC-4)", y = "Residuo medio (µg/m³)") +
    theme_minimal()
  p_mes <- ggplot(por_mes, aes(mes, media)) +
    geom_hline(yintercept = 0, color = "grey50") +
    geom_col(fill = "#2980B9") +
    scale_x_continuous(breaks = 1:12) +
    labs(title = paste("Residuo medio por mes del año (2022–2024) ·", a$etiqueta),
         x = "Mes", y = "Residuo medio (µg/m³)") +
    theme_minimal()
  p_ym <- ggplot(por_ym, aes(ym, media)) +
    geom_hline(yintercept = 0, color = "grey50") +
    geom_line() + geom_point(size = 1) +
    labs(title = paste("Residuo medio por mes calendario ·", a$etiqueta),
         x = NULL, y = "Residuo medio (µg/m³)") +
    theme_minimal()
  
  guardar_gg(p_hora, dir, "residuo_por_hora.png")
  guardar_gg(p_mes,  dir, "residuo_por_mes.png")
  guardar_gg(p_ym,   dir, "residuo_por_ym.png", w = 9)
  
  list(
    por_hora = por_hora, por_mes = por_mes, por_ym = por_ym,
    graficos = list(hora = p_hora, mes = p_mes, ym = p_ym),
    resumen  = tibble(
      canal            = a$canal,
      acf_lag1         = ac$acf[2],                 # 30 min
      acf_lag_dia      = ac$acf[BLOQUES_DIA + 1],   # 24 h
      pacf_lag1        = pac$acf[1],
      tramo_largo_dias = length(seg) / BLOQUES_DIA,
      tramo_largo_ini  = g$date[ini],
      amplitud_diaria  = diff(range(por_hora$media)),  # máx - mín del ciclo horario
      rango_mensual    = diff(range(por_ym$media))      # máx - mín entre meses calendario
    )
  )
}

residuos <- map(ajustes, analisis_residuos)

# =====================================================================
# 7. Comparación entre canales
# =====================================================================
por_hora_todos <- map_dfr(residuos, "por_hora")
por_mes_todos  <- map_dfr(residuos, "por_mes")
por_ym_todos   <- map_dfr(residuos, "por_ym")

resumen_canales <- tabla_coef %>%
  select(canal, n, b0, b1, r2, sigma) %>%
  left_join(map_dfr(residuos, "resumen"), by = "canal")

cat("\nResumen por canal (ajuste + estructura de residuos):\n")
print(resumen_canales, width = Inf)

etiq <- function(x) factor(unname(ETIQUETA_CANAL[x]), levels = unname(ETIQUETA_CANAL[CANALES]))

p_hora_cmp <- ggplot(por_hora_todos, aes(hora, media, colour = etiq(canal))) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line() +
  scale_x_continuous(breaks = seq(0, 24, 3)) +
  labs(title = "Residuo medio por hora del día, por canal",
       x = "Hora de inicio del bloque (UTC-4)", y = "Residuo medio (µg/m³)", colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom")

p_ym_cmp <- ggplot(por_ym_todos, aes(ym, media, colour = etiq(canal))) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line() + geom_point(size = 0.8) +
  labs(title = "Residuo medio por mes calendario, por canal",
       x = NULL, y = "Residuo medio (µg/m³)", colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom")

p_anual_cmp <- coef_anual %>%
  pivot_longer(c(b0, b1), names_to = "coef", values_to = "valor") %>%
  ggplot(aes(factor(anio), valor, colour = etiq(canal), group = canal)) +
  geom_line() + geom_point(size = 2) +
  facet_wrap(~ coef, scales = "free_y") +
  labs(title = "Coeficientes del Modelo 1 ajustado por año",
       x = "Año", y = NULL, colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom")

guardar_gg(p_hora_cmp,  ruta_out, "cmp_residuo_por_hora.png")
guardar_gg(p_ym_cmp,    ruta_out, "cmp_residuo_por_ym.png", w = 9)
guardar_gg(p_anual_cmp, ruta_out, "cmp_coef_anual.png")
print(p_hora_cmp); print(p_ym_cmp); print(p_anual_cmp)

# =====================================================================
# 8. Guardado
# =====================================================================
write.csv2(tabla_coef,      file.path(ruta_out, "coef_modelo1.csv"),        row.names = FALSE)
write.csv2(coef_anual,      file.path(ruta_out, "coef_modelo1_anual.csv"),  row.names = FALSE)
write.csv2(resumen_huecos,  file.path(ruta_out, "resumen_huecos.csv"),      row.names = FALSE)
write.csv2(resumen_canales, file.path(ruta_out, "resumen_canales.csv"),     row.names = FALSE)
write.csv2(por_hora_todos,  file.path(ruta_out, "residuo_por_hora.csv"),    row.names = FALSE)
write.csv2(por_mes_todos,   file.path(ruta_out, "residuo_por_mes.csv"),     row.names = FALSE)
write.csv2(por_ym_todos,    file.path(ruta_out, "residuo_por_ym.csv"),      row.names = FALSE)
iwalk(ajustes, ~ write.csv2(.x$huecos, file.path(ruta_out, .y, "huecos.csv"), row.names = FALSE))

# Modelos y rejillas (con ajustado, residuo y magee_cal) para las etapas siguientes
saveRDS(map(ajustes, ~ .x[c("modelo", "rejilla", "huecos")]),
        file.path(ruta_out, "ajustes_modelo1.rds"))

cat("\nResultados en:", ruta_out, "\n")

# =====================================================================
# 9. Siguiente paso
# =====================================================================
# La dependencia temporal se aprovecha en 12_modelo3_inversa_kalman.R
# (filtro de Kalman).