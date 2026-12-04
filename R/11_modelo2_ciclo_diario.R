# =====================================================================
# Modelo 2 (descomposición): tendencia + estacionalidad diaria
# Calibración MAAP -> Magee AE33 (Portillo 2022-2024)
# =====================================================================
#   maap_t = b0 + b1 * magee_t + E_t + e_t
#   E_t: componente estacional de período 48 bloques (24 h), un valor por
#        bloque horario, con suma cero (así b0 conserva su significado).
#
# Dos formas de estimar E_t (se calculan ambas; PRINCIPAL elige cuál se
# diagnostica):
#   "conjunto": un solo OLS con 48 indicadoras horarias. b1 y E_t se
#               estiman a la vez (magee también tiene ciclo diario, así
#               que estimarlos por separado sesga ambos).
#   "etapas"  : descomposición clásica (ingenua). Primero la tendencia
#               (Modelo 1) y luego E_t = residuo medio por bloque horario.
#
# Calibrado por inversión: magee_hat = (maap - b0 - E_t) / b1
#
# Contenido:
#   4. Ajuste y tablas (coeficientes, E_t, s, R2, AIC y SIC, F estacional)
#   5. Análisis del ajuste (residuos vs ajustados, QQ, histograma, tiempo)
#   6. Análisis de residuos (ACF, PACF, periodograma, por hora y por mes)
#      comparando Modelo 1 vs Modelo 2
#   7. Validación cruzada: (A) por bloques, dejando un mes fuera;
#      (B) recursiva, ventana expandida (pseudo fuera de muestra)
#
# Ejecutar en UTF-8:  source("R/11_modelo2_ciclo_diario.R", encoding = "UTF-8")
# REQUISITO: 10_modelo1_lineal.R ya corrido con el mismo EXCLUIR_BANDERAS
#            (lee ajustes_modelo1.rds).
# =====================================================================

# =====================================================================
# 0. Paquetes
# =====================================================================
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(lubridate)
})
source(here("R", "00_config.R"), encoding = "UTF-8")   # rutas y origen de los datos

# =====================================================================
# 1. Parámetros y rutas
# =====================================================================
EXCLUIR_BANDERAS <- TRUE          # debe coincidir con el usado en 10_modelo1_lineal.R
CANALES <- c("880", "880_ONA", "660", "660_ONA")
ETIQUETA_CANAL <- c("880"     = "880 nm (crudo)",
                    "880_ONA" = "880 nm (ONA)",
                    "660"     = "660 nm (crudo)",
                    "660_ONA" = "660 nm (ONA)")
PERIODO   <- 48                   # bloques de 30 min por ciclo (24 h)
PRINCIPAL <- "conjunto"           # "conjunto" o "etapas"
LAG_MAX   <- 4 * PERIODO

# Validación cruzada
BUFFER_BLOQUES  <- PERIODO        # (A) bloques descartados del entrenamiento a cada lado del mes de prueba
MESES_INICIALES <- 12             # (B) meses calendario mínimos antes del primer mes de prueba
MIN_PRUEBA      <- 5 * PERIODO    # pares mínimos para usar un mes como prueba

conjunto <- if (EXCLUIR_BANDERAS) "sin_banderas" else "todos"
ruta_m1  <- file.path(DIR_RES, "calibracion", conjunto)
ruta_out <- file.path(ruta_m1, "modelo2")
dir.create(ruta_out, recursive = TRUE, showWarnings = FALSE)
stopifnot(PRINCIPAL %in% c("conjunto", "etapas"))

# =====================================================================
# 2. Datos (rejillas del Modelo 1)
# =====================================================================
archivo_m1 <- file.path(ruta_m1, "ajustes_modelo1.rds")
if (!file.exists(archivo_m1)) stop("Falta ", archivo_m1, ": corre 10_modelo1_lineal.R")
ajustes_m1 <- readRDS(archivo_m1)

# Rejilla completa de 30 min por canal; bloque = posición en el día (0..47)
# según la hora de INICIO del bloque
rejillas <- map(set_names(CANALES), function(can) {
  ajustes_m1[[can]]$rejilla %>%
    transmute(date, dia, ym, anio,
              bloque = as.integer(round(hora * 2)),
              magee, maap)
})

# =====================================================================
# 3. Funciones
# =====================================================================
# Todos los ajustes devuelven la misma estructura: b0, b1, E (vector de
# largo PERIODO, suma cero) y k (número de parámetros).

ajustar_m1 <- function(d) {
  co <- coef(lm(maap ~ magee, data = d))
  list(b0 = co[[1]], b1 = co[[2]], E = rep(0, PERIODO), k = 2)
}

# Modelo 2, estimación conjunta (OLS con indicadoras horarias)
ajustar_m2_conjunto <- function(d) {
  d$f_bloque <- factor(d$bloque, levels = 0:(PERIODO - 1))
  co    <- coef(lm(maap ~ magee + f_bloque, data = d))
  e_raw <- c(0, unname(co[-(1:2)]))          # efecto de cada bloque respecto del bloque 0
  e_raw[is.na(e_raw)] <- 0                   # bloque sin datos en el entrenamiento
  list(b0 = co[[1]] + mean(e_raw), b1 = co[[2]],
       E = e_raw - mean(e_raw), k = 2 + (PERIODO - 1))
}

# Modelo 2, dos etapas (descomposición clásica)
ajustar_m2_etapas <- function(d) {
  m <- lm(maap ~ magee, data = d)
  e <- tapply(resid(m), factor(d$bloque, levels = 0:(PERIODO - 1)), mean)
  e <- as.numeric(e); e[is.na(e)] <- 0
  list(b0 = coef(m)[[1]] + mean(e), b1 = coef(m)[[2]],
       E = e - mean(e), k = 2 + (PERIODO - 1))
}

sin_calibrar <- function(d) list(b0 = 0, b1 = 1, E = rep(0, PERIODO), k = 0)

predecir <- function(f, d) f$b0 + f$b1 * d$magee + f$E[d$bloque + 1]      # maap ajustado
calibrar <- function(f, d) (d$maap - f$b0 - f$E[d$bloque + 1]) / f$b1     # MAAP en escala Magee

ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  2 * mean((x - mx) * (y - my)) / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
}

# Bondad de ajuste y criterios de selección.
# AIC y SIC en la forma de Diebold (penalizan el ECM; menor es mejor):
#   AIC = exp(2k/T) * SCR/T      SIC = T^(k/T) * SCR/T
criterios <- function(y, yhat, k) {
  n <- length(y); scr <- sum((y - yhat)^2)
  tibble(n = n, k = k, scr = scr,
         sigma = sqrt(scr / (n - k)),
         r2    = 1 - scr / sum((y - mean(y))^2),
         aic   = exp(2 * k / n) * scr / n,
         sic   = n^(k / n) * scr / n)
}

guardar_gg <- function(p, dir, nombre, w = 8, h = 4) {
  ggsave(file.path(dir, nombre), p, width = w, height = h, dpi = 300, bg = "white")
}
png_base <- function(archivo, expr, width = 900, height = 500) {
  png(archivo, width = width, height = height)
  on.exit(dev.off())
  force(expr)
}
etiq <- function(x) factor(unname(ETIQUETA_CANAL[x]), levels = unname(ETIQUETA_CANAL[CANALES]))

# =====================================================================
# 4. Ajuste por canal
# =====================================================================
ajustar_canal <- function(can) {
  g <- rejillas[[can]]
  p <- filter(g, !is.na(magee), !is.na(maap))          # pares completos
  f <- list(m1 = ajustar_m1(p), conjunto = ajustar_m2_conjunto(p), etapas = ajustar_m2_etapas(p))
  f2 <- f[[PRINCIPAL]]
  
  g <- g %>%
    mutate(E         = f2$E[bloque + 1],
           ajustado  = predecir(f2, g),
           residuo   = maap - ajustado,                 # Modelo 2 (principal)
           res_m1    = maap - predecir(f$m1, g),        # Modelo 1, para comparar
           magee_cal = calibrar(f2, g))
  
  list(canal = can, etiqueta = unname(ETIQUETA_CANAL[[can]]), fits = f, rejilla = g, pares = p)
}

ajustes <- map(set_names(CANALES), ajustar_canal)

# --- Tabla de coeficientes y criterios --------------------------------
NOMBRE_MODELO <- c(m1 = "Modelo 1", conjunto = "Modelo 2 (conjunto)", etapas = "Modelo 2 (dos etapas)")

tabla_modelos <- imap_dfr(ajustes, function(a, can) {
  imap_dfr(a$fits, function(f, nom) {
    bind_cols(
      tibble(canal = can, modelo = NOMBRE_MODELO[[nom]], b0 = f$b0, b1 = f$b1,
             amplitud_E = diff(range(f$E))),
      criterios(a$pares$maap, predecir(f, a$pares), f$k)
    )
  })
})

# F de significancia de la estacionalidad (Modelo 1 vs Modelo 2 conjunto,
# modelos anidados). Supone errores independientes: con la autocorrelación
# de los residuos el valor p queda demasiado chico; es solo referencial.
prueba_F <- tabla_modelos %>%
  filter(modelo != "Modelo 2 (dos etapas)") %>%
  group_by(canal) %>%
  summarise(gl1 = PERIODO - 1,
            gl2 = n[modelo == "Modelo 2 (conjunto)"] - k[modelo == "Modelo 2 (conjunto)"],
            F   = ((scr[modelo == "Modelo 1"] - scr[modelo == "Modelo 2 (conjunto)"]) / gl1) /
              (scr[modelo == "Modelo 2 (conjunto)"] / gl2),
            p_iid = pf(F, gl1, gl2, lower.tail = FALSE),
            .groups = "drop")

# --- Componente estacional estimada -----------------------------------
tabla_E <- imap_dfr(ajustes, function(a, can) {
  tibble(canal = can, bloque = 0:(PERIODO - 1), hora = bloque / 2,
         E_conjunto = a$fits$conjunto$E, E_etapas = a$fits$etapas$E)
})

cat("\n==== Modelo 2: maap = b0 + b1 * magee + E_t (", conjunto, ") ====\n", sep = "")
print(tabla_modelos, n = Inf, width = Inf)
cat("\nF de la componente estacional (referencial):\n"); print(prueba_F)

p_E <- tabla_E %>%
  pivot_longer(c(E_conjunto, E_etapas), names_to = "estimacion", values_to = "E",
               names_prefix = "E_") %>%
  ggplot(aes(hora, E, colour = estimacion)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line() + geom_point(size = 0.8) +
  scale_x_continuous(breaks = seq(0, 24, 6)) +
  facet_wrap(~ etiq(canal)) +
  labs(title = "Componente estacional diaria estimada (E_t)",
       x = "Hora de inicio del bloque (UTC-4)", y = "E_t (µg/m³)", colour = "Estimación") +
  theme_minimal() + theme(legend.position = "bottom")
guardar_gg(p_E, ruta_out, "componente_estacional.png", h = 6)
print(p_E)

# =====================================================================
# 5. Análisis del ajuste (modelo PRINCIPAL, por canal)
# =====================================================================
diagnostico_ajuste <- function(a) {
  dir <- file.path(ruta_out, a$canal)
  dir.create(dir, showWarnings = FALSE)
  r <- a$rejilla %>% filter(!is.na(residuo)) %>% mutate(res_std = residuo / sd(residuo))
  sub <- paste0(a$etiqueta, " · ", NOMBRE_MODELO[[PRINCIPAL]])
  
  por_tramo <- r %>%
    mutate(tramo = ntile(ajustado, 20)) %>%
    group_by(tramo) %>%
    summarise(ajustado = median(ajustado), media = mean(residuo), de = sd(residuo), .groups = "drop")
  
  p1 <- ggplot(r, aes(ajustado, residuo)) +
    geom_point(alpha = 0.08, size = 0.4, colour = "grey40") +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_ribbon(data = por_tramo, aes(x = ajustado, ymin = media - de, ymax = media + de),
                inherit.aes = FALSE, fill = "#2b7bba", alpha = 0.25) +
    geom_line(data = por_tramo, aes(ajustado, media), colour = "#2b7bba", linewidth = 0.9) +
    labs(title = "Residuos vs. valores ajustados", subtitle = sub,
         x = "MAAP ajustado (µg/m³)", y = "Residuo (µg/m³)") +
    theme_minimal(base_size = 13)
  
  p2 <- ggplot(r, aes(sample = res_std)) +
    stat_qq(size = 0.5, alpha = 0.3, colour = "grey30") +
    geom_abline(intercept = 0, slope = 1, colour = "#2b7bba", linewidth = 0.9) +
    labs(title = "QQ-plot de los residuos estandarizados", subtitle = sub,
         x = "Cuantil teórico N(0,1)", y = "Cuantil observado") +
    theme_minimal(base_size = 13)
  
  p3 <- ggplot(r, aes(res_std)) +
    geom_histogram(aes(y = after_stat(density)), bins = 80, fill = "grey70", colour = "white") +
    stat_function(fun = dnorm, colour = "#2b7bba", linewidth = 0.9) +
    coord_cartesian(xlim = c(-6, 6)) +
    labs(title = "Histograma de residuos estandarizados", subtitle = paste(sub, "· curva: N(0,1)"),
         x = "Residuo estandarizado", y = "Densidad") +
    theme_minimal(base_size = 13)
  
  semanal <- r %>%
    mutate(semana = floor_date(dia, "week", week_start = 1)) %>%
    group_by(semana) %>%
    summarise(media = mean(residuo), n = n(), .groups = "drop") %>%
    filter(n >= PERIODO)
  
  p4 <- ggplot(r, aes(dia, residuo)) +
    geom_point(alpha = 0.08, size = 0.3, colour = "grey40") +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_line(data = semanal, aes(semana, media), colour = "#2b7bba", linewidth = 0.8) +
    scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
    labs(title = "Residuos vs. tiempo", subtitle = paste(sub, "· línea: media semanal"),
         x = NULL, y = "Residuo (µg/m³)") +
    theme_minimal(base_size = 13)
  
  guardar_gg(p1, dir, "res_vs_ajustados.png")
  guardar_gg(p2, dir, "qq_residuos.png", w = 6, h = 6)
  guardar_gg(p3, dir, "hist_residuos.png")
  guardar_gg(p4, dir, "res_vs_tiempo.png")
  invisible(list(p1, p2, p3, p4))
}

graf_diagnostico <- map(ajustes, diagnostico_ajuste)

# =====================================================================
# 6. Análisis de residuos: ¿qué estructura queda? (Modelo 1 vs Modelo 2)
# =====================================================================
analisis_residuos <- function(a) {
  dir <- file.path(ruta_out, a$canal)
  g   <- a$rejilla
  
  # --- ACF / PACF sobre la rejilla (huecos como NA) ---
  ac2  <- acf(g$residuo,  lag.max = LAG_MAX, na.action = na.pass, plot = FALSE)
  pac2 <- pacf(g$residuo, lag.max = LAG_MAX, na.action = na.pass, plot = FALSE)
  ac1  <- acf(g$res_m1,   lag.max = LAG_MAX, na.action = na.pass, plot = FALSE)
  
  png_base(file.path(dir, "acf_residuos.png"), {
    plot(ac2, main = paste("ACF de los residuos del Modelo 2 ·", a$etiqueta))
    lines(ac1$lag[, 1, 1] + 0.3, ac1$acf[, 1, 1], type = "h", col = "#E4897B")   # Modelo 1
    abline(v = PERIODO * 1:3, col = "red", lty = 2)
    legend("topright", c("Modelo 2", "Modelo 1"), col = c("black", "#E4897B"), lty = 1, bty = "n")
  })
  png_base(file.path(dir, "pacf_residuos.png"), {
    plot(pac2, main = paste("PACF de los residuos del Modelo 2 ·", a$etiqueta))
    abline(v = PERIODO * 1:3, col = "red", lty = 2)
  })
  
  # --- Periodograma en el tramo completo más largo ---
  ok  <- !is.na(g$residuo)
  rl  <- rle(ok)
  i   <- which.max(ifelse(rl$values, rl$lengths, 0))
  fin <- cumsum(rl$lengths)[i]
  ini <- fin - rl$lengths[i] + 1
  png_base(file.path(dir, "periodograma_residuos.png"), width = 1000, height = 700, {
    par(mfrow = c(2, 1))
    spec.pgram(ts(g$res_m1[ini:fin], frequency = PERIODO), taper = 0.1, detrend = TRUE,
               main = paste(a$etiqueta, "· Modelo 1 (tramo completo más largo)"),
               xlab = "Ciclos por día")
    abline(v = 1:4, col = "red", lty = 2)
    spec.pgram(ts(g$residuo[ini:fin], frequency = PERIODO), taper = 0.1, detrend = TRUE,
               main = paste(a$etiqueta, "· Modelo 2 (mismo tramo)"), xlab = "Ciclos por día")
    abline(v = 1:4, col = "red", lty = 2)
  })
  
  # --- Residuo medio por hora y por mes calendario ---
  r <- g %>% filter(!is.na(residuo))
  por_hora <- r %>% group_by(hora = bloque / 2) %>%
    summarise(`Modelo 1` = mean(res_m1), `Modelo 2` = mean(residuo), n = n(), .groups = "drop") %>%
    mutate(canal = a$canal, .before = 1)
  por_ym <- r %>% group_by(ym) %>%
    summarise(`Modelo 1` = mean(res_m1), `Modelo 2` = mean(residuo), n = n(), .groups = "drop") %>%
    mutate(canal = a$canal, .before = 1)
  
  p_hora <- por_hora %>%
    pivot_longer(c(`Modelo 1`, `Modelo 2`), names_to = "modelo", values_to = "media") %>%
    ggplot(aes(hora, media, colour = modelo)) +
    geom_hline(yintercept = 0, colour = "grey50") + geom_line() +
    scale_x_continuous(breaks = seq(0, 24, 3)) +
    labs(title = paste("Residuo medio por hora del día ·", a$etiqueta),
         x = "Hora de inicio del bloque (UTC-4)", y = "Residuo medio (µg/m³)", colour = NULL) +
    theme_minimal() + theme(legend.position = "bottom")
  p_ym <- por_ym %>%
    pivot_longer(c(`Modelo 1`, `Modelo 2`), names_to = "modelo", values_to = "media") %>%
    ggplot(aes(ym, media, colour = modelo)) +
    geom_hline(yintercept = 0, colour = "grey50") + geom_line() + geom_point(size = 0.8) +
    labs(title = paste("Residuo medio por mes calendario ·", a$etiqueta),
         x = NULL, y = "Residuo medio (µg/m³)", colour = NULL) +
    theme_minimal() + theme(legend.position = "bottom")
  guardar_gg(p_hora, dir, "residuo_por_hora.png")
  guardar_gg(p_ym,   dir, "residuo_por_ym.png", w = 9)
  
  list(por_hora = por_hora, por_ym = por_ym,
       resumen = tibble(
         canal = a$canal,
         modelo = c("Modelo 1", NOMBRE_MODELO[[PRINCIPAL]]),
         acf_lag1    = c(ac1$acf[2], ac2$acf[2]),
         acf_lag_dia = c(ac1$acf[PERIODO + 1], ac2$acf[PERIODO + 1]),
         amplitud_diaria_residuo = c(diff(range(por_hora$`Modelo 1`)), diff(range(por_hora$`Modelo 2`))),
         rango_mensual_residuo   = c(diff(range(por_ym$`Modelo 1`)),   diff(range(por_ym$`Modelo 2`)))
       ))
}

residuos <- map(ajustes, analisis_residuos)
resumen_residuos <- map_dfr(residuos, "resumen")
cat("\nEstructura de los residuos, Modelo 1 vs Modelo 2:\n")
print(resumen_residuos, n = Inf, width = Inf)

# =====================================================================
# 7. Validación cruzada
# =====================================================================
# Los residuos están autocorrelacionados, así que no se dejan fuera
# observaciones sueltas al azar (un vecino a 30 min "filtra" información):
# se dejan fuera MESES completos.
#   (A) Por bloques: cada mes es conjunto de prueba una vez; se entrena con
#       todos los demás, descartando BUFFER_BLOQUES a cada lado del mes.
#       Usa toda la muestra; mide qué tan bien generaliza el modelo.
#   (B) Recursiva (ventana expandida): se entrena con todo lo anterior al
#       mes de prueba y se va avanzando mes a mes. Imita el uso real
#       (calibrar el futuro con el pasado) y deja ver la deriva temporal.
# Error en dos escalas:
#   *_y   : maap observado - maap predicho
#   *_cal : magee - MAAP calibrado (la que importa para calibrar)
METODOS <- list("Sin calibrar"          = sin_calibrar,
                "Modelo 1"              = ajustar_m1,
                "Modelo 2 (conjunto)"   = ajustar_m2_conjunto,
                "Modelo 2 (dos etapas)" = ajustar_m2_etapas)

metricas <- function(f, te) {
  e_y <- te$maap - predecir(f, te)
  cal <- calibrar(f, te)
  D   <- te$magee - cal
  tibble(n = nrow(te),
         rmse_y = sqrt(mean(e_y^2)), mae_y = mean(abs(e_y)),
         sesgo_cal = mean(D), rmse_cal = sqrt(mean(D^2)), mae_cal = mean(abs(D)),
         ccc_cal = ccc(te$magee, cal))
}

validar_canal <- function(a, esquema = c("bloques", "recursiva")) {
  esquema <- match.arg(esquema)
  p     <- a$pares
  meses <- p %>% count(ym) %>% filter(n >= MIN_PRUEBA) %>% pull(ym)
  if (esquema == "recursiva") meses <- meses[meses >= min(p$ym) %m+% months(MESES_INICIALES)]
  buffer_seg <- BUFFER_BLOQUES * 1800
  
  map_dfr(meses, function(m) {
    te <- filter(p, ym == m)
    tr <- if (esquema == "bloques") {
      filter(p, date < min(te$date) - buffer_seg | date > max(te$date) + buffer_seg)
    } else {
      filter(p, ym < m)
    }
    imap_dfr(METODOS, function(ajustar, nom) {
      bind_cols(tibble(canal = a$canal, esquema = esquema, mes_prueba = m,
                       n_entrena = nrow(tr), metodo = nom),
                metricas(ajustar(tr), te))
    })
  })
}

cat("\nValidación cruzada (puede tardar un poco)...\n")
cv <- bind_rows(map_dfr(ajustes, validar_canal, esquema = "bloques"),
                map_dfr(ajustes, validar_canal, esquema = "recursiva")) %>%
  mutate(metodo = factor(metodo, levels = names(METODOS)))

# Resumen ponderado por el número de pares de cada mes de prueba
cv_resumen <- cv %>%
  group_by(canal, esquema, metodo) %>%
  summarise(meses     = n(),
            rmse_y    = sqrt(weighted.mean(rmse_y^2, n)),
            mae_y     = weighted.mean(mae_y, n),
            sesgo_cal = weighted.mean(sesgo_cal, n),
            rmse_cal  = sqrt(weighted.mean(rmse_cal^2, n)),
            mae_cal   = weighted.mean(mae_cal, n),
            ccc_cal   = weighted.mean(ccc_cal, n),
            n_prueba  = sum(n),
            .groups = "drop")

cat("\n==== Validación cruzada: resumen ====\n")
print(cv_resumen, n = Inf, width = Inf)

# Error por mes de prueba (la deriva se ve como error que crece o cambia de signo)
p_cv_mes <- cv %>%
  filter(canal == "880") %>%
  ggplot(aes(mes_prueba, rmse_cal, colour = metodo)) +
  geom_line() + geom_point(size = 0.9) +
  facet_wrap(~ esquema, ncol = 1,
             labeller = as_labeller(c(bloques = "(A) Por bloques: un mes fuera",
                                      recursiva = "(B) Recursiva: ventana expandida"))) +
  labs(title = "Validación cruzada · 880 nm (crudo)",
       subtitle = "RMSE de MAAP calibrado vs Magee en cada mes de prueba",
       x = "Mes de prueba", y = "RMSE (µg/m³)", colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom")

p_cv_sesgo <- cv %>%
  filter(canal == "880", esquema == "recursiva") %>%
  ggplot(aes(mes_prueba, sesgo_cal, colour = metodo)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line() + geom_point(size = 0.9) +
  labs(title = "Validación recursiva · 880 nm (crudo)",
       subtitle = "Sesgo de MAAP calibrado (Magee − calibrado) en cada mes de prueba",
       x = "Mes de prueba", y = "Sesgo (µg/m³)", colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom")

p_cv_res <- ggplot(cv_resumen, aes(metodo, rmse_cal, fill = esquema)) +
  geom_col(position = "dodge") +
  facet_wrap(~ etiq(canal)) +
  labs(title = "Validación cruzada: RMSE de MAAP calibrado vs Magee",
       x = NULL, y = "RMSE (µg/m³)", fill = "Esquema") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")

guardar_gg(p_cv_mes,   ruta_out, "cv_rmse_por_mes_880.png", w = 9, h = 7)
guardar_gg(p_cv_sesgo, ruta_out, "cv_sesgo_recursiva_880.png", w = 9)
guardar_gg(p_cv_res,   ruta_out, "cv_resumen.png", w = 9, h = 6)
print(p_cv_mes); print(p_cv_sesgo); print(p_cv_res)

# =====================================================================
# 8. Guardado
# =====================================================================
write.csv2(tabla_modelos,    file.path(ruta_out, "modelos_coef_criterios.csv"), row.names = FALSE)
write.csv2(prueba_F,         file.path(ruta_out, "prueba_F_estacional.csv"),    row.names = FALSE)
write.csv2(tabla_E,          file.path(ruta_out, "componente_estacional.csv"),  row.names = FALSE)
write.csv2(resumen_residuos, file.path(ruta_out, "resumen_residuos.csv"),       row.names = FALSE)
write.csv2(map_dfr(residuos, "por_hora"), file.path(ruta_out, "residuo_por_hora.csv"), row.names = FALSE)
write.csv2(map_dfr(residuos, "por_ym"),   file.path(ruta_out, "residuo_por_ym.csv"),   row.names = FALSE)
write.csv2(cv,               file.path(ruta_out, "cv_por_mes.csv"),             row.names = FALSE)
write.csv2(cv_resumen,       file.path(ruta_out, "cv_resumen.csv"),             row.names = FALSE)

saveRDS(map(ajustes, ~ .x[c("fits", "rejilla")]), file.path(ruta_out, "ajustes_modelo2.rds"))
cat("\nResultados en:", ruta_out, "\n")
