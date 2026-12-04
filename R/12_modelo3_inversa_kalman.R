# =====================================================================
# Modelo 3: regresión inversa y filtro de Kalman (+ ventana móvil)
# Calibración MAAP -> Magee AE33 (Portillo 2022-2024)
# =====================================================================
# Notación del documento de métodos del profesor guía:
#   X_t = AE33 (referencia, la "verdad")       Y_t = MAAP (alternativo)
# Objetivo: estimar X_t cuando solo se conoce el MAAP.
#
# Métodos comparados (en cada mes de prueba, todos usan los mismos datos
# de entrenamiento):
#   Sin calibrar         X^_t = Y_t
#   M1 clásico           Y = b0 + b1 X + e              ->  X^ = (Y - b0) / b1
#   M2 clásico + ciclo   Y = b0 + b1 X + E_h + e        ->  X^ = (Y - b0 - E_h) / b1
#   M3a inversa          X = g0 + g1 Y + u              ->  X~ = g0 + g1 Y
#   M3b Kalman (filtro)  observación: el Modelo 1; estado: X_t = c + phi X_{t-1} + w_t
#                        usa el MAAP de ahora y el de antes
#   M3c Kalman (suav.)   lo mismo + suavizador de Rauch-Tung-Striebel:
#                        usa también el MAAP de después (calibración retrospectiva)
#
# El filtro mezcla dos estimaciones (Proposición 3 del documento):
#   m_t = (1 - w_t) * a_t + w_t * X^cl_t
#   a_t   = lo que predice la dinámica a partir del instante anterior
#   X^cl_t = el estimador clásico (Modelo 1) con el MAAP de ahora
#   w_t   = peso del MAAP, alto si el MAAP es preciso frente a la dinámica
#
# Validación: se deja fuera un MES completo (por la memoria del error, un
# bloque suelto "filtraría" información de sus vecinos):
#   bloques   (A) se entrena con todos los demás meses (buffer de 1 día)
#   recursiva (B) se entrena solo con el pasado
#   movil     (C) se entrena solo con los últimos VENTANA_MESES meses
#
# Ejecutar en UTF-8:  source("R/12_modelo3_inversa_kalman.R", encoding = "UTF-8")
# REQUISITO: dat_bc.rds (04_pares_maap_magee.R o 05_datos_sinteticos.R).
# Salidas:   resultados/<reales|sinteticos>/modelo3/<conjunto>/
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
# 1. Parámetros
# =====================================================================
EXCLUIR_BANDERAS <- TRUE            # igual que en los Modelos 1 y 2
CANALES          <- c("880", "880_ONA", "660", "660_ONA")
CANAL_PRINCIPAL  <- "880"           # el que va al informe y a las figuras
PERIODO          <- 48              # bloques de 30 min por día
BUFFER_BLOQUES   <- PERIODO         # (A) bloques descartados a cada lado del mes de prueba
MESES_INICIALES  <- 12              # (B, C) meses de historia antes del primer mes de prueba
MIN_PRUEBA       <- 5 * PERIODO     # pares mínimos para usar un mes como prueba
VENTANA_MESES    <- 3               # (C) largo de la ventana móvil
VENTANAS_BARRIDO <- c(1, 2, 3, 6, 12)
MIN_PARES_DIA    <- 36              # pares mínimos (75 %) para un promedio diario
KALMAN_CON_CICLO <- FALSE           # TRUE: la observación del filtro usa el Modelo 2

conjunto <- if (EXCLUIR_BANDERAS) "sin_banderas" else "todos"
ruta_out <- file.path(DIR_RES, "modelo3", conjunto)
dir.create(ruta_out, recursive = TRUE, showWarnings = FALSE)

# =====================================================================
# 2. Datos: pares y rejilla regular de 30 min por canal
# =====================================================================
dat_bc <- readRDS(file.path(DIR_RES, "dat_bc.rds"))
ETIQUETA <- attr(dat_bc, "etiqueta")
if (is.null(ETIQUETA)) stop("dat_bc.rds no trae el atributo 'etiqueta'")
DESFASE_INI <- if (ETIQUETA == "fin") 1800 else 0     # segundos: fecha -> inicio del bloque

preparar_canal <- function(can) {
  d <- dat_bc %>%
    filter(as.character(canal) == can, is.finite(magee), is.finite(maap))
  if (EXCLUIR_BANDERAS) d <- filter(d, is.na(bandera))
  d <- d %>% select(date, magee, maap) %>% arrange(date)
  stopifnot(!anyDuplicated(d$date), all(as.numeric(d$date) %% 1800 == 0))

  # Rejilla completa: el filtro avanza bloque a bloque, también por los huecos
  g <- d %>%
    complete(date = seq(min(date), max(date), by = "30 min")) %>%
    arrange(date) %>%
    mutate(t_ini  = date - DESFASE_INI,                    # inicio del bloque
           dia    = as_date(t_ini),
           ym     = as_date(floor_date(t_ini, "month")),
           bloque = hour(t_ini) * 2 + minute(t_ini) %/% 30) %>%   # media hora del día, 0..47
    select(-t_ini)

  list(canal = can, rejilla = g, pares = filter(g, !is.na(magee), !is.na(maap)))
}

# =====================================================================
# 3. Ajustes: reciben los pares de entrenamiento y devuelven una lista
# =====================================================================
ajustar_nada <- function(tr) list()

# Modelo 1 (directo): maap = b0 + b1 * magee
ajustar_m1 <- function(tr) {
  m <- lm(maap ~ magee, data = tr)
  list(b0 = coef(m)[[1]], b1 = coef(m)[[2]], E = rep(0, PERIODO), s2 = sigma(m)^2)
}

# Modelo 2 (directo + ciclo diario), estimación conjunta con 48 indicadoras
ajustar_m2 <- function(tr) {
  tr$f_bloque <- factor(tr$bloque, levels = 0:(PERIODO - 1))
  m  <- lm(maap ~ magee + f_bloque, data = tr)
  co <- coef(m)
  e  <- c(0, unname(co[-(1:2)]))              # efecto de cada media hora respecto de la primera
  e[is.na(e)] <- 0                            # media hora sin datos en el entrenamiento
  list(b0 = co[[1]] + mean(e), b1 = co[[2]], E = e - mean(e), s2 = sigma(m)^2)
}

# Modelo 3a (inverso): magee = g0 + g1 * maap
ajustar_inversa <- function(tr) {
  m <- lm(magee ~ maap, data = tr)
  list(g0 = coef(m)[[1]], g1 = coef(m)[[2]], s2 = sigma(m)^2,
       r2 = summary(m)$r.squared)
}

# Dinámica de la referencia: AR(1)  X_t = c + phi X_{t-1} + w_t,
# estimado con los pares cuyo par anterior está exactamente 30 min antes
ajustar_ar1 <- function(tr) {
  tr      <- arrange(tr, date)
  x       <- tr$magee
  x_ant   <- c(NA, head(x, -1))
  seguido <- c(FALSE, diff(as.numeric(tr$date)) == 1800)
  m   <- lm(x[seguido] ~ x_ant[seguido])
  phi <- coef(m)[[2]]
  if (phi >= 0.999) {                           # no debería pasar: se fuerza estacionariedad
    warning("phi estimado = ", round(phi, 4), ": se usa 0,999")
    phi <- 0.999
  }
  cc <- mean(x[seguido]) - phi * mean(x_ant[seguido])
  list(cc = cc, phi = phi, tau2 = sigma(m)^2,
       mu = cc / (1 - phi),                     # media de largo plazo
       s2x = sigma(m)^2 / (1 - phi^2))          # varianza de largo plazo
}

# Modelo 3b/3c: observación (Modelo 1 o 2) + dinámica AR(1), en dos etapas
ajustar_kalman <- function(tr) {
  c(if (KALMAN_CON_CICLO) ajustar_m2(tr) else ajustar_m1(tr), ajustar_ar1(tr))
}

# =====================================================================
# 4. Filtro de Kalman y suavizador RTS
# =====================================================================
# y      : MAAP en cada bloque de una rejilla regular (NA = sin dato)
# bloque : media hora del día (0..47), para el ciclo E_h si se usa
# ini    : list(x, k) = último AE33 conocido, k bloques antes del primer
#          bloque; NULL = se parte de la media y la varianza de largo plazo
kalman <- function(f, y, bloque, ini = NULL, suavizar = FALSE) {
  n  <- length(y)
  z0 <- f$b0 + f$E[bloque + 1]                 # parte fija de la observación
  a <- R <- m <- C <- w <- numeric(n)
  m_ant <- if (is.null(ini)) f$mu  else ini$x
  C_ant <- if (is.null(ini)) f$s2x else 0
  for (t in seq_len(n)) {
    k <- if (t == 1 && !is.null(ini)) ini$k else 1   # bloques desde el estado anterior
    # 1) Predicción: lo que dice la dinámica antes de mirar el MAAP
    a[t] <- f$mu + f$phi^k * (m_ant - f$mu)
    R[t] <- f$phi^(2 * k) * C_ant + f$s2x * (1 - f$phi^(2 * k))
    if (is.na(y[t])) {
      # Sin MAAP en este bloque: queda la predicción
      m[t] <- a[t]; C[t] <- R[t]; w[t] <- 0
    } else {
      # 2) Actualización: promedio ponderado entre la predicción y el
      #    estimador clásico de este instante (Proposición 3)
      x_cl <- (y[t] - z0[t]) / f$b1
      w[t] <- f$b1^2 * R[t] / (f$b1^2 * R[t] + f$s2)  # peso del MAAP
      m[t] <- (1 - w[t]) * a[t] + w[t] * x_cl
      C[t] <- (1 - w[t]) * R[t]
    }
    m_ant <- m[t]; C_ant <- C[t]
  }
  if (!suavizar) return(list(x = m, var = C, w = w))

  # 3) Suavizador RTS: recorre hacia atrás y corrige cada estimación con
  #    lo que se midió después
  s <- m; S <- C
  if (n > 1) {
    for (t in (n - 1):1) {
      J    <- f$phi * C[t] / R[t + 1]
      s[t] <- m[t] + J * (s[t + 1] - a[t + 1])
      S[t] <- C[t] + J^2 * (S[t + 1] - R[t + 1])
    }
  }
  list(x = s, var = S, w = w)
}

# Peso del MAAP y desviación estándar del filtro en régimen estacionario
# (con MAAP disponible en todos los bloques)
kalman_estacionario <- function(f) {
  C <- f$s2x
  for (i in 1:500) {
    R <- f$phi^2 * C + f$tau2
    w <- f$b1^2 * R / (f$b1^2 * R + f$s2)
    C <- (1 - w) * R
  }
  c(w = w, sd = sqrt(C))
}

# Prueba: en una serie corta con huecos, el filtro y el suavizador deben
# coincidir con la distribución condicional gaussiana exacta, calculada
# con matrices (media y varianza de X dado todo el MAAP observado)
probar_kalman <- function() {
  f   <- list(b0 = 0.02, b1 = 0.8, s2 = 0.01, E = rep(0, PERIODO),
              phi = 0.9, mu = 0.3, s2x = 0.04)
  n   <- 30
  y   <- 0.3 + 0.2 * sin(1:n)
  y[c(6, 7, 18)] <- NA                               # huecos
  ini <- list(x = 0.5, k = 3)                        # último AE33 conocido, 3 bloques antes
  s   <- (1:n) - 1 + ini$k                           # bloques desde ese AE33
  media <- f$mu + f$phi^s * (ini$x - f$mu)
  Sigma <- outer(1:n, 1:n, function(i, j) {
    f$phi^abs(s[i] - s[j]) * f$s2x * (1 - f$phi^(2 * pmin(s[i], s[j])))
  })
  obs <- !is.na(y)
  H   <- f$b1 * diag(n)[obs, , drop = FALSE]
  K   <- Sigma %*% t(H) %*% solve(H %*% Sigma %*% t(H) + f$s2 * diag(sum(obs)))
  media_post <- as.vector(media + K %*% (y[obs] - f$b0 - H %*% media))
  var_post   <- diag(Sigma - K %*% H %*% Sigma)
  k <- kalman(f, y, rep(0, n), ini, suavizar = TRUE)
  max(abs(k$x - media_post), abs(k$var - var_post))
}
err_kalman <- probar_kalman()
if (err_kalman > 1e-8) stop("El filtro no coincide con la solución exacta (", signif(err_kalman, 3), ")")
message("Prueba del filtro: coincide con la solución exacta (diferencia máxima ",
        signif(err_kalman, 2), ")")

# =====================================================================
# 5. Calibración: de la rejilla de prueba (MAAP) a una estimación del AE33
#    Cada función devuelve x (estimación) y sd (su desviación estándar)
# =====================================================================
cal_nada <- function(f, g, ini) list(x = g$maap, sd = rep(NA_real_, nrow(g)))

cal_clasico <- function(f, g, ini) {
  list(x  = (g$maap - f$b0 - f$E[g$bloque + 1]) / f$b1,
       sd = rep(sqrt(f$s2) / abs(f$b1), nrow(g)))
}

cal_inversa <- function(f, g, ini) {
  list(x = f$g0 + f$g1 * g$maap, sd = rep(sqrt(f$s2), nrow(g)))
}

cal_kalman_filtro <- function(f, g, ini) {
  k <- kalman(f, g$maap, g$bloque, ini)
  list(x = k$x, sd = sqrt(k$var))
}

cal_kalman_suav <- function(f, g, ini) {
  k <- kalman(f, g$maap, g$bloque, ini, suavizar = TRUE)
  list(x = k$x, sd = sqrt(k$var))
}

AJUSTES <- list(nada = ajustar_nada, m1 = ajustar_m1, m2 = ajustar_m2,
                inversa = ajustar_inversa, kalman = ajustar_kalman)

METODOS <- list(
  "Sin calibrar"        = list(ajuste = "nada",    calibrar = cal_nada),
  "M1 clásico"          = list(ajuste = "m1",      calibrar = cal_clasico),
  "M2 clásico + ciclo"  = list(ajuste = "m2",      calibrar = cal_clasico),
  "M3a inversa"         = list(ajuste = "inversa", calibrar = cal_inversa),
  "M3b Kalman (filtro)" = list(ajuste = "kalman",  calibrar = cal_kalman_filtro),
  "M3c Kalman (suav.)"  = list(ajuste = "kalman",  calibrar = cal_kalman_suav)
)
METODOS_BARRIDO <- METODOS[c("M1 clásico", "M3a inversa", "M3b Kalman (filtro)")]

# =====================================================================
# 6. Métricas (se evalúan solo donde hay par AE33-MAAP)
# =====================================================================
ccc <- function(x, y) {
  mx <- mean(x); my <- mean(y)
  2 * mean((x - mx) * (y - my)) / (mean((x - mx)^2) + mean((y - my)^2) + (mx - my)^2)
}

metricas <- function(g, out) {
  ok   <- !is.na(g$magee) & !is.na(g$maap)
  x    <- g$magee[ok]; xh <- out$x[ok]; s <- out$sd[ok]
  D    <- x - xh                                  # error: AE33 - calibrado
  alto <- x >= quantile(x, 0.9)                   # 10 % más alto del mes
  z    <- D / s                                   # error estandarizado
  diario <- tibble(dia = g$dia[ok], x = x, xh = xh) %>%
    group_by(dia) %>%
    filter(n() >= MIN_PARES_DIA) %>%
    summarise(x = mean(x), xh = mean(xh), .groups = "drop")
  tibble(n           = sum(ok),
         sesgo       = mean(D),
         rmse        = sqrt(mean(D^2)),
         mae         = mean(abs(D)),
         ccc         = ccc(x, xh),
         sesgo_alto  = mean(D[alto]),
         n_dias      = nrow(diario),
         rmse_dia    = if (nrow(diario) > 0) sqrt(mean((diario$x - diario$xh)^2)) else NA_real_,
         cobertura95 = mean(abs(z) <= qnorm(0.975)),
         sd_z        = sd(z))
}

# =====================================================================
# 7. Validación cruzada por meses
# =====================================================================
validar <- function(a, esquema, W = VENTANA_MESES, metodos = METODOS, guardar_pred = FALSE) {
  p <- a$pares; g <- a$rejilla
  meses <- p %>% count(ym) %>% filter(n >= MIN_PRUEBA) %>% pull(ym)
  if (esquema != "bloques") meses <- meses[meses >= min(p$ym) %m+% months(MESES_INICIALES)]
  buffer <- BUFFER_BLOQUES * 1800
  ajustes_usados <- unique(map_chr(metodos, "ajuste"))

  res <- map(seq_along(meses), function(i) {
    mm   <- meses[i]
    g_te <- filter(g, ym == mm)
    t0   <- min(g_te$date); t1 <- max(g_te$date)
    tr <- switch(esquema,
                 bloques   = filter(p, date < t0 - buffer | date > t1 + buffer),
                 recursiva = filter(p, ym < mm),
                 movil     = filter(p, ym < mm, ym >= mm %m-% months(W)))
    if (nrow(tr) < 2 * PERIODO) {               # ventana corta que cae en un hueco largo
      message("  ", format(mm, "%Y-%m"), ": solo ", nrow(tr), " pares de entrenamiento, se omite")
      return(NULL)
    }

    # Punto de partida del filtro: último AE33 conocido antes del mes
    previo <- p %>% filter(date < t0) %>% slice_max(date, n = 1)
    ini <- if (nrow(previo) == 1) {
      list(x = previo$magee,
           k = as.numeric(difftime(t0, previo$date, units = "secs")) / 1800)
    } else NULL

    fits    <- map(AJUSTES[ajustes_usados], ~ .x(tr))
    salidas <- map(metodos, ~ .x$calibrar(fits[[.x$ajuste]], g_te, ini))

    met <- imap_dfr(salidas, ~ bind_cols(
      tibble(canal = a$canal, esquema = esquema, ventana = W, mes_prueba = mm,
             n_entrena = nrow(tr), metodo = .y),
      metricas(g_te, .x)))

    pred <- NULL
    if (guardar_pred) {
      ok   <- !is.na(g_te$magee) & !is.na(g_te$maap)
      pred <- imap_dfr(salidas, ~ tibble(
        canal = a$canal, esquema = esquema, metodo = .y,
        date = g_te$date[ok], dia = g_te$dia[ok],
        magee = g_te$magee[ok], maap = g_te$maap[ok],
        x = .x$x[ok], sd = .x$sd[ok]))
    }
    list(met = met, pred = pred)
  })
  list(met = map_dfr(res, "met"), pred = map_dfr(res, "pred"))
}

canales <- map(set_names(CANALES), preparar_canal)

cv <- list(met = NULL, pred = NULL)
for (can in CANALES) {
  for (esq in c("bloques", "recursiva", "movil")) {
    message("Validación: canal ", can, ", esquema ", esq, " ...")
    r <- validar(canales[[can]], esq, guardar_pred = (can == CANAL_PRINCIPAL))
    cv$met  <- bind_rows(cv$met, r$met)
    cv$pred <- bind_rows(cv$pred, r$pred)
  }
}

message("Barrido del largo de la ventana móvil (", CANAL_PRINCIPAL, ") ...")
barrido <- map_dfr(VENTANAS_BARRIDO, function(W) {
  validar(canales[[CANAL_PRINCIPAL]], "movil", W = W, metodos = METODOS_BARRIDO)$met
})

# Resumen ponderado por el número de pares de cada mes de prueba
resumir <- function(met, ...) {
  met %>%
    group_by(canal, esquema, metodo, ...) %>%
    summarise(meses       = n(),
              n_prueba    = sum(n),
              rmse        = sqrt(weighted.mean(rmse^2, n)),
              mae         = weighted.mean(mae, n),
              sesgo       = weighted.mean(sesgo, n),
              sesgo_alto  = weighted.mean(sesgo_alto, n),
              ccc         = weighted.mean(ccc, n),
              rmse_dia    = sqrt(weighted.mean(rmse_dia^2, n_dias, na.rm = TRUE)),
              cobertura95 = weighted.mean(cobertura95, n),
              sd_z        = sqrt(weighted.mean(sd_z^2, n)),
              .groups = "drop") %>%
    mutate(metodo  = factor(metodo, levels = names(METODOS)),
           esquema = factor(esquema, levels = c("bloques", "recursiva", "movil"))) %>%
    arrange(canal, esquema, metodo)
}

cv_resumen    <- resumir(cv$met)
barrido_res   <- resumir(barrido, ventana)

cat("\n==== Validación cruzada: resumen (", conjunto, ") ====\n", sep = "")
cv_resumen %>%
  filter(canal == CANAL_PRINCIPAL) %>%
  select(esquema, metodo, rmse, sesgo, sesgo_alto, rmse_dia, cobertura95) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  print(n = Inf, width = Inf)

# =====================================================================
# 8. Parámetros con todos los datos (para interpretar)
# =====================================================================
parametros <- imap_dfr(canales, function(a, can) {
  f   <- ajustar_kalman(a$pares)
  inv <- ajustar_inversa(a$pares)
  est <- kalman_estacionario(f)
  tibble(canal = can, n_pares = nrow(a$pares),
         b0 = f$b0, b1 = f$b1, sigma = sqrt(f$s2),
         g0 = inv$g0, g1 = inv$g1, r2 = inv$r2,
         phi = f$phi, tau = sqrt(f$tau2), mu = f$mu, sd_x = sqrt(f$s2x),
         omega_kalman = est[["w"]],
         sd_clasico   = sqrt(f$s2) / abs(f$b1),   # "piso" del estimador clásico
         sd_kalman    = est[["sd"]])
})
cat("\nParámetros (todo el período):\n")
print(mutate(parametros, across(where(is.numeric), ~ round(.x, 4))), width = Inf)

# =====================================================================
# 9. Figuras (canal principal)
# =====================================================================
COL_SERIE <- c("AE33 (referencia)"   = "#191919",
               "M1 clásico"          = "#f47230",
               "M3a inversa"         = "#00b894",
               "M3b Kalman (filtro)" = "#257de0")
ETIQ_ESQUEMA <- c(bloques   = "A · un mes fuera",
                  recursiva = "B · solo el pasado",
                  movil     = paste0("C · últimos ", VENTANA_MESES, " meses"))
fmt3 <- function(x) formatC(x, format = "f", digits = 3, decimal.mark = ",")
tema <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        legend.position = "top")
guardar <- function(p, nombre, w = 8, h = 4.5) {
  ggsave(file.path(ruta_out, nombre), p, width = w, height = h, dpi = 300, bg = "white")
}
pares_cp <- canales[[CANAL_PRINCIPAL]]$pares
pred_cp  <- cv$pred

# --- 9.1 Dispersión MAAP vs AE33 (el problema) ---------------------------
par_cp <- filter(parametros, canal == CANAL_PRINCIPAL)
p_disp <- ggplot(pares_cp, aes(magee, maap)) +
  geom_bin2d(bins = 90) +
  scale_fill_gradient(low = "#cce3fd", high = "#0e3d7e", trans = "log10", name = "pares") +
  geom_abline(intercept = 0, slope = 1, colour = "#666666", linewidth = 0.5) +
  geom_abline(intercept = par_cp$b0, slope = par_cp$b1, colour = "#f47230", linewidth = 0.9) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.6, colour = "#666666", size = 3.8,
           label = "gris: y = x  ·  naranja: recta del Modelo 1") +
  coord_equal() +
  labs(title = "El MAAP mide menos que el AE33",
       subtitle = paste0(format(nrow(pares_cp), big.mark = ".", decimal.mark = ","), " pares de 30 min · ",
                         CANAL_PRINCIPAL, " nm"),
       x = "AE33 (µg/m³)", y = "MAAP (µg/m³)") +
  tema + theme(legend.position = "right")
guardar(p_disp, "dispersion.png", w = 7, h = 5.2)

# --- 9.2 RMSE por método y esquema ----------------------------------------
f_rmse <- cv_resumen %>%
  filter(canal == CANAL_PRINCIPAL) %>%
  group_by(esquema) %>%
  mutate(mejor = rmse == min(rmse)) %>%
  ungroup() %>%
  mutate(esquema = factor(ETIQ_ESQUEMA[as.character(esquema)], levels = ETIQ_ESQUEMA),
         metodo  = fct_rev(metodo))
p_rmse <- ggplot(f_rmse, aes(rmse, metodo, fill = mejor)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = fmt3(rmse)), hjust = -0.15, size = 3.5, colour = "#191919") +
  scale_fill_manual(values = c(`TRUE` = "#257de0", `FALSE` = "#b8b8b8"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  facet_wrap(~ esquema, nrow = 1) +
  labs(title = "Error de calibración fuera de muestra",
       subtitle = "RMSE de AE33 − MAAP calibrado (µg/m³) · azul: el menor de cada esquema",
       x = "RMSE (µg/m³)", y = NULL) +
  tema + theme(panel.grid.major.y = element_blank())
guardar(p_rmse, "rmse_metodos.png", w = 9, h = 4.2)

# --- 9.3 Una semana calibrada (esquema B: uso real) -----------------------
pred_b <- filter(pred_cp, esquema == "recursiva")
semanas <- pred_b %>%
  filter(metodo == "M1 clásico") %>%
  mutate(semana = floor_date(dia, "week", week_start = 1)) %>%
  count(semana)
sem <- semanas %>% filter(n == max(n)) %>% slice_max(semana, n = 1) %>% pull(semana)

f_sem <- pred_b %>%
  filter(dia >= sem, dia < sem + 7, metodo %in% c("M1 clásico", "M3b Kalman (filtro)"))
f_sem <- bind_rows(
  f_sem %>% filter(metodo == "M1 clásico") %>%
    transmute(date, serie = "AE33 (referencia)", valor = magee),
  f_sem %>% transmute(date, serie = as.character(metodo), valor = x)
) %>%
  complete(serie, date = seq(min(date), max(date), by = "30 min")) %>%   # NA corta la línea en los huecos
  mutate(serie = factor(serie, levels = c("AE33 (referencia)", "M1 clásico", "M3b Kalman (filtro)")))
p_sem <- ggplot(f_sem, aes(date, valor, colour = serie)) +
  geom_line(linewidth = 0.55, na.rm = TRUE) +
  scale_colour_manual(values = COL_SERIE, name = NULL) +
  scale_x_datetime(date_breaks = "1 day", date_labels = "%d/%m") +
  labs(title = "Una semana calibrada con el pasado (esquema B)",
       subtitle = "El filtro de Kalman sigue al AE33 con menos ruido que la recta",
       x = NULL, y = "Black carbon (µg/m³)") +
  tema
guardar(p_sem, "semana_ejemplo.png", w = 9, h = 4.2)

# --- 9.4 Sesgo según el nivel de concentración (contracción) --------------
f_curva <- pred_cp %>%
  filter(esquema == "bloques", metodo %in% names(METODOS_BARRIDO)) %>%
  group_by(metodo) %>%
  mutate(tramo = ntile(magee, 20)) %>%
  group_by(metodo, tramo) %>%
  summarise(ae33 = mean(magee), sesgo = mean(magee - x), .groups = "drop") %>%
  mutate(metodo = factor(metodo, levels = names(METODOS_BARRIDO)))
p_curva <- ggplot(f_curva, aes(ae33, sesgo, colour = metodo)) +
  geom_hline(yintercept = 0, colour = "#666666", linewidth = 0.4) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = COL_SERIE, name = NULL) +
  scale_x_sqrt() +
  labs(title = "La regresión inversa subestima los valores altos",
       subtitle = "Sesgo (AE33 − calibrado) por tramo de concentración (20 tramos, esquema A)",
       x = "AE33 promedio del tramo (µg/m³, escala raíz cuadrada)", y = "Sesgo (µg/m³)") +
  tema
guardar(p_curva, "sesgo_por_nivel.png", w = 8, h = 4.5)

# --- 9.5 Largo de la ventana de entrenamiento (deriva) --------------------
f_vent <- bind_rows(
  barrido_res %>%
    filter(canal == CANAL_PRINCIPAL) %>%
    transmute(metodo, ventana = as.character(ventana), rmse, sesgo),
  cv_resumen %>%
    filter(canal == CANAL_PRINCIPAL, esquema == "recursiva",
           metodo %in% names(METODOS_BARRIDO)) %>%
    transmute(metodo, ventana = "todo", rmse, sesgo)
) %>%
  mutate(ventana = factor(ventana, levels = c(as.character(VENTANAS_BARRIDO), "todo")),
         metodo  = factor(as.character(metodo), levels = names(METODOS_BARRIDO)))
p_vent <- ggplot(f_vent, aes(ventana, rmse, colour = metodo, group = metodo)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.4) +
  scale_colour_manual(values = COL_SERIE, name = NULL) +
  labs(title = "Recalibrar con datos recientes reduce el error",
       subtitle = "Esquema C: se entrena con los últimos W meses ('todo' = esquema B)",
       x = "Meses de entrenamiento (W)", y = "RMSE (µg/m³)") +
  tema
guardar(p_vent, "ventana_movil.png", w = 8, h = 4.5)

# --- 9.6 Sesgo mes a mes: pasado completo vs ventana móvil ----------------
f_sesgo <- cv$met %>%
  filter(canal == CANAL_PRINCIPAL, metodo == "M1 clásico",
         esquema %in% c("recursiva", "movil")) %>%
  mutate(esquema = factor(ETIQ_ESQUEMA[esquema], levels = ETIQ_ESQUEMA[c("recursiva", "movil")]))
p_sesgo <- ggplot(f_sesgo, aes(mes_prueba, sesgo, colour = esquema)) +
  geom_hline(yintercept = 0, colour = "#666666", linewidth = 0.4) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = c("#9c9c9c", "#191919"), name = NULL) +
  scale_x_date(date_breaks = "3 months", date_labels = "%m/%Y") +
  labs(title = "La deriva aparece como sesgo cuando se calibra con todo el pasado",
       subtitle = "Modelo 1: sesgo (AE33 − calibrado) en cada mes de prueba",
       x = NULL, y = "Sesgo (µg/m³)") +
  tema
guardar(p_sesgo, "sesgo_mensual.png", w = 9, h = 4.2)

# --- 9.7 ¿El error estandarizado es N(0,1)? -------------------------------
set.seed(396)
f_qq <- pred_cp %>%
  filter(esquema == "bloques", metodo %in% names(METODOS_BARRIDO)) %>%
  mutate(z = (magee - x) / sd) %>%
  group_by(metodo) %>%
  slice_sample(n = 5000) %>%
  ungroup() %>%
  mutate(metodo = factor(metodo, levels = names(METODOS_BARRIDO)))
p_qq <- ggplot(f_qq, aes(sample = z, colour = metodo)) +
  geom_abline(intercept = 0, slope = 1, colour = "#666666", linewidth = 0.4) +
  stat_qq(size = 0.6, alpha = 0.5) +
  scale_colour_manual(values = COL_SERIE, guide = "none") +
  facet_wrap(~ metodo, nrow = 1) +
  coord_cartesian(xlim = c(-4, 4), ylim = c(-8, 8)) +
  labs(title = "Error estandarizado vs N(0,1)",
       subtitle = "z = (AE33 − calibrado) / sd estimada · esquema A · muestra de 5.000 pares",
       x = "Cuantil teórico N(0,1)", y = "Cuantil observado") +
  tema
guardar(p_qq, "qq_error_estandarizado.png", w = 9, h = 3.8)

# =====================================================================
# 10. Guardado
# =====================================================================
write.csv2(cv$met,      file.path(ruta_out, "cv_por_mes_m3.csv"),     row.names = FALSE)
write.csv2(cv_resumen,  file.path(ruta_out, "cv_resumen_m3.csv"),     row.names = FALSE)
write.csv2(barrido_res, file.path(ruta_out, "barrido_ventana.csv"),   row.names = FALSE)
write.csv2(parametros,  file.path(ruta_out, "parametros_kalman.csv"), row.names = FALSE)

saveRDS(list(cv_resumen = cv_resumen, barrido = barrido_res, parametros = parametros,
             sintetico = USAR_SINTETICOS, canal = CANAL_PRINCIPAL,
             ventana = VENTANA_MESES, semana_ejemplo = sem, conjunto = conjunto),
        file.path(ruta_out, "resumen_m3.rds"))

cat("\nResultados en:", ruta_out, "\n")
