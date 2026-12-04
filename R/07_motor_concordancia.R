# Librería de análisis de concordancia para black carbon:
#   referencia  = Magee AE33
#   alternativo = MAAP
#
# Adaptación directa del motor GRIMM–TOPAS. Cambios respecto del original:
#   - Argumentos renombrados: (grimm, topas) -> (magee, maap).
#   - Convención de signo alineada con dat_bc:
#       diff = magee - maap   (referencia - alternativo; D > 0: Magee mide más)
#     (en GRIMM–TOPAS era alternativo - referencia).
#   - Cook sobre la regresión por el origen maap ~ magee + 0 (alternativo ~ referencia).
#   - ccc_ic_bloques(): block_len por defecto 48 (1 día de bloques de 30 min) y
#     estadístico con ccc_lin() (misma fórmula que epi.ccc, mucho más rápida).
#
# Filosofía (igual que antes):
#   - rho_c de Lin + IC vía Fisher-z + C_b se delega en epiR::epi.ccc()
#   - Bland-Altman y probabilidad de acuerdo se calculan a mano
#   - Outliers por distancia de Cook sobre regresión por el origen
#
# Dependencias: epiR (obligatoria), boot (IC por bloques)
#   install.packages(c("epiR", "boot"))   # una sola vez
# ============================================================

library(epiR)
library(boot)


# ------------------------------------------------------------
# 0) CCC de Lin "a mano" (idéntica a epi.ccc: varianzas con 1/n)
# ------------------------------------------------------------
# Se usa dentro del bootstrap: epi.ccc() calcula muchas cosas extra por
# réplica y con ~40.000 pares se vuelve lento.
ccc_lin <- function(x, y) {
  n  <- length(x)
  mx <- mean(x); my <- mean(y)
  sx2 <- sum((x - mx)^2) / n
  sy2 <- sum((y - my)^2) / n
  sxy <- sum((x - mx) * (y - my)) / n
  2 * sxy / (sx2 + sy2 + (mx - my)^2)
}


# ------------------------------------------------------------
# 1) CONCORDANCIA DE UN PAR
# ------------------------------------------------------------
# Convención de signo:
#   diff  = magee - maap      (referencia - alternativo) = D de dat_bc
#   media = (magee + maap)/2  = M de dat_bc
#
# Argumentos:
#   magee, maap : vectores numéricos (mismo largo)
#   deltas      : grilla de tolerancias c para la curva PoA.
#                 Si NULL, se construye automáticamente.
#   ci_method   : "z-transform" (Fisher, recomendado) o "asymptotic"
#   conf        : nivel de confianza (0.95 por defecto)
#
# Devuelve una lista con: n, ccc, ba, ba_puntos, poa, cook, datos
concordancia_par <- function(magee, maap,
                             deltas    = NULL,
                             ci_method = c("z-transform", "asymptotic"),
                             conf      = 0.95) {

  ci_method <- match.arg(ci_method)

  #-----------------------------------------------------------------------------
  # limpieza mínima: solo pares completos y finitos
  ok <- is.finite(magee) & is.finite(maap)
  r  <- magee[ok]
  a  <- maap[ok]
  n  <- length(r)
  if (n < 3L) stop("Menos de 3 pares completos: no se puede estimar la CCC.")

  #-----------------------------------------------------------------------------
  # CCC DE LIN con IC y descomposición
  fit      <- epiR::epi.ccc(r, a, ci = ci_method, conf.level = conf)
  rho_c    <- as.numeric(fit$rho.c[1, "est"])
  rho_c_lo <- as.numeric(fit$rho.c[1, "lower"])
  rho_c_hi <- as.numeric(fit$rho.c[1, "upper"])
  C_b      <- as.numeric(fit$C.b)   # exactitud (bias-correction factor)
  rho      <- cor(r, a)             # precisión (Pearson)
  check    <- rho_c - rho * C_b     # identidad de Lin: debe dar ~ 0

  #-----------------------------------------------------------------------------
  # BLAND-ALTMAN (definición, a mano)
  d      <- r - a
  m      <- (r + a) / 2
  bias   <- mean(d)
  sd_d   <- sd(d)
  z      <- qnorm(1 - (1 - conf) / 2)   # ~1.96 para 95%
  loa_lo <- bias - z * sd_d
  loa_hi <- bias + z * sd_d

  #-----------------------------------------------------------------------------
  # PROBABILIDAD DE ACUERDO como CURVA sobre grilla de tolerancias
  if (is.null(deltas)) {
    d_max  <- stats::quantile(abs(d), 0.99, names = FALSE)
    deltas <- seq(0, d_max, length.out = 60L)
  }
  poa <- data.frame(
    delta    = deltas,
    # empírica: proporción de |diff| <= delta (sin supuestos)
    poa_emp  = vapply(deltas, function(c) mean(abs(d) <= c), numeric(1)),
    # modelo normal: P(|D| <= delta) con D ~ N(bias, sd_d^2)
    poa_norm = vapply(deltas, function(c)
      pnorm((c - bias) / sd_d) - pnorm((-c - bias) / sd_d),
      numeric(1))
  )

  #-----------------------------------------------------------------------------
  # OUTLIERS POR DISTANCIA DE COOK sobre regresión por el origen (maap ~ magee + 0)
  fit_lm      <- lm(a ~ r + 0)
  cook        <- cooks.distance(fit_lm)
  flag_cook1  <- cook > 1                 # umbral principal
  flag_cook4n <- cook > 4 / n             # umbral secundario

  list(
    n   = n,
    ccc = data.frame(rho_c = rho_c, lower = rho_c_lo, upper = rho_c_hi,
                     rho = rho, C_b = C_b, check = check),
    ba  = data.frame(bias = bias, sd_diff = sd_d,
                     loa_lo = loa_lo, loa_hi = loa_hi, z = z),
    ba_puntos = data.frame(media = m, diff = d),
    poa  = poa,
    cook = data.frame(idx = which(ok), cook = cook,
                      flag_cook1 = flag_cook1, flag_cook4n = flag_cook4n),
    datos = data.frame(magee = r, maap = a, diff = d, media = m)
  )
}


# ------------------------------------------------------------
# 2) CONCORDANCIA QUITANDO OUTLIERS  (reutiliza el mismo motor)
# ------------------------------------------------------------
# umbral: "cook1" (Cook > 1, recomendado) o "cook4n" (4/n, comparación)
# Devuelve lo mismo que concordancia_par() + $eliminados (índices removidos).
concordancia_sin_outliers <- function(magee, maap,
                                      umbral = c("cook1", "cook4n"),
                                      ...) {
  umbral <- match.arg(umbral)
  base   <- concordancia_par(magee, maap, ...)
  quitar <- if (umbral == "cook1") base$cook$flag_cook1 else base$cook$flag_cook4n

  keep_idx <- base$cook$idx[!quitar]        # índices (escala original) a conservar
  res      <- concordancia_par(magee[keep_idx], maap[keep_idx], ...)
  res$eliminados <- base$cook$idx[quitar]
  res
}


# ------------------------------------------------------------
# 3) IC de rho_c CORREGIDO POR AUTOCORRELACIÓN (bootstrap por bloques)
# ------------------------------------------------------------
# El IC de epi.ccc (Fisher-z) supone pares iid. A 30 min los datos están
# autocorrelacionados -> ese IC es demasiado angosto. tsboot remuestrea
# bloques contiguos y respeta la dependencia serial.
#   block_len = 48 -> bloques de 1 día (48 obs de 30 min).
# Ojo: tsboot trabaja sobre la secuencia de pares ordenada por fecha; si hay
# huecos largos, un bloque puede cruzar un hueco. Para un análisis preliminar
# es aceptable; conviene revisar la sensibilidad a block_len.
ccc_ic_bloques <- function(magee, maap,
                           block_len = 48L, R = 1000L,
                           conf = 0.95, seed = 123) {
  ok    <- is.finite(magee) & is.finite(maap)
  pares <- cbind(magee[ok], maap[ok])

  est_ccc <- function(z) ccc_lin(z[, 1], z[, 2])

  set.seed(seed)
  bo <- boot::tsboot(pares, statistic = est_ccc, R = R,
                     l = block_len, sim = "fixed")
  a  <- (1 - conf) / 2
  data.frame(
    rho_c     = est_ccc(pares),
    lower     = as.numeric(quantile(bo$t, a,     na.rm = TRUE)),
    upper     = as.numeric(quantile(bo$t, 1 - a, na.rm = TRUE)),
    block_len = block_len,
    R         = R,
    metodo    = sprintf("bootstrap bloques (l=%d, R=%d)", block_len, R)
  )
}


# ============================================================
# EJEMPLO DE USO (con dat_bc en formato largo)
# ------------------------------------------------------------
# sub <- subset(dat_bc, canal == "880" & is.na(bandera))
# res <- concordancia_par(sub$magee, sub$maap)
#
# res$ccc         # rho_c, IC Fisher, rho (Pearson), C_b y el check de la identidad
# res$ba          # sesgo y límites de acuerdo (D = Magee - MAAP)
# head(res$poa)   # curva de probabilidad de acuerdo (emp y normal)
#
# ccc_ic_bloques(sub$magee, sub$maap, block_len = 48)   # IC con autocorrelación (opcional)
# ============================================================
