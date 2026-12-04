# =====================================================================
# Relojes de MAAP y Magee (Portillo 2022-2024)
# =====================================================================
# Cambios de reloj de 1 h detectados con la CCF diaria MAAP-Magee y
# localizados por saltos en los propios archivos (retrocesos de -59/-55
# min y huecos de +62/+64 min). Coinciden con visitas de mantención, no
# con las fechas oficiales del horario de verano.
#
# offset_h = horas que se suman a la etiqueta original para llevarla a la
# referencia común. La posición es la línea/fila DENTRO del archivo de
# ese año (así la hora repetida se separa correctamente).
#
# REFERENCIA: UTC-4, bajo la HIPÓTESIS de que ambos relojes solo estuvieron
# en UTC-3 o UTC-4. Es la única asignación consistente con los desfases
# observados, e implica que el MAAP estuvo en UTC-3 hasta el 9-abr-2024
# pese al encabezado "UTC-4". PENDIENTE: confirmar con bitácora de visitas.
# La alineación RELATIVA entre instrumentos no depende de esta hipótesis:
# cambiarla solo desplaza todas las etiquetas en la misma cantidad.
# =====================================================================

REFERENCIA_RELOJ <- "UTC-4 (hipótesis: MAAP en UTC-3 hasta 9-abr-2024)"

reloj_maap <- tibble::tribble(
  ~year, ~desde,  ~offset_h, ~nota,
  2022,  2L,      -1,        "UTC-3 (inferido)",
  2023,  2L,      -1,        "UTC-3 (inferido)",
  2024,  2L,      -1,        "UTC-3 (inferido)",
  2024,  21264L,   0,        "atraso de 1 h el 9-abr-2024 ~16:20 -> UTC-4"
)

reloj_magee <- tibble::tribble(
  ~year, ~desde,  ~offset_h, ~nota,
  2022,  1L,      -1,        "UTC-3",
  2022,  192673L,  0,        "atraso de 1 h el 14-may-2022 23:59 -> UTC-4",
  2022,  322130L, -1,        "adelanto de 1 h el 14-ago-2022 ~00:00 -> UTC-3",
  2023,  1L,      -1,        "UTC-3",
  2023,  190525L,  0,        "atraso de 1 h el 13-may-2023 23:59 -> UTC-4",
  2024,  1L,       0,        "UTC-4",
  2024,  23759L,  -1,        "adelanto de 1 h el 17-ene-2024 ~12:00 -> UTC-3"
)

# Devuelve el offset (h) de cada registro según año de archivo y posición
offset_reloj <- function(year, pos, tabla) {
  out <- rep(NA_real_, length(pos))
  for (y in unique(year)) {
    i <- year == y
    t <- tabla[tabla$year == y, ]
    t <- t[order(t$desde), ]
    if (nrow(t) == 0 || min(t$desde) > min(pos[i])) {
      stop("La tabla de reloj no cubre el inicio del año ", y)
    }
    out[i] <- t$offset_h[findInterval(pos[i], t$desde)]
  }
  out
}
