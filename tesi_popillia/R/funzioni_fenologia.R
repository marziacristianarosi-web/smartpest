# =============================================================================
# Funzioni per il calcolo dei gradi-giorno (GDD) e della fenologia
# =============================================================================

# Gradi-giorno con il metodo della media modificata:
# Tmax limitata alla soglia superiore, Tmin alla soglia inferiore; GDD = max(0, media - soglia inferiore).
# Accetta vettori o matrici (stesse dimensioni).
gdd_giornalieri <- function(tmin, tmax, base = 10, upper = 30) {
  tx <- pmin(tmax, upper)
  tn <- pmax(tmin, base)
  pmax((tx + tn) / 2 - base, 0)
}

# Gradi-giorno cumulati lungo l'anno. 'm' e' una matrice celle x 365 di GDD giornalieri;
# l'accumulo parte dal giorno 'inizio' (DOY).
gdd_cumulati <- function(m, inizio = 1) {
  if (inizio > 1) m[, seq_len(inizio - 1)] <- 0
  t(apply(m, 1, cumsum))
}

# Primo giorno dell'anno (DOY) in cui i GDD cumulati raggiungono la soglia (NA se non raggiunta)
doy_soglia <- function(cum, soglia) {
  d <- rowSums(cum < soglia) + 1
  d[d > ncol(cum)] <- NA
  d[is.na(cum[, ncol(cum)])] <- NA
  d
}

# Interpolazione di 12 medie mensili in 365 valori giornalieri (spline periodica).
# L'interpolazione e' lineare nei dati, quindi si calcola una volta sola la matrice dei pesi W (365 x 12);
# i valori giornalieri di una matrice M (celle x 12) sono M %*% t(W).
giorni_mese <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
pesi_interpolazione <- function() {
  metà <- cumsum(giorni_mese) - giorni_mese / 2
  x <- c(metà - 365, metà, metà + 365)
  sapply(1:12, function(i) {
    y <- numeric(36); y[c(i, i + 12, i + 24)] <- 1
    spline(x, y, xout = 1:365, method = "natural")$y
  })
}
mensili_a_giornalieri <- function(M) M %*% t(pesi_interpolazione())

# Giorni di sovrapposizione tra due finestre [a1, a2] e [b1, b2] (DOY, vettori)
sovrapposizione <- function(a1, a2, b1, b2) pmax(0, pmin(a2, b2) - pmax(a1, b1) + 1)

# Etichetta di data italiana a partire dal DOY (anno non bisestile)
mesi_it <- c("gen", "feb", "mar", "apr", "mag", "giu", "lug", "ago", "set", "ott", "nov", "dic")
etichetta_doy <- function(doy) {
  d <- as.Date(doy - 1, origin = "2001-01-01")
  paste(as.integer(format(d, "%d")), mesi_it[as.integer(format(d, "%m"))])
}

# -----------------------------------------------------------------------------
# Uso con dati giornalieri reali (stazione o griglia ERA5-Land / E-OBS):
# 'dati' e' un data.frame con colonne  data (Date), tmin, tmax  (°C) per UN punto e piu' anni.
# Restituisce, per ogni anno, il DOY di raggiungimento di ciascuna soglia di GDD.
fenologia_da_serie <- function(dati, soglie, base = 10, upper = 30, inizio = 1) {
  dati$anno <- as.integer(format(dati$data, "%Y"))
  dati$doy  <- as.integer(format(dati$data, "%j"))
  dati$gdd  <- gdd_giornalieri(dati$tmin, dati$tmax, base, upper)
  do.call(rbind, lapply(split(dati, dati$anno), function(a) {
    a <- a[order(a$doy), ]
    a$gdd[a$doy < inizio] <- 0
    cum <- cumsum(a$gdd)
    r <- sapply(soglie, function(s) { i <- which(cum >= s)[1]; if (is.na(i)) NA else a$doy[i] })
    data.frame(anno = a$anno[1], t(r))
  }))
}
