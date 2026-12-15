#!/usr/bin/env Rscript
# =============================================================================
# Fenologia di Popillia japonica ANNO PER ANNO con temperature giornaliere ERA5-Land
#
# Input : dati/raw/era5land/tmin_AAAA.nc e tmax_AAAA.nc  (python/scarica_era5land.py)
# Passi : (1) GDD cumulati per ogni anno e cella
#         (2) calibrazione delle soglie di volo sulle osservazioni GBIF con i GDD DELL'ANNO
#             dell'osservazione (piu' corretta della climatologia del modulo 02)
#         (3) date di volo per anno, medie e variabilita' tra anni, tendenza 1991-oggi
# Esecuzione: LC_ALL=C.UTF-8 Rscript R/03_fenologia_anni_era5land.R [cartella_dati]
# =============================================================================
suppressPackageStartupMessages({ library(terra); library(dplyr); library(ggplot2) })
source("R/funzioni_fenologia.R")
args <- commandArgs(trailingOnly = TRUE)
cartella <- if (length(args)) args[1] else "dati/raw/era5land"
dir.create("output", showWarnings = FALSE); dir.create("output/figure", showWarnings = FALSE)

pf <- read.csv("dati/parametri_fenologici.csv", fileEncoding = "UTF-8")
par <- setNames(as.numeric(pf$valore), pf$parametro)

anni <- sort(unique(as.integer(sub(".*_(\\d{4})\\.nc$", "\\1", list.files(cartella, "^tmin_\\d{4}\\.nc$")))))
anni <- anni[file.exists(file.path(cartella, sprintf("tmax_%d.nc", anni)))]
if (!length(anni)) stop("Nessun file tmin_AAAA.nc / tmax_AAAA.nc in ", cartella)
cat("Anni disponibili:", min(anni), "-", max(anni), "(", length(anni), ")\n")

# Legge un anno: matrice celle x 365 in gradi Celsius (il 29 febbraio e' escluso)
leggi_anno <- function(file) {
  r <- rast(file); t <- time(r)
  if (anyNA(t)) stop("Date mancanti in ", file, ": controllare il NetCDF")
  r <- r[[!(format(t, "%m-%d") == "02-29")]]
  m <- values(r); if (nrow(m) == 0 || ncol(m) != 365) stop("Attesi 365 giorni in ", file)
  if (mean(m, na.rm = TRUE) > 100) m <- m - 273.15          # Kelvin -> Celsius
  list(m = m, griglia = rast(r[[1]]))
}
cumulati <- list(); griglia <- NULL
for (a in anni) {
  tn <- leggi_anno(file.path(cartella, sprintf("tmin_%d.nc", a)))
  tx <- leggi_anno(file.path(cartella, sprintf("tmax_%d.nc", a)))
  if (is.null(griglia)) griglia <- tn$griglia
  cumulati[[as.character(a)]] <- gdd_cumulati(
    gdd_giornalieri(tn$m, tx$m, par["soglia_inferiore"], par["soglia_superiore"]), par["inizio_accumulo"])
}

# ---- Calibrazione con GDD dell'anno dell'osservazione ---------------------------------
occ <- read.csv("dati/raw/gbif_italia.csv") %>%
  filter(!is.na(year), !is.na(month), !is.na(day), year %in% anni, month %in% 5:10) %>%
  mutate(doy = as.integer(format(as.Date(sprintf("%d-%02d-%02d", year, month, day)), "%j")),
         cella = cellFromXY(griglia, cbind(decimalLongitude, decimalLatitude))) %>%
  filter(!is.na(cella))
occ$gdd_oss <- mapply(function(a, c, d) cumulati[[as.character(a)]][c, d], occ$year, occ$cella, occ$doy)
occ <- filter(occ, !is.na(gdd_oss))
q <- c(par["percentile_inizio_volo"], par["percentile_picco_volo"], par["percentile_fine_volo"])
soglie <- setNames(quantile(occ$gdd_oss, q), c("inizio", "picco", "fine"))
cat(sprintf("\nOsservazioni usate: %d. Soglie GDD del volo:\n", nrow(occ))); print(round(soglie))
occ$doy_prev <- mapply(function(a, c) doy_soglia(cumulati[[as.character(a)]][c, , drop = FALSE], soglie["picco"]), occ$year, occ$cella)
ok <- !is.na(occ$doy_prev)
verifica <- data.frame(n = sum(ok), spearman = cor(occ$doy[ok], occ$doy_prev[ok], method = "spearman"),
                       MAE_modello = mean(abs(occ$doy[ok] - occ$doy_prev[ok])),
                       MAE_costante = mean(abs(occ$doy[ok] - median(occ$doy[ok]))))
print(verifica); write.csv(verifica, "output/era5land_verifica_osservazioni.csv", row.names = FALSE)

# ---- Date di volo per anno ----------------------------------------------------------------
per_anno <- lapply(anni, function(a) sapply(soglie, function(s) doy_soglia(cumulati[[as.character(a)]], s)))
names(per_anno) <- anni
doy_stack <- function(fase) { r <- rast(griglia, nlyr = length(anni)); for (i in seq_along(anni)) values(r[[i]]) <- per_anno[[i]][, fase]; names(r) <- anni; r }
picco <- doy_stack("picco")
writeRaster(c(app(picco, mean, na.rm = TRUE), app(picco, sd, na.rm = TRUE)) |> setNames(c("picco_medio", "picco_sd")),
            "output/era5land_volo_picco_media_sd.tif", overwrite = TRUE)

rif <- data.frame(luogo = c("Novara", "Chianti Classico", "Montalcino", "Bolgheri", "Colline Lucchesi", "Scansano"),
                  lon = c(8.62, 11.25, 11.49, 10.60, 10.55, 11.32), lat = c(45.45, 43.47, 43.05, 43.22, 43.85, 42.68))
cl <- cellFromXY(griglia, as.matrix(rif[, c("lon", "lat")]))
serie <- do.call(rbind, lapply(seq_along(anni), function(i) data.frame(
  anno = anni[i], luogo = rif$luogo, volo_inizio = per_anno[[i]][cl, "inizio"], volo_picco = per_anno[[i]][cl, "picco"],
  volo_fine = per_anno[[i]][cl, "fine"], GDD_annui = cumulati[[i]][cl, 365])))
write.csv(serie, "output/era5land_serie_punti.csv", row.names = FALSE)
tend <- serie %>% group_by(luogo) %>% summarise(
  picco_medio_doy = mean(volo_picco, na.rm = TRUE), sd_anni = sd(volo_picco, na.rm = TRUE),
  tendenza_giorni_per_decennio = if (n() > 5) 10 * coef(lm(volo_picco ~ anno))[2] else NA)
print(tend); write.csv(tend, "output/era5land_tendenza.csv", row.names = FALSE)

g <- ggplot(serie, aes(anno, volo_picco, colour = luogo)) + geom_line() + geom_point(size = 1) +
  scale_y_continuous(labels = etichetta_doy) + labs(x = NULL, y = "Data mediana del volo", colour = NULL,
  title = "Data mediana stimata del volo per anno", caption = "ERA5-Land (Copernicus C3S); soglie calibrate su osservazioni GBIF") +
  theme_minimal(base_size = 12)
ggsave("output/figure/era5land_volo_per_anno.png", g, width = 8, height = 5,
       device = function(filename, width, height, ...) png(filename, width = width, height = height, units = "in", res = 200, type = "cairo"))
cat("Fatto. Generated using Copernicus Climate Change Service information 2026.\n")
