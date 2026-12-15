#!/usr/bin/env Rscript
# =============================================================================
# Modulo fenologico a gradi-giorno: volo degli adulti di Popillia japonica
# e sovrapposizione con le fasi fenologiche della vite in Toscana
#
# Versione CLIMATOLOGICA: usa le temperature mensili medie WorldClim 2.1 (1970-2000),
# interpolate a valori giornalieri. Descrive il calendario "medio" e le differenze
# spaziali, non la variabilita' tra anni. Con serie giornaliere reali (ERA5-Land,
# E-OBS, stazioni SIR) si usa fenologia_da_serie() in funzioni_fenologia.R.
#
# Esecuzione: LC_ALL=C.UTF-8 Rscript R/02_fenologia_gradi_giorno.R  (da tesi_popillia/)
# =============================================================================
suppressPackageStartupMessages({ library(terra); library(dplyr); library(ggplot2) })
source("R/funzioni_fenologia.R")
dir.create("output", showWarnings = FALSE); dir.create("output/figure", showWarnings = FALSE)

# ---- Parametri ---------------------------------------------------------------
pf <- read.csv("dati/parametri_fenologici.csv", fileEncoding = "UTF-8")
par <- setNames(as.numeric(pf$valore), pf$parametro)
vite <- read.csv("dati/parametri_vite.csv", fileEncoding = "UTF-8")

# ---- Clima mensile, Nord e Centro Italia -----------------------------------------
estensione <- ext(6, 14, 42, 47.5)
carica <- function(v) crop(rast(sprintf("dati/raw/worldclim/wc2.1_2.5m_%s_%02d.tif", v, 1:12)), estensione)
tmin <- carica("tmin"); tmax <- carica("tmax")
giornaliere <- function(r) mensili_a_giornalieri(values(r))
tn <- giornaliere(tmin); tx <- giornaliere(tmax)
gdd <- gdd_giornalieri(tn, tx, par["soglia_inferiore"], par["soglia_superiore"])
cum <- gdd_cumulati(gdd, par["inizio_accumulo"])
base_r <- tmin[[1]]
cat(sprintf("Celle: %d; GDD annui (base %g) in Toscana centrale (Chianti): %.0f\n",
            ncell(base_r), par["soglia_inferiore"], cum[cellFromXY(base_r, cbind(11.25, 43.47)), 365]))

# ---- Calibrazione sul volo osservato (GBIF, Nord Italia) ---------------------------
occ <- read.csv("dati/raw/gbif_italia.csv")
occ <- occ %>% filter(!is.na(year), !is.na(month), !is.na(day), year >= 2014, month %in% 5:10) %>%
  mutate(doy = as.integer(format(as.Date(sprintf("%d-%02d-%02d", year, month, day)), "%j")),
         cella = cellFromXY(base_r, cbind(decimalLongitude, decimalLatitude))) %>%
  filter(!is.na(cella), !is.na(cum[cella, 365]))
occ$gdd_oss <- cum[cbind(occ$cella, occ$doy)]
q <- c(par["percentile_inizio_volo"], par["percentile_picco_volo"], par["percentile_fine_volo"])
soglie_volo <- setNames(quantile(occ$gdd_oss, q, na.rm = TRUE), c("inizio", "picco", "fine"))
cat(sprintf("\nOsservazioni usate per la calibrazione: %d\n", nrow(occ)))
cat("Soglie GDD del volo (percentili delle osservazioni):\n"); print(round(soglie_volo))
cat("DOY osservato (percentili 10-50-90):", quantile(occ$doy, q), "\n")

# Verifica: il modello spiega le differenze spaziali di data osservata?
occ$doy_prev <- doy_soglia(cum[occ$cella, , drop = FALSE], soglie_volo["picco"])
ok <- !is.na(occ$doy_prev)
verifica <- data.frame(
  n = sum(ok), correlazione_spearman = cor(occ$doy[ok], occ$doy_prev[ok], method = "spearman"),
  errore_medio_assoluto_modello = mean(abs(occ$doy[ok] - occ$doy_prev[ok])),
  errore_medio_assoluto_costante = mean(abs(occ$doy[ok] - median(occ$doy[ok]))))
cat("\nVerifica sulle osservazioni:\n"); print(verifica)
write.csv(verifica, "output/fenologia_verifica_osservazioni.csv", row.names = FALSE)
write.csv(data.frame(fase = names(soglie_volo), gdd = round(soglie_volo)), "output/fenologia_soglie_volo.csv", row.names = FALSE)

# ---- Fasi della vite: soglie GDD calibrate sulle date di riferimento ---------------
soglie_vite <- sapply(seq_len(nrow(vite)), function(i)
  cum[cellFromXY(base_r, cbind(vite$lon[i], vite$lat[i])), vite$doy_riferimento[i]])
names(soglie_vite) <- vite$stadio
cat("\nSoglie GDD vite (da date di riferimento):\n"); print(round(soglie_vite))

# ---- Date e sovrapposizioni ----------------------------------------------------------
raster_doy <- function(v) { r <- rast(base_r); values(r) <- v; r }
volo_i <- doy_soglia(cum, soglie_volo["inizio"]); volo_p <- doy_soglia(cum, soglie_volo["picco"])
volo_f <- doy_soglia(cum, soglie_volo["fine"])
fiorit <- doy_soglia(cum, soglie_vite["fioritura"]); invai <- doy_soglia(cum, soglie_vite["invaiatura"])
vendem <- doy_soglia(cum, soglie_vite["vendemmia"])

ris <- rast(list(raster_doy(volo_i), raster_doy(volo_p), raster_doy(volo_f),
                 raster_doy(fiorit), raster_doy(invai), raster_doy(vendem),
                 raster_doy(sovrapposizione(volo_i, volo_f, fiorit, vendem)),
                 raster_doy(sovrapposizione(volo_i, volo_f, invai, vendem)),
                 raster_doy(volo_f - vendem)))
names(ris) <- c("volo_inizio", "volo_picco", "volo_fine", "fioritura", "invaiatura", "vendemmia",
                "sovrapp_fioritura_vendemmia", "sovrapp_invaiatura_vendemmia", "fine_volo_dopo_vendemmia")
bbox_toscana <- ext(9.68, 12.37, 42.24, 44.47)
writeRaster(crop(ris, bbox_toscana), "output/fenologia_toscana_bbox.tif", overwrite = TRUE)

# ---- Tabella per i punti di riferimento -------------------------------------------------
rif <- data.frame(
  luogo = c("Novara (area infestata)", "Chianti Classico", "San Gimignano", "Montalcino", "Montepulciano",
            "Bolgheri", "Carmignano", "Colline Lucchesi", "Rufina-Pomino", "Scansano (Maremma)"),
  lon = c(8.62, 11.25, 11.04, 11.49, 11.78, 10.60, 11.00, 10.55, 11.50, 11.32),
  lat = c(45.45, 43.47, 43.47, 43.05, 43.10, 43.22, 43.80, 43.85, 43.85, 42.68))
v <- extract(ris, rif[, c("lon", "lat")])[, -1]
tab <- cbind(rif, v)
for (n in c("volo_inizio", "volo_picco", "volo_fine", "fioritura", "invaiatura", "vendemmia"))
  tab[[paste0(n, "_data")]] <- etichetta_doy(tab[[n]])
tab$GDD_annui <- cum[cellFromXY(base_r, as.matrix(rif[, c("lon", "lat")])), 365]
write.csv(tab, "output/fenologia_punti_riferimento.csv", row.names = FALSE)
print(tab[, c("luogo", "volo_inizio_data", "volo_picco_data", "volo_fine_data", "invaiatura_data",
              "vendemmia_data", "sovrapp_invaiatura_vendemmia", "fine_volo_dopo_vendemmia", "GDD_annui")])

# ---- Figure --------------------------------------------------------------------------------
tema <- theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
tosc <- crop(ris, bbox_toscana)
mappa <- function(strato, titolo, nome, etichette_data = FALSE, legenda = "Giorni") {
  d <- as.data.frame(tosc[[strato]], xy = TRUE, na.rm = TRUE); names(d)[3] <- "v"
  g <- ggplot(d, aes(x, y, fill = v)) + geom_raster() + coord_equal() + labs(title = titolo, x = NULL, y = NULL,
         caption = "Calendario climatico medio (WorldClim 2.1, 1970-2000); soglie provvisorie") + tema
  g <- if (etichette_data) g + scale_fill_viridis_c(option = "C", name = legenda, labels = etichetta_doy, direction = -1)
       else g + scale_fill_viridis_c(option = "C", name = legenda, direction = -1)
  ggsave(sprintf("output/figure/%s.png", nome), g, width = 7, height = 6,
         device = function(filename, width, height, ...) png(filename, width = width, height = height, units = "in", res = 200, type = "cairo"))
}
mappa("volo_picco", "Data mediana stimata del volo di Popillia japonica", "fenologia_volo_picco", TRUE, "Data")
mappa("sovrapp_invaiatura_vendemmia", "Giorni di volo durante invaiatura-vendemmia", "fenologia_sovrapposizione_maturazione")

g <- tab %>% transmute(luogo, volo_i = volo_inizio, volo_f = volo_fine, mat_i = invaiatura, mat_f = vendemmia) %>%
  mutate(luogo = factor(luogo, levels = rev(luogo))) %>%
  ggplot(aes(y = luogo)) +
  geom_segment(aes(x = volo_i, xend = volo_f, yend = luogo, colour = "Volo adulti"), linewidth = 4, alpha = .85, lineend = "butt",
               position = position_nudge(y = .15)) +
  geom_segment(aes(x = mat_i, xend = mat_f, yend = luogo, colour = "Invaiatura-vendemmia"), linewidth = 4, alpha = .85, lineend = "butt",
               position = position_nudge(y = -.15)) +
  scale_x_continuous(breaks = c(152, 182, 213, 244, 274), labels = c("1 giu", "1 lug", "1 ago", "1 set", "1 ott"), limits = c(140, 290)) +
  scale_colour_manual(values = c("Volo adulti" = "#c2410c", "Invaiatura-vendemmia" = "#6d28d9"), name = NULL) +
  labs(title = "Volo degli adulti e maturazione dell'uva", x = NULL, y = NULL,
       caption = "Soglie fenologiche provvisorie: da sostituire con dati reali") + tema + theme(legend.position = "bottom")
ggsave("output/figure/fenologia_calendario_siti.png", g, width = 8, height = 5,
       device = function(filename, width, height, ...) png(filename, width = width, height = height, units = "in", res = 200, type = "cairo"))
cat("\nFatto. Risultati in output/\n")
