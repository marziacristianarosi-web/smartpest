#!/usr/bin/env Rscript
# =============================================================================
# Modello di idoneità climatica per Popillia japonica (ensemble di SDM)
# Tesi triennale - Viticoltura ed enologia - Regione Toscana
#
# Procedura
#   1. Presenze GBIF (Italia, Svizzera, Germania, Azzorre, Giappone, Nord America)
#   2. Sfoltimento spaziale (1 presenza per cella di 2,5')
#   3. Background in aree accessibili di ciascuna regione
#   4. Selezione di variabili bioclimatiche non collineari (|r| < 0.7)
#   5. Validazione "leave-one-region-out" (trasferibilità tra continenti)
#   6. Ensemble GLM + GAM + GBM (Random Forest valutato ma escluso)
#   7. Proiezione sull'Italia e statistiche per la Toscana
#
# Esecuzione: LC_ALL=C.UTF-8 Rscript R/01_modello_idoneita.R   (dalla cartella tesi_popillia/)
# (la codifica UTF-8 e' necessaria per gli accenti nei titoli delle figure)
# =============================================================================
suppressPackageStartupMessages({
  library(terra); library(dplyr); library(ggplot2)
  library(randomForest); library(gbm); library(mgcv); library(pROC)
})
set.seed(2026)
dir.create("output", showWarnings = FALSE)
dir.create("output/figure", showWarnings = FALSE)

# ---- 1. Dati di presenza ----------------------------------------------------
campi <- c("decimalLatitude", "decimalLongitude", "coordinateUncertaintyInMeters",
           "year", "countryCode", "basisOfRecord")
leggi <- function(f) read.csv(file.path("dati/raw", f), stringsAsFactors = FALSE)[, campi]
occ <- bind_rows(lapply(c("gbif_italia.csv", paste0("gbif_", c("US", "CA", "JP", "CH", "DE", "PT"), ".csv")), leggi))
names(occ) <- c("lat", "lon", "incertezza", "anno", "paese", "tipo")

occ <- occ %>%
  filter(!is.na(lat), !is.na(lon),
         is.na(anno) | anno >= 1990,
         is.na(incertezza) | incertezza <= 10000,            # scarta coordinate imprecise (>10 km)
         !tipo %in% c("FOSSIL_SPECIMEN", "LIVING_SPECIMEN"))

# Regioni di calibrazione e relative aree accessibili (lon_min, lon_max, lat_min, lat_max)
aree <- list(
  NordAmerica = c(-100, -60, 25, 50),
  Giappone    = c(127, 146, 30, 46),
  Europa      = c(5, 16, 43, 49),
  Azzorre     = c(-32, -24, 36, 40))
assegna <- function(lon, lat, paese) {
  r <- rep(NA_character_, length(lon))
  for (n in names(aree)) {
    a <- aree[[n]]
    ok <- lon >= a[1] & lon <= a[2] & lat >= a[3] & lat <= a[4]
    ok <- ok & switch(n, NordAmerica = paese %in% c("US", "CA"), Giappone = paese == "JP",
                      Europa = paese %in% c("IT", "CH", "DE"), Azzorre = paese == "PT")
    r[ok] <- n
  }
  r
}
occ$regione <- assegna(occ$lon, occ$lat, occ$paese)
occ <- filter(occ, !is.na(regione))

# ---- 2. Clima (WorldClim 2.1, 2,5') -------------------------------------------
candidate <- c(10, 6, 18, 12, 17, 15, 4, 5, 1, 19)       # ordine di priorità ecologica
bio <- rast(sprintf("dati/raw/worldclim/wc2.1_2.5m_bio_%d.tif", candidate))
names(bio) <- paste0("bio", candidate)

# Sfoltimento: una presenza per cella
occ$cella <- cellFromXY(bio[[1]], occ[, c("lon", "lat")])
occ <- occ %>% filter(!is.na(cella)) %>% distinct(cella, .keep_all = TRUE)
cat("Presenze dopo il filtraggio e lo sfoltimento:\n"); print(table(occ$regione))

# ---- 3. Background -------------------------------------------------------------
bg_list <- lapply(names(aree), function(n) {
  a <- aree[[n]]
  r <- crop(bio[[1]], ext(a[1], a[2], a[3], a[4]))
  p <- spatSample(r, 5000, method = "random", na.rm = TRUE, xy = TRUE)[, c("x", "y")]
  data.frame(lon = p$x, lat = p$y, regione = n)
})
bg <- bind_rows(bg_list)

dati <- bind_rows(
  data.frame(occ[, c("lon", "lat", "regione")], y = 1),
  data.frame(bg, y = 0))
clim <- extract(bio, dati[, c("lon", "lat")])
dati <- cbind(dati, clim[, -1])
dati <- dati[complete.cases(dati), ]

# ---- 4. Selezione delle variabili ---------------------------------------------
cm <- abs(cor(dati[, names(bio)]))
scelte <- character()
for (v in names(bio)) if (all(cm[v, scelte] < 0.7)) scelte <- c(scelte, v)
cat("\nVariabili selezionate:", paste(scelte, collapse = ", "), "\n")
writeLines(scelte, "output/variabili_selezionate.txt")

# ---- 5. Funzioni di modellazione ------------------------------------------------
pesi <- function(d) ifelse(d$y == 1, 1, sum(d$y == 1) / sum(d$y == 0))   # prevalenza 0,5

adatta <- function(d, vars) {
  f_glm <- as.formula(paste("y ~", paste(sprintf("poly(%s, 2)", vars), collapse = " + ")))
  f_gam <- as.formula(paste("y ~", paste(sprintf("s(%s, k = 4)", vars), collapse = " + ")))
  w <- pesi(d)
  list(
    glm = suppressWarnings(glm(f_glm, data = d, family = binomial, weights = w)),
    gam = suppressWarnings(gam(f_gam, data = d, family = binomial, weights = w)),
    rf  = randomForest(x = d[, vars], y = factor(d$y), ntree = 500, nodesize = 5,
                       sampsize = rep(min(sum(d$y == 1), sum(d$y == 0)), 2)),
    gbm = suppressWarnings(gbm(y ~ ., data = d[, c("y", vars)], distribution = "bernoulli",
                               weights = w, n.trees = 500, interaction.depth = 2,
                               shrinkage = 0.02, bag.fraction = 0.6, verbose = FALSE)))
}
prevedi <- function(m, nd, vars) {
  cbind(glm = as.numeric(predict(m$glm, nd, type = "response")),
        gam = as.numeric(predict(m$gam, nd, type = "response")),
        rf  = predict(m$rf, nd[, vars], type = "prob")[, "1"],
        gbm = predict(m$gbm, nd[, vars, drop = FALSE], n.trees = 500, type = "response"))
}
tss_max <- function(y, p) {                              # soglia che massimizza TSS
  s <- seq(0, 1, length.out = 201)
  t <- sapply(s, function(x) mean(p[y == 1] >= x) + mean(p[y == 0] < x) - 1)
  c(soglia = s[which.max(t)], tss = max(t))
}

# ---- 6. Validazione leave-one-region-out ----------------------------------------
reg <- unique(dati$regione)
metriche <- list()
for (r in reg) {
  tr <- dati[dati$regione != r, ]; te <- dati[dati$regione == r, ]
  if (sum(te$y == 1) < 20) next
  m <- adatta(tr, scelte)
  ptr <- prevedi(m, tr, scelte); pte <- prevedi(m, te, scelte)
  for (k in colnames(pte)) {
    th <- tss_max(tr$y, ptr[, k])["soglia"]
    metriche[[length(metriche) + 1]] <- data.frame(
      regione_test = r, modello = k, n_presenze = sum(te$y == 1),
      AUC = as.numeric(auc(roc(te$y, pte[, k], quiet = TRUE))),
      TSS = mean(te$y == 1 & pte[, k] >= th) / mean(te$y == 1) +
            mean(te$y == 0 & pte[, k] <  th) / mean(te$y == 0) - 1)
  }
}
metriche <- bind_rows(metriche)
write.csv(metriche, "output/validazione_leave_one_region_out.csv", row.names = FALSE)
cat("\nValidazione (media per modello):\n")
print(metriche %>% group_by(modello) %>% summarise(AUC = mean(AUC), TSS = mean(TSS)))

# ---- 7. Modello finale e proiezione sull'Italia ---------------------------------
mf <- adatta(dati, scelte)
bgp <- prevedi(mf, dati[dati$y == 0, ], scelte)
fe <- lapply(colnames(bgp), function(k) ecdf(bgp[, k])); names(fe) <- colnames(bgp)
# Il Random Forest e' escluso dall'ensemble: nella validazione tra regioni si adatta troppo ai dati di
# addestramento e non generalizza (AUC ~0,5 in Europa). Resta nelle metriche per trasparenza.
MODELLI_ENSEMBLE <- c("glm", "gam", "gbm")
ensemble <- function(nd) {
  p <- prevedi(mf, nd, scelte)
  rowMeans(sapply(MODELLI_ENSEMBLE, function(k) fe[[k]](p[, k])))   # rango rispetto al background
}
dati$ens <- ensemble(dati)
th <- tss_max(dati$y, dati$ens)
cat(sprintf("\nSoglia ensemble (max TSS): %.3f  (TSS = %.3f)\n", th["soglia"], th["tss"]))

proietta <- function(estensione) {
  r <- crop(bio[[scelte]], estensione)
  d <- as.data.frame(r, cells = TRUE, na.rm = TRUE)
  out <- rast(r[[1]]); values(out) <- NA
  out[d$cell] <- ensemble(d)
  names(out) <- "idoneita"; out
}
italia  <- proietta(ext(6, 19, 36, 48))
toscana <- crop(italia, ext(9.68, 12.37, 42.24, 44.47))
writeRaster(italia,  "output/idoneita_italia.tif",  overwrite = TRUE)
writeRaster(toscana, "output/idoneita_toscana_bbox.tif", overwrite = TRUE)

# Controllo di estrapolazione: celle toscane fuori dall'intervallo climatico di addestramento
rng <- sapply(scelte, function(v) range(dati[dati$y == 1, v]))
dt <- as.data.frame(crop(bio[[scelte]], ext(9.68, 12.37, 42.24, 44.47)), na.rm = TRUE)
fuori <- rowSums(sapply(scelte, function(v) dt[[v]] < rng[1, v] | dt[[v]] > rng[2, v])) > 0

# ---- 8. Risultati sintetici ----------------------------------------------------
vt <- values(toscana, na.rm = TRUE)[, 1]
sintesi <- data.frame(
  soglia_ensemble = th["soglia"], idoneita_media_toscana_bbox = mean(vt),
  quota_celle_sopra_soglia = mean(vt >= th["soglia"]),
  quota_celle_con_estrapolazione = mean(fuori))
write.csv(sintesi, "output/sintesi_toscana.csv", row.names = FALSE)
print(sintesi)

# Punti di riferimento (coordinate indicative, da sostituire con i dati reali dei vigneti)
rif <- data.frame(
  luogo = c("Novara (area infestata, Piemonte)", "Valle del Ticino (Lombardia)", "Langhe (Piemonte)",
            "Chianti Classico", "Montalcino", "Montepulciano", "Bolgheri", "San Gimignano",
            "Carmignano", "Colline Lucchesi", "Rufina-Pomino", "Scansano (Maremma)"),
  lon = c(8.62, 8.85, 8.03, 11.25, 11.49, 11.78, 10.60, 11.04, 11.00, 10.55, 11.50, 11.32),
  lat = c(45.45, 45.40, 44.62, 43.47, 43.05, 43.10, 43.22, 43.47, 43.80, 43.85, 43.85, 42.68))
rif$idoneita <- extract(italia, rif[, c("lon", "lat")])[, 2]
rif$sopra_soglia <- rif$idoneita >= th["soglia"]
write.csv(rif, "output/idoneita_punti_riferimento.csv", row.names = FALSE)
print(rif)

# ---- 9. Figure ---------------------------------------------------------------------
tema <- theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
fig <- function(r, titolo, file, w, h, punti = NULL) {
  d <- as.data.frame(r, xy = TRUE, na.rm = TRUE)
  g <- ggplot(d, aes(x, y, fill = idoneita)) + geom_raster() + coord_equal() +
    scale_fill_viridis_c(option = "C", limits = c(0, 1), name = "Idoneità") +
    labs(title = titolo, x = NULL, y = NULL,
         caption = "Ensemble GLM-GAM-GBM; clima WorldClim 2.1 (1970-2000)") + tema
  if (!is.null(punti)) g <- g + geom_point(data = punti, aes(lon, lat), inherit.aes = FALSE, shape = 4, size = 2) +
    geom_text(data = punti, aes(lon, lat, label = luogo), inherit.aes = FALSE, size = 2.6, nudge_y = 0.07, hjust = ifelse(punti$luogo == "San Gimignano", 1.1, 0))
  ggsave(file, g, width = w, height = h, device = function(filename, width, height, ...) png(filename, width = width, height = height, units = "in", res = 200, type = "cairo"))
}
fig(italia, "Idoneità climatica per Popillia japonica in Italia", "output/figure/idoneita_italia.png", 7, 6)
fig(toscana, "Idoneità climatica per Popillia japonica in Toscana (riquadro)",
    "output/figure/idoneita_toscana.png", 7, 6, rif[rif$lat < 44, ])

# Importanza delle variabili (Random Forest)
imp <- data.frame(variabile = rownames(importance(mf$rf)), MeanDecreaseGini = importance(mf$rf)[, 1])
write.csv(imp, "output/importanza_variabili_rf.csv", row.names = FALSE)
cat("\nFatto. Risultati in output/\n")
