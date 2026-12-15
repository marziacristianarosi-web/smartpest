# Dati per la tesi su Popillia japonica in Toscana

## Scaricati (cartella raw/)
| File | Fonte | Contenuto |
|---|---|---|
| gbif_italia.csv | GBIF (taxonKey 4425774) | 1.964 presenze georiferite in Italia, 2003-2026 |
| gbif_US/CA/JP/CH/DE/PT.csv | GBIF | Presenze per addestrare il modello (campione per anno, max 900/anno) |
| worldclim/wc2.1_2.5m_bio_*.tif | WorldClim 2.1 | 19 variabili bioclimatiche, 1970-2000, risoluzione 2,5' |

Nota: i file raster sono esclusi dal repository (.gitignore); si riscaricano da geodata.ucdavis.edu.
Per il Portogallo (Azzorre) e' presente una popolazione stabilmente insediata, utile per il clima oceanico.

## Aggiunti con il modulo fenologico
| File | Contenuto |
|---|---|
| raw/worldclim/wc2.1_2.5m_tmin_*.tif, tmax_*.tif | Temperature minime e massime mensili WorldClim 2.1 (esclusi dal repository) |
| parametri_fenologici.csv | Soglie termiche e percentili di calibrazione (stato di ogni parametro indicato) |
| parametri_vite.csv | Date di riferimento delle fasi della vite (stime tipiche da sostituire) |
| DATI_NECESSARI_FENOLOGIA.md | Elenco dei dati reali da reperire, con le fonti |
| richieste_cds/ | Richieste CDS validate per ERA5-Land (esempio per il 2023) |
| raw/era5land/ | Destinazione dei NetCDF scaricati (esclusi dal repository) |
