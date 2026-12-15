# Dati necessari per il modulo gradi-giorno

Il modulo attuale (`R/02_fenologia_gradi_giorno.R`) usa il clima mensile medio WorldClim 1970-2000.
Per ottenere date specifiche per anno servono i tre insiemi di dati seguenti.

## A. Temperature giornaliere minime e massime (indispensabile)

**Tipo di dato**: temperatura dell'aria a 2 m, minima e massima giornaliera, in °C, per la Toscana
(riquadro N 44,5 - S 42,2 - W 9,5 - E 12,5), almeno **1991-2024** (30 anni, standard climatologico).

| Fonte | Dove | Note |
|---|---|---|
| **ERA5-Land, statistiche giornaliere** | Copernicus Climate Data Store, https://cds.climate.copernicus.eu , dataset "ERA5-Land post-processed daily statistics from 1950 to present" (verificare il nome nel catalogo) | Griglia 0,1° (circa 9 km). Variabile "2m temperature", statistica "daily minimum" e "daily maximum", formato NetCDF. Richiede registrazione gratuita e chiave API. |
| **E-OBS** | https://www.ecad.eu , sezione "E-OBS" > Download | Griglia 0,1°, variabili `tn` e `tx`, dal 1950. Non richiede account per il download dal sito ECA&D. |
| **Stazioni regionali** (preferibile per i vigneti) | Servizio Idrologico Regionale della Toscana, https://www.sir.toscana.it , archivio dati di termometria; Consorzio LaMMA, https://www.lamma.toscana.it | Serie di stazioni vicine alle aree vitate, valori giornalieri Tmin/Tmax. Verificare le condizioni di accesso e di riuso. |

### Procedura già predisposta per ERA5-Land (verificata fino alla validazione)

- Dataset: `derived-era5-land-daily-statistics` (CC BY 4.0, DOI 10.24381/cds.e9c9c792).
- Richieste già validate in `dati/richieste_cds/` (variabile `2m_temperature`, statistica `daily_minimum` / `daily_maximum`,
  fuso UTC+01:00, area N 46,2 - W 8,0 - S 42,2 - E 12,5). Costo: 365 su un limite di 400 per richiesta,
  quindi **una richiesta per anno e per statistica** (68 richieste per il periodo 1991-2024).
- L'area include il Piemonte orientale e la Lombardia, dove sono le osservazioni di *P. japonica* usate per calibrare le soglie.
- **Cosa serve da lei** (solo lei può farlo):
  1. registrarsi gratuitamente su https://cds.climate.copernicus.eu e copiare il token da https://cds.climate.copernicus.eu/how-to-api;
  2. creare `~/.cdsapirc` con le righe `url: https://cds.climate.copernicus.eu/api` e `key: <token>`;
  3. accettare la licenza CC-BY sulla pagina del dataset (scheda Download, sezione "Terms of use");
  4. lanciare `pip install "earthkit-data[cds]"` e poi `python python/scarica_era5land.py --da 1991 --a 2024`;
  5. lanciare `LC_ALL=C.UTF-8 Rscript R/03_fenologia_anni_era5land.R`.
- Lo script di scarico è stato provato fino all'autenticazione (si ferma solo per l'assenza della chiave); il download
  vero e proprio e il formato esatto dei NetCDF restituiti non sono stati verificati.

Formato accettato dalle funzioni: tabella con colonne `data`, `tmin`, `tmax` per ciascun punto
(`fenologia_da_serie()` in `R/funzioni_fenologia.R`).

## B. Parametri biologici di *Popillia japonica* (da verificare)

Servono: **soglia termica inferiore** di sviluppo, **soglia superiore**, **gradi-giorno cumulati** per emergenza
degli adulti (inizio, picco, fine del volo) e data di inizio dell'accumulo.
Dove cercarli:
- EFSA, *Pest survey card on Popillia japonica* (2018, EFSA Supporting Publications);
- Kistner-Thomas E.J. (2019), *The potential global distribution and voltinism of the Japanese beetle under current and future climates*, Journal of Insect Science;
- lavori del gruppo di Torino (Alma, Lessio e collaboratori) sulla fenologia e sul volo in Piemonte e Lombardia.

Attualmente `dati/parametri_fenologici.csv` usa 10 °C e 30 °C **senza conferma bibliografica**; le soglie di volo sono
calibrate sulle osservazioni GBIF datate. Vanno sostituite con i valori pubblicati.

## C. Dati per calibrare e validare

1. **Monitoraggio del volo** (catture con trappole o conteggi) con date, per più anni:
   bollettini e relazioni dei Servizi Fitosanitari di Piemonte e Lombardia (sezioni *Popillia japonica* dei portali regionali).
   Permettono di verificare le date di volo previste.
2. **Fenologia della vite in Toscana**: date di fioritura (BBCH 65), invaiatura (BBCH 83) e vendemmia (BBCH 89)
   per anno e varietà (Sangiovese, Vermentino, Merlot, Cabernet), per più zone. Fonti: dati aziendali o delle aziende
   sperimentali universitarie, bollettini dei Consorzi di tutela, bollettini fitosanitari regionali.
   `dati/parametri_vite.csv` contiene oggi **date tipiche stimate**, non misurate.
