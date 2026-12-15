#!/usr/bin/env python3
"""Scarica da Copernicus CDS le temperature giornaliere minime e massime a 2 m (ERA5-Land)
per Toscana e Nord Italia, un anno e una statistica per richiesta.

Dataset: derived-era5-land-daily-statistics (CC BY 4.0, DOI 10.24381/cds.e9c9c792)
Area:    N 46.2, W 8.0, S 42.2, E 12.5  (Toscana + Piemonte orientale e Lombardia, per la calibrazione)
Fuso:    UTC+01:00

Requisiti
  1. pip install "earthkit-data[cds]"
  2. Chiave personale in ~/.cdsapirc (vedi dati/DATI_NECESSARI_FENOLOGIA.md) e licenza CC-BY accettata.

Uso
  python python/scarica_era5land.py --da 1991 --a 2024
Le richieste gia' scaricate vengono saltate, quindi lo script si puo' rilanciare.
Ogni anno e statistica costa 365 su un limite di 400 per richiesta (verificato con la validazione CDS).
"""
import argparse, sys, time
from pathlib import Path
import earthkit.data as ekd

DATASET = "derived-era5-land-daily-statistics"
AREA = [46.2, 8.0, 42.2, 12.5]            # N, W, S, E
STATISTICHE = {"tmin": "daily_minimum", "tmax": "daily_maximum"}

def richiesta(anno: int, statistica: str) -> dict:
    return {
        "variable": ["2m_temperature"], "year": [str(anno)],
        "month": [f"{m:02d}" for m in range(1, 13)], "day": [f"{d:02d}" for d in range(1, 32)],
        "daily_statistic": statistica, "time_zone": "utc+01:00", "frequency": "1_hourly", "area": AREA,
    }

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--da", type=int, default=1991); p.add_argument("--a", type=int, default=2024)
    p.add_argument("--cartella", default="dati/raw/era5land")
    a = p.parse_args()
    out = Path(a.cartella); out.mkdir(parents=True, exist_ok=True)
    for anno in range(a.da, a.a + 1):
        for nome, stat in STATISTICHE.items():
            f = out / f"{nome}_{anno}.nc"
            if f.exists():
                continue
            for tentativo in range(3):
                try:
                    ekd.from_source("cds", DATASET, richiesta(anno, stat), prompt=False).save(str(f))
                    print("scaricato", f, flush=True); break
                except Exception as e:
                    print(f"errore {f.name} (tentativo {tentativo + 1}): {e}", file=sys.stderr, flush=True)
                    time.sleep(30)
    print("Attribuzione: Generated using Copernicus Climate Change Service information 2026. "
          "Neither the European Commission nor ECMWF is responsible for any use that may be made of the "
          "Copernicus information or data it contains. DOI 10.24381/cds.e9c9c792")

if __name__ == "__main__":
    main()
