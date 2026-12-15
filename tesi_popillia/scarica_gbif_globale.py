"""Scarica presenze di Popillia japonica da GBIF per le aree di addestramento del modello.
Per evitare richieste lente a offset elevati, il download e' suddiviso per paese e anno (max 900 record per fetta)."""
import json, csv, urllib.request, urllib.parse, concurrent.futures as cf
KEY = 4425774
CAMPI = ["key","decimalLatitude","decimalLongitude","coordinateUncertaintyInMeters","year","month","day","countryCode","stateProvince","basisOfRecord","datasetName"]
def fetta(args):
    cc, y = args
    rows, off = [], 0
    while off < 900:
        q = dict(taxonKey=KEY, country=cc, year=y, hasCoordinate="true", hasGeospatialIssue="false", limit=300, offset=off)
        for tentativo in range(3):
            try:
                d = json.load(urllib.request.urlopen("https://api.gbif.org/v1/occurrence/search?" + urllib.parse.urlencode(q), timeout=60)); break
            except Exception: d = None
        if d is None: break
        rows += [{k: r.get(k) for k in CAMPI} for r in d["results"]]
        if d["endOfRecords"]: break
        off += 300
    return rows
if __name__ == "__main__":
    for cc, anni in [("US", range(1990, 2027)), ("CA", range(1990, 2027)), ("JP", range(1950, 2027)), ("CH", range(2017, 2027)), ("DE", range(2017, 2027)), ("PT", range(2000, 2027))]:
        with cf.ThreadPoolExecutor(8) as ex:
            rows = [r for fl in ex.map(fetta, [(cc, y) for y in anni]) for r in fl]
        if rows:
            with open(f"gbif_{cc}.csv", "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=CAMPI); w.writeheader(); w.writerows(rows)
        print(cc, len(rows), flush=True)
