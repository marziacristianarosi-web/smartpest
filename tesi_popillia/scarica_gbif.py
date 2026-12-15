import json, sys, time, urllib.request, urllib.parse, csv
KEY = 4425774
def fetch(params, out, maxrec=100000):
    rows, off = [], 0
    while off < maxrec:
        q = dict(taxonKey=KEY, hasCoordinate="true", hasGeospatialIssue="false", limit=300, offset=off, **params)
        url = "https://api.gbif.org/v1/occurrence/search?" + urllib.parse.urlencode(q)
        d = json.load(urllib.request.urlopen(url, timeout=60))
        for r in d["results"]:
            rows.append({k: r.get(k) for k in ["key","decimalLatitude","decimalLongitude","coordinateUncertaintyInMeters","year","month","day","country","stateProvince","countryCode","basisOfRecord","datasetName","institutionCode","occurrenceStatus"]})
        if d["endOfRecords"]: break
        off += 300
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    return len(rows)
if __name__ == "__main__":
    print("Italia:", fetch(dict(country="IT"), "gbif_italia.csv"))
