"""
Download hourly air-quality data (preliminary, not validated) from the Serbian
Environmental Protection Agency (SEPA) open-data API, for the stations around Barič.

API: https://opendata.kosava.cloud/api/v1/  (listed on data.gov.rs as
"KVALITET VAZDUHA — satne vrednosti (neverifikovani podaci), poslednjih 30 dana")
The API keeps only the LAST 30 DAYS, so data for 12–16 Dec 2026 can be downloaded
only until about 8–10 January 2027. A full-precision copy downloaded on 20 Dec 2026 is in
data/sepa_hourly_full_2026-12-09_to_17.csv (rounded copy: data/sepa_hourly_2026-12-09_to_17.csv).

Usage:  python src/fetch_sepa.py [FROM] [TO]     e.g. 2026-12-09 2026-12-18
Writes: data/sepa_hourly_full.csv (full precision), data/sepa_stations_all.csv
License of the data: open data under the Serbian e-Government Act (CC BY-equivalent),
see https://opendata.kosava.cloud/legal/license
"""
import csv, json, os, sys, urllib.request

API = 'https://opendata.kosava.cloud/api/v1'
STATIONS = {85: 'Beograd Surčin', 91: 'Beograd Barajevo', 16: 'Obrenovac Centar',
            53: 'Beograd Obrenovac', 54: 'Beograd Obrenovac Ušće', 55: 'Beograd Lazarevac',
            9: 'Beograd Novi Beograd', 7: 'Beograd Stari grad', 86: 'Beograd Zemun Ugrinovačka',
            56: 'Pančevo Cara Dušana', 15: 'Smederevo Centar',
            # added 21 Dec 2026: downwind of the explosion cloud (S–SSE) and Banat / Danube stations
            93: 'Beograd Mladenovac', 94: 'Beograd Sopot', 69: 'Veliki Crljeni', 14: 'Kostolac',
            73: 'Vršac', 1: 'Kikinda Centar', 103: 'Inđija'}
FROM = (sys.argv[1] if len(sys.argv) > 1 else '2026-12-09') + 'T00:00:00Z'
TO = (sys.argv[2] if len(sys.argv) > 2 else '2026-12-18') + 'T00:00:00Z'
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
os.makedirs(DATA, exist_ok=True)

def get(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return json.loads(r.read().decode())

st = get(f'{API}/stations')
with open(os.path.join(DATA, 'sepa_stations_all.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['station_id', 'station_name', 'station_code', 'latitude', 'longitude', 'operator'])
    for s in st:
        w.writerow([s['station_id'], s['station_name'].strip(), s['station_code'], s['latitude'], s['longitude'], s['operator']])

rows = []
for sid, name in STATIONS.items():
    r = get(f'{API}/observations?station_id={sid}&from={FROM}&to={TO}&limit=100000')
    if r.get('meta', {}).get('out_of_retention_window'):
        print(f'warning: part of the window is outside the 30-day retention ({name})')
    for x in r['data']:
        rows.append([x['time_start_utc'], sid, name, x['parameter_code'], x['value'], x['unit']])
    print(f'{name}: {len(r["data"])} values')
rows.sort(key=lambda r: (r[0], r[1], r[3]))
with open(os.path.join(DATA, 'sepa_hourly_full.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['time_start_utc', 'station_id', 'station_name', 'parameter', 'value', 'unit'])
    w.writerows(rows)
print('done:', len(rows), 'values')
