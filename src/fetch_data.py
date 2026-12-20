"""
Re-download the input data used by the model (optional: data/grid_met.npz and src/met.py
already contain the exact values used for the published video).

Sources
  * Open-Meteo Historical Forecast API  - hourly weather at Barič and a 0.5° regional grid
  * Open-Meteo Flood API (GloFAS)       - daily river discharge (Sava, Danube)

Usage:  python src/fetch_data.py        (needs internet access)
Writes: data/met_point.json, data/grid_met_fullres.npz, data/discharge.json

Note: the published run used a grid quantised to 0.25 m/s (wind), 20 m (boundary layer)
and 0.1 mm (rain), sampled every 3 h; this script keeps full precision, so results
from it can differ very slightly from the published ones.
"""
import json, os, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'data')
os.makedirs(DATA, exist_ok=True)
BASE = 'https://historical-forecast-api.open-meteo.com/v1/forecast'
START, END = '2026-12-12', '2026-12-16'

def get(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return json.loads(r.read().decode())

# 1. hourly series at the plant (44.64N, 20.25E)
pt_vars = ('temperature_2m,precipitation,wind_speed_10m,wind_direction_10m,wind_speed_80m,'
           'wind_direction_80m,boundary_layer_height,wind_speed_925hPa,wind_direction_925hPa,'
           'wind_speed_850hPa,wind_direction_850hPa,temperature_925hPa')
pt = get(f'{BASE}?latitude=44.64&longitude=20.25&start_date={START}&end_date={END}'
         f'&hourly={pt_vars}&wind_speed_unit=ms&timezone=UTC')
json.dump(pt, open(os.path.join(DATA, 'met_point.json'), 'w'))

# 2. regional grid: 43.0–46.0 N x 19.0–23.5 E, step 0.5°
lats, lons = [], []
for i in range(7):
    for j in range(10):
        lats.append(f'{43 + 0.5 * i:.1f}'); lons.append(f'{19 + 0.5 * j:.1f}')
g_vars = ('wind_speed_10m,wind_direction_10m,wind_speed_925hPa,wind_direction_925hPa,'
          'wind_speed_850hPa,wind_direction_850hPa,boundary_layer_height,precipitation')
grid = get(f'{BASE}?latitude={",".join(lats)}&longitude={",".join(lons)}&start_date={START}'
           f'&end_date={END}&hourly={g_vars}&wind_speed_unit=ms&timezone=UTC')
NT = 35  # 3-hourly steps from 2026-12-12 00 UTC
uv = np.zeros((70, NT, 6)); blh = np.zeros((70, NT)); pr = np.zeros((70, NT))
for p, loc in enumerate(grid):
    h = loc['hourly']
    for t in range(NT):
        i = 3 * t
        for k, (s, d) in enumerate((('wind_speed_10m', 'wind_direction_10m'),
                                    ('wind_speed_925hPa', 'wind_direction_925hPa'),
                                    ('wind_speed_850hPa', 'wind_direction_850hPa'))):
            ws, wd = h[s][i], np.radians(h[d][i])
            uv[p, t, 2 * k] = -ws * np.sin(wd); uv[p, t, 2 * k + 1] = -ws * np.cos(wd)
        blh[p, t] = h['boundary_layer_height'][i]
        pr[p, t] = sum(h['precipitation'][i:i + 3])   # mm per 3 h (the model divides by 3)
np.savez(os.path.join(DATA, 'grid_met_fullres.npz'), uv=uv, blh=blh, pr=pr)

# 3. river discharge (GloFAS): Sava at Barič, Danube at Smederevo and near Baziaș
fl = get('https://flood-api.open-meteo.com/v1/flood?latitude=44.66,44.67,44.78'
         '&longitude=20.24,20.90,21.38&daily=river_discharge&start_date=2026-12-10&end_date=2026-12-18')
json.dump(fl, open(os.path.join(DATA, 'discharge.json'), 'w'))
print('done ->', os.path.abspath(DATA))
