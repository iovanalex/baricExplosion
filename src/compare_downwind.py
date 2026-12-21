"""
Check the model against the stations that lay downwind right after the explosion
(the explosion cloud went S–SSE, the smoke plume over Belgrade later), plus Timișoara.

For every station it takes the modelled arrival hour of the explosion cloud ("nor") and of
the fire smoke ("foc"), and compares the observed hourly PM2.5 (and CO where available) at
that hour with the same clock hour on the other days of 9–17 Dec (robust z = (x - median)/IQR).
A robust z of about +2 or more would be a signal; values around 0 mean "nothing unusual".

Usage (from output/):  python ../src/compare_downwind.py v2
Writes ../results/downwind_check.csv and ../results/timisoara_check.csv
"""
import os, sys
import numpy as np, pandas as pd

TAG = sys.argv[1] if len(sys.argv) > 1 else 'v2'
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
T0 = pd.Timestamp('2026-12-12 02:40', tz='UTC')        # main blast (seismic origin time)

s = pd.read_csv(f'serii_{TAG}.csv')
full = pd.read_csv(os.path.join(ROOT, 'data/sepa_hourly_full_2026-12-09_to_17.csv'), parse_dates=['time_start_utc'])
extra = pd.read_csv(os.path.join(ROOT, 'data/sepa_hourly_extra_2026-12-09_to_17.csv'), parse_dates=['time_start_utc'])
obs = pd.concat([full[['time_start_utc', 'station_id', 'parameter', 'value']],
                 extra[['time_start_utc', 'station_id', 'parameter', 'value']]])

ST = {'Barajevo': 91, 'Sopot': 94, 'Mladenovac': 93, 'Lazarevac': 55, 'Veliki Crljeni': 69,
      'Umka': None, 'Surcin': 85, 'Smederevo': 15, 'Kostolac': 14, 'Vrsac': 73, 'Indjija': 103, 'Kikinda': 1}

def series(sid, par):
    x = obs[(obs.station_id == sid) & (obs.parameter == par)].set_index('time_start_utc')['value'].sort_index()
    return x[~x.index.duplicated()]

def robust_z(x, t):
    if t not in x.index:
        return np.nan, np.nan
    other = x[(x.index.hour == t.hour) & (x.index.day != t.day)]
    iqr = other.quantile(.75) - other.quantile(.25)
    return x[t], (x[t] - other.median()) / (iqr if iqr > 0 else np.nan)

out = []
for name, sid in ST.items():
    for kind in ('nor', 'foc'):
        col = f'{name}|{kind}'
        if col not in s:
            continue
        c = s[col].values; t = s.t_h.values
        m = t <= 48
        if c[m].max() <= 1e-3:
            out.append(dict(station=name, component=kind, model_peak_per_t=c[m].max())); continue
        i = np.argmax(c[m]); tp = T0 + pd.Timedelta(hours=float(t[m][i]))
        hour = tp.floor('h')
        row = dict(station=name, component=kind, model_peak_per_t=round(float(c[m][i]), 4),
                   model_peak_utc=tp.strftime('%Y-%m-%d %H:%M'))
        if sid is not None:
            for par in ('PM2.5', 'CO'):
                x = series(sid, par)
                if len(x):
                    v, z = robust_z(x, hour)
                    row[f'obs_{par}'] = v; row[f'z_{par}'] = None if np.isnan(z) else round(float(z), 2)
        out.append(row)
df = pd.DataFrame(out)
df.to_csv(os.path.join(ROOT, 'results/downwind_check.csv'), index=False)
print(df.to_string(index=False))

# Timișoara: evening maxima (local 18–24) per day, RNMCA stations
tm = []
for par, fn in (('PM10', 'timisoara_rnmca_pm10_hourly_2026-12-09_to_17.csv'), ('PM2.5', 'timisoara_rnmca_pm25_hourly_2026-12-09_to_17.csv')):
    d = pd.read_csv(os.path.join(ROOT, 'data', fn))
    d = d[d.flag.isna()]
    d = d[d.hour_label.between(18, 24)]
    g = d.groupby(['station', 'date']).value_ugm3.max().unstack('date')
    g.insert(0, 'parameter', par)
    tm.append(g)
tm = pd.concat(tm)
tm.to_csv(os.path.join(ROOT, 'results/timisoara_check.csv'))
print(tm.round(1).to_string())
