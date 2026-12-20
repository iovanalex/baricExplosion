"""
Compare model runs with SEPA station data (no inversion: timing / pattern check only).

Observed signal = hourly value minus the station's 25-hour centred running median
(removes the slow background, e.g. winter heating). Window: 12 Dec 03 UTC – 16 Dec 00 UTC.
Metrics per station and pollutant (PM2.5, CO):
  * rs   – Spearman rank correlation between model (per tonne) and observed anomaly
  * hit  – mean observed anomaly in the hours the model puts the plume at the station
           (model > 10 % of its own maximum there) minus the mean in the other hours
Usage (from output/):  python ../src/compare_stations.py TAG1 [TAG2 ...]
"""
import sys
import numpy as np, pandas as pd

MAP = {'Beograd Surčin': 'Surcin', 'Beograd Barajevo': 'Barajevo', 'Obrenovac Centar': 'Obrenovac Centar',
       'Beograd Obrenovac': 'Beograd Obrenovac', 'Beograd Obrenovac Ušće': 'Obrenovac Usce',
       'Beograd Lazarevac': 'Lazarevac', 'Beograd Novi Beograd': 'Novi Beograd', 'Beograd Stari grad': 'Stari grad',
       'Beograd Zemun Ugrinovačka': 'Zemun Ugrinovacka', 'Pančevo Cara Dušana': 'Pancevo', 'Smederevo Centar': 'Smederevo'}
T0 = pd.Timestamp('2026-12-12 02:40')               # explosion, UTC
W0, W1 = pd.Timestamp('2026-12-12 03:00'), pd.Timestamp('2026-12-16 00:00')

obs = pd.read_csv('../data/sepa_hourly_2026-12-09_to_17.csv', parse_dates=['time_start_utc'])
obs['t'] = obs.time_start_utc.dt.tz_localize(None)

def anomaly(st, p):
    s = obs[(obs.station_name == st) & (obs.parameter == p)].set_index('t').value.asfreq('1h')
    return (s - s.rolling(25, center=True, min_periods=12).median())[W0:W1]

def evaluate(tag, verbose=True):
    d = pd.read_csv(f'serii_{tag}.csv'); d['t'] = T0 + pd.to_timedelta(d.t_h, unit='h'); d = d.set_index('t')
    rows = []
    for st, m in MAP.items():
        mod = (d[f'{m}|foc'] + d[f'{m}|nor']).resample('1h').mean()[W0:W1]
        for p in ('PM2.5', 'CO'):
            a = anomaly(st, p)
            if a.dropna().empty or mod.max() <= 0: continue
            j = pd.concat([mod.rename('m'), a.rename('o')], axis=1).dropna()
            rs = j.m.rank().corr(j.o.rank())
            on = j.m > 0.1 * j.m.max()
            hit = j.o[on].mean() - j.o[~on].mean() if on.any() and (~on).any() else np.nan
            rows.append(dict(station=st, param=p, rs=round(rs, 2), hit=round(hit, 2), n_on=int(on.sum()),
                             model_peak_utc=mod.idxmax().strftime('%d %H:00')))
    r = pd.DataFrame(rows)
    if verbose:
        print(f'== {tag}'); print(r.to_string(index=False))
    summ = {p: (round(r[r.param == p].rs.mean(), 3), round(r[r.param == p].hit.mean(), 3)) for p in ('PM2.5', 'CO')}
    print(f'{tag:12s} mean rank-corr / hit:  PM2.5 {summ["PM2.5"]}   CO {summ["CO"]}')
    return r

if __name__ == '__main__':
    for tag in sys.argv[1:]:
        evaluate(tag, verbose=len(sys.argv) == 2)
