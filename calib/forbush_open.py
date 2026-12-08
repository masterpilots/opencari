"""Can open data stand in for the hourly Forbush factor of the FAA program (Apatity neutron monitor, each hour's count over
its calendar month's mean)? Learns the factor from open inputs only, with Apatity used as the training target:
  ACE SWEPAM and MAG hourly solar wind and field (NASA ACE Science Center, US government work)
  ACE CRIS daily galactic heavy-ion flux (same)
  Kp (GFZ Potsdam, CC BY 4.0)
  UT hour (the daily wave of a fixed station)
Gradient-boosted trees, fitted on some years and tested on others. Two variants: 'after the fact' (inputs up to 2 days
after the hour, for doses computed once the flight is over) and 'live' (only inputs before the hour).
The target data are the FAA package's FORBUSH files (read at run time, not copied). Input files are not redistributed;
SOLARMOD_OPEN_DIR holds them. Usage: SOLARMOD_OPEN_DIR=<data folder> python3 calib/forbush_open.py
"""
import os
import pathlib
import sys

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'docs' / 'paper' / 'journal' / 'scripts'))
from s22_forbush_source import load_faa  # noqa: E402

D = pathlib.Path(os.environ.get('SOLARMOD_OPEN_DIR', 'open-inputs-data'))


def hdf_table(fname, vdata, fields):
    from pyhdf.HDF import HDF
    import pyhdf.VS  # noqa: F401
    d = HDF(str(D / fname)).vstart().attach(vdata)
    names = [f[0] for f in d.fieldinfo()]
    a = pd.DataFrame(d.read(d.inquire()[0]), columns=names)
    t = pd.to_datetime(a.year.astype(int).astype(str) + '-01-01') + pd.to_timedelta(a.day - 1, 'D') + pd.to_timedelta(a.hr, 'h')
    out = a[fields].astype(float).set_index(t)
    return out.where(out > -999).groupby(level=0).mean()


def cris_daily():
    from pyhdf.HDF import HDF
    import pyhdf.VS  # noqa: F401
    d = HDF(str(D / 'cris_data_1day.hdf')).vstart().attach('CRIS_data_1day')
    names = [f[0] for f in d.fieldinfo()]
    out = {}
    for r in d.read(d.inquire()[0]):
        rec = dict(zip(names, r))
        a = np.concatenate([np.array(rec['flux_' + el], float) for el in ('C', 'O', 'Ne', 'Mg', 'Si', 'Fe')])
        if (a > 0).all():
            out[pd.Timestamp(int(rec['year']), 1, 1) + pd.Timedelta(days=int(rec['day']) - 1)] = np.log(a).mean()
    s = pd.Series(out).sort_index()
    return s[s.index >= '1997-12-05']


def kp_hourly():
    rows = []
    for ln in open(D / 'kp_gfz.txt'):
        if ln.startswith('#'):
            continue
        p = ln.split()
        rows.append((pd.Timestamp(int(p[0]), int(p[1]), int(p[2]), int(float(p[3]))), float(p[7])))
    s = pd.Series(dict(rows)).sort_index()
    s = s[s >= 0]
    return s.resample('h').ffill()


def features(idx, live):
    sw = hdf_table('swepam_data_1hr.hdf', 'SWEPAM_data_1hr', ['proton_speed', 'proton_density', 'proton_temp'])
    mg = hdf_table('mag_data_1hr.hdf', 'MAG_data_1hr', ['Bmag', 'Bgsm_z', 'dBrms'])
    x = pd.concat([sw, mg], axis=1).reindex(idx)
    x.columns = ['V', 'n', 'T', 'B', 'Bz', 'dB']
    x['VB'] = x.V * x.B
    x['kp'] = kp_hourly().reindex(idx)
    cr = cris_daily()
    cr = cr - cr.groupby(cr.index.to_period('M')).transform('mean')        # same month-normalization as the target
    x['cris'] = cr.reindex(pd.date_range(cr.index.min(), idx.max(), freq='h')).interpolate(limit=72).reindex(idx)
    base = ['V', 'n', 'T', 'B', 'Bz', 'dB', 'VB', 'kp']
    F = pd.DataFrame(index=idx)
    for c in base:
        s = x[c]
        F[c] = s
        for w in (6, 24, 72, 168):
            F[f'{c}_p{w}'] = s.rolling(w, min_periods=w // 3).mean()
        F[f'{c}_mdev'] = s - s.groupby(s.index.to_period('M')).transform('mean')
        if not live:
            for w in (6, 24, 48):
                F[f'{c}_f{w}'] = s[::-1].rolling(w, min_periods=w // 3).mean()[::-1].shift(-1)
    F['Vjump24'] = x.V - x.V.shift(24)
    F['Bmax72'] = x.B.rolling(72, min_periods=24).max()
    F['kpmax72'] = x.kp.rolling(72, min_periods=24).max()
    F['cris'] = x.cris if not live else x.cris.shift(24)                  # a day's CRIS value is known after the day
    if live:
        F = F.drop(columns=[c for c in F if c.endswith('_mdev')])         # the month's mean is not known during the month
    h = idx.hour.values
    F['hs'], F['hc'] = np.sin(2 * np.pi * h / 24), np.cos(2 * np.pi * h / 24)
    F['doy'] = idx.dayofyear
    return F


def renorm(p, idx):
    s = pd.Series(p, idx)
    return s / s.groupby(idx.to_period('M')).transform('mean')


def stats(pred, true):
    a = (pred / true - 1).abs() * 100
    return dict(hours=int(len(a)), med=round(float(a.median()), 3), p95=round(float(a.quantile(.95)), 3),
                p99=round(float(a.quantile(.99)), 3), max=round(float(a.max()), 2))


def main():
    fa = load_faa()
    good = (fa.cnt < 99999) & (fa.cnt > 0) & (fa.ratio > 0) & (fa.ratio < 50)
    y = fa.ratio[good]
    y = y[(y.index >= '1998-02-01') & (y.index < '2026-08-01')]
    rows = []
    for live in (False, True):
        F = features(y.index, live)
        ok = F[['V', 'B']].notna().all(axis=1) | F['V_p24'].notna()
        X, Y = F[ok], y[ok]
        yrs = X.index.year
        splits = {'odd years -> even years': (yrs % 2 == 1, yrs % 2 == 0),
                  'even years -> odd years': (yrs % 2 == 0, yrs % 2 == 1),
                  '1998-2012 -> 2013-2026': (yrs <= 2012, yrs >= 2013)}
        for sname, (fm, tm) in splits.items():
            m = HistGradientBoostingRegressor(max_iter=600, learning_rate=0.05, max_leaf_nodes=63, min_samples_leaf=80,
                                              l2_regularization=1.0, random_state=0)
            m.fit(X[fm], (Y[fm] - 1) * 100)
            p = 1 + m.predict(X[tm]) / 100
            pr = renorm(p, X.index[tm]) if not live else pd.Series(p, X.index[tm])
            t = Y[tm]
            r0 = stats(pd.Series(1.0, t.index), t)                                  # no storm data at all (factor 1)
            r1 = stats(pr, t)
            storm = t < 0.97                                                         # hours 3 % or more below the month mean
            r2 = stats(pr[storm], t[storm]) if storm.any() else {}
            r3 = stats(pd.Series(1.0, t.index)[storm], t[storm]) if storm.any() else {}
            rows.append(dict(variant='live' if live else 'after the fact', split=sname, **{f'flat_{k}': v for k, v in r0.items()},
                             **{f'model_{k}': v for k, v in r1.items()},
                             storm_hours=r2.get('hours', 0), storm_flat_med=r3.get('med'), storm_model_med=r2.get('med'),
                             storm_model_p95=r2.get('p95')))
            print(rows[-1], flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(ROOT / 'calib' / 'forbush_open_results.csv', index=False)
    pd.set_option('display.width', 250)
    print(res.to_string(index=False))


if __name__ == '__main__':
    main()
