"""The open stand-in for the FAA program's hourly Forbush factor, 2011 to July 2026: a function from open data to the
Apatity factor (each hour's count over its calendar month's mean). Inputs, all open:
  ACE SWEPAM/MAG hourly solar wind and field, ACE CRIS daily heavy ions (NASA, US government work)   [forbush_open.py]
  Kp (GFZ, CC BY 4.0)
  GOES high-energy protons: GOES-15 HEPAD P11 >700 MeV to 2019, GOES-16/19 SGPS P11 >500 MeV from 2020
    (NOAA NCEI, US government work), each as its hour over its month's mean
  Mawson neutron monitor (Australian Antarctic Division, via the Bureau of Meteorology WDC) [mawson_bom.py]
Tested on held-out years and on 2020-2026 after fitting on 2011-2019.
Usage: python3 calib/forbush_open_final.py
"""
import os
import pathlib
import sys

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'calib'))
import forbush_open as fo  # noqa: E402
import mawson_bom  # noqa: E402

GOES = pathlib.Path(os.environ.get('GOES_DIR', 'open-inputs-data/goes'))


def month_ratio(s):
    s = s[s > 0]
    s = s[s > 0.5 * s.groupby(s.index.to_period('M')).transform('median')]
    return s / s.groupby(s.index.to_period('M')).transform('mean')


def goes_ratio():
    g15 = pd.read_csv(GOES / 'goes15_hepad_hourly_ratio.csv', index_col=0, parse_dates=True).P11_FLUX
    parts = []
    for sat in ('goes16', 'goes19'):                       # each satellite normalized on its own, then averaged where both run
        s = pd.read_csv(GOES / f'sgps_hourly_{sat}.csv', index_col=0, parse_dates=True)
        s = s.groupby(level=0)[['x', 'y']].mean().mean(axis=1)
        parts.append(month_ratio(s[s.index >= '2020-01-01']))
    sg = pd.concat(parts, axis=1).mean(axis=1)
    return pd.concat([g15[g15.index < '2020-01-01'], sg]).sort_index()


def extra(idx, live):
    G = pd.DataFrame(index=idx)
    g = goes_ratio().reindex(idx)
    mh = mawson_bom.hourly()
    m = month_ratio(mh.c).reindex(idx)
    mu = month_ratio(mh.u).reindex(idx)                     # raw counts and pressure: the function may learn its own correction
    G['maw_u'] = mu
    G['maw_p'] = (mh.p - mh.p.groupby(mh.p.index.to_period('M')).transform('mean')).reindex(idx)
    G['maw_p24'] = G.maw_p.rolling(24, min_periods=8).mean()
    for nm, s in (('goes', g), ('maw', m)):
        if nm == 'maw':
            G['maw'] = s
        for w in (6, 24, 72):
            G[f'{nm}_p{w}'] = s.rolling(w, min_periods=w // 3).mean()
            if not live:
                G[f'{nm}_c{w}'] = s.rolling(w, min_periods=w // 3, center=True).mean()
    return G


def main():
    fa = fo.load_faa()
    good = (fa.cnt < 99999) & (fa.cnt > 0) & (fa.ratio > 0.5) & (fa.ratio < 1.5)
    y = fa.ratio[good]
    y = y[(y.index >= '2011-01-01') & (y.index < '2026-08-01')]
    rows = []
    for live in (False, True):
        F = fo.features(y.index, live)
        E = extra(y.index, live)
        sets = {'spacecraft only (ACE, Kp)': F,
                'spacecraft + GOES': F.join(E[[c for c in E if c.startswith('goes')]]),
                'Mawson only': E[[c for c in E if c.startswith('maw')]].assign(hs=F.hs, hc=F.hc),
                'spacecraft + GOES + Mawson': F.join(E)}
        yrs = y.index.year
        splits = {'odd -> even years': (yrs % 2 == 1, yrs % 2 == 0), 'even -> odd years': (yrs % 2 == 0, yrs % 2 == 1),
                  '2011-2019 -> 2020-2026': (yrs <= 2019, yrs >= 2020)}
        for sname, (fm, tm) in splits.items():
            t = y[tm]
            st = t < 0.97
            flat = pd.Series(1.0, t.index)
            for mname, X in sets.items():
                mdl = HistGradientBoostingRegressor(max_iter=600, learning_rate=0.05, max_leaf_nodes=63, min_samples_leaf=80,
                                                    l2_regularization=1.0, random_state=0)
                mdl.fit(X[fm], (y[fm] - 1) * 100)
                p = 1 + mdl.predict(X[tm]) / 100
                p = fo.renorm(p, X.index[tm]) if not live else pd.Series(p, X.index[tm])
                a, b = fo.stats(p, t), fo.stats(p[st], t[st])
                rows.append(dict(variant='live' if live else 'after the fact', split=sname, inputs=mname,
                                 hours=a['hours'], med=a['med'], p95=a['p95'], p99=a['p99'],
                                 storm_hours=b['hours'], storm_med=b['med'], storm_p95=b['p95'],
                                 flat_med=fo.stats(flat, t)['med'], flat_storm_med=fo.stats(flat[st], t[st])['med']))
                print(rows[-1], flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(ROOT / 'calib' / 'forbush_open_final.csv', index=False)
    pd.set_option('display.width', 250)
    print(res.to_string(index=False))


if __name__ == '__main__':
    main()
