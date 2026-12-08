"""Block 1, second pass: the FAA program's monthly heliocentric potential U as a function of open data, with Oulu (not
open) as the ceiling. U tracks Oulu's monthly count rate at -0.99 within each era, so the FAA table is most likely built
from Oulu; an open function rebuilds that from Mawson (CC BY 4.0, same particles, nearby cutoff) with ACE/CRIS (NASA)
correcting slow instrument drift, plus NOAA's sunspot number. Fitted on some years, tested on others.
Usage: python3 calib/solarmod_open2.py
"""
import glob
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / 'calib')); sys.path.insert(0, str(ROOT / 'docs' / 'paper' / 'journal' / 'scripts'))
import solarmod_open as so  # noqa: E402
import mawson_bom  # noqa: E402
import mawson_steps  # noqa: E402
from s22_forbush_source import parse_long  # noqa: E402

ST = 'nm_stations'


def mon(s, min_hours=24 * 20):
    s = s[(s > 0) & (s < 99999)].astype(float)
    g = s.groupby(s.index.to_period('M'))
    return g.mean()[g.size() >= min_hours]


def oulu():
    ou = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('/tmp/oulu/oulu_*.csv'))])
    ou.columns = ['ts', 'fd', 'unc', 'cor', 'p']
    ou['t'] = pd.to_datetime(ou.ts).dt.tz_localize(None)
    return mon(ou.drop_duplicates('t').set_index('t').cor)


def mawson():
    """BoM minute files from 2011 (with raw counts and pressure); WDCCR hourly before, scaled to BoM over 2011-2018."""
    h = mawson_bom.hourly()
    bc, bu, bp = mon(h.c), mon(h.u), h.p.groupby(h.index.to_period('M')).mean()
    w = mon(parse_long(f'{ST}/MAWSON_L_all.txt', 'MAWSON'))
    k = (bc / w).dropna()
    k = k[(k.index.year >= 2011) & (k.index.year <= 2018)].median()
    c = pd.concat([w[w.index.year < 2011] * k, bc]).sort_index()
    return np.log(c).rename('maw'), np.log(bu).rename('maw_u'), bp.rename('maw_p')


def fit_test(df, cols, fm, tm):
    d = df.dropna(subset=cols + ['lnU'])
    f, t = fm(d.index), tm(d.index)
    X = np.column_stack([np.ones(len(d))] + [d[c].values for c in cols])
    b, *_ = np.linalg.lstsq(X[f], d.lnU.values[f], rcond=None)
    e = np.expm1(X[t] @ b - d.lnU.values[t]) * 100
    return dict(n_fit=int(f.sum()), n_test=int(t.sum()), med=round(float(np.median(np.abs(e))), 2),
                p95=round(float(np.percentile(np.abs(e), 95)), 2), mx=round(float(np.max(np.abs(e))), 1))


def main():
    U = so.faa()
    A, _ = so.ace()
    S = so.ssn()
    m, mu, mp = mawson()
    df = pd.concat([np.log(U).rename('lnU'), np.log(oulu()).rename('oulu'), m, mu, mp, A, S], axis=1)
    mc, br, jp, nbad = mawson_steps.correct(m, A)
    print('Mawson steps found against ACE:', list(zip(br, jp)), '; bad months dropped:', nbad)
    df = df.join(mc)
    df['maw_c2'] = df.maw_c ** 2
    df['ssn_9_18'] = df.ssn.shift(9).rolling(9).mean()
    df['maw2'] = df.maw ** 2
    df['oulu2'] = df.oulu ** 2
    df['tyr'] = df.index.year + (df.index.month - 0.5) / 12 - 2010                 # slow drift
    df = df[df.index >= pd.Period('1998-01', 'M')]
    models = {
        'Oulu (not open), the ceiling': ['oulu', 'oulu2'],
        'Mawson': ['maw', 'maw2'],
        'Mawson + ACE': ['maw', 'maw2', 'ace'],
        'Mawson, steps corrected': ['maw_c', 'maw_c2'],
        'Mawson, steps corrected + ACE': ['maw_c', 'maw_c2', 'ace'],
        'Mawson, steps corrected + ACE + sunspots': ['maw_c', 'maw_c2', 'ace', 'ssn_9_18'],
        'Mawson + ACE + NOAA sunspots': ['maw', 'maw2', 'ace', 'ssn_9_18'],
        'Mawson raw counts + pressure + ACE': ['maw_u', 'maw_p', 'ace'],
        'ACE + NOAA sunspots (first pass)': ['ace', 'ssn_9_18'],
    }
    splits = {'fit 1998-2012, test 2013-2026': (lambda i: i.year <= 2012, lambda i: i.year >= 2013),
              'fit 2012-2026, test 1998-2011': (lambda i: i.year >= 2012, lambda i: i.year <= 2011),
              'fit odd years, test even': (lambda i: i.year % 2 == 1, lambda i: i.year % 2 == 0),
              'fit 2011-2019, test 2020-2026': (lambda i: (i.year >= 2011) & (i.year <= 2019), lambda i: i.year >= 2020),
              '2011-2026 only, odd -> even': (lambda i: (i.year >= 2011) & (i.year % 2 == 1), lambda i: (i.year >= 2011) & (i.year % 2 == 0)),
              '2011-2026 only, even -> odd': (lambda i: (i.year >= 2011) & (i.year % 2 == 0), lambda i: (i.year >= 2011) & (i.year % 2 == 1))}
    rows = []
    for sn, (fm, tm) in splits.items():
        for mn, cols in models.items():
            rows.append(dict(split=sn, model=mn, **fit_test(df, cols, fm, tm)))
    res = pd.DataFrame(rows)
    res.to_csv(ROOT / 'calib' / 'solarmod_open2_results.csv', index=False)
    pd.set_option('display.width', 200)
    print(res.to_string(index=False))


if __name__ == '__main__':
    main()
