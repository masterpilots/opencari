"""Open, commercially usable stand-ins for the FAA's monthly heliocentric potential (SOLARMOD/MV-DATES.L99).

Candidates (each a monthly regressor, fitted to the FAA table on calibration years and tested on held-out years):
  ACE    NASA ACE/CRIS daily galactic heavy-ion fluxes (C to Ni, all energy bands), US government work, 1997 on
         (izw1.caltech.edu/ACE/ASC/DATA/level2/cris/cris_data_1day.hdf)
  SSN    NOAA SWPC's own observed sunspot number (services.swpc.noaa.gov/json/solar-cycle/swpc_observed_ssn.json),
         US government work, 1996 on; lagged and smoothed windows, since cosmic rays trail the Sun by months
  AUS    Mawson and Kingston neutron monitors (University of Tasmania / Australian Antarctic Division; CC BY 4.0 at
         the AADC), monthly mean count rates
Data files are read from $SOLARMOD_OPEN_DIR (not redistributed). Prints the held-out agreement of each model.
Usage: SOLARMOD_OPEN_DIR=<data folder> python3 calib/solarmod_open.py
"""
import json
import os
import pathlib
import sys

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / 'docs' / 'paper' / 'journal' / 'scripts'))
from opencari import spectrum  # noqa: E402

D = pathlib.Path(os.environ.get('SOLARMOD_OPEN_DIR', 'open-inputs-data'))
NM = pathlib.Path(os.environ.get('NM_STATIONS', 'nm_stations'))
PKG = os.environ.get('OPENCARI_DATA', './CARI_7A_DVD')
ELEMENTS = ['C', 'O', 'Ne', 'Mg', 'Si', 'Fe']


def faa():
    h = spectrum.HeliocentricPotentials(PKG)
    return pd.Series({pd.Period(f'{y}-{m:02d}', 'M'): v for (y, m), v in h.monthly.items()}, name='U').sort_index()


def ace():
    from pyhdf.HDF import HDF
    import pyhdf.VS  # noqa: F401
    v = HDF(str(D / 'cris_data_1day.hdf')).vstart()
    d = v.attach('CRIS_data_1day')
    names = [f[0] for f in d.fieldinfo()]
    rows = d.read(d.inquire()[0])
    out = []
    for r in rows:
        rec = dict(zip(names, r))
        t = pd.Timestamp(year=int(rec['year']), month=1, day=1) + pd.Timedelta(days=int(rec['day']) - 1)
        vals = []
        for el in ELEMENTS:
            f = np.array(rec['flux_' + el], float)
            vals.append(f)
        a = np.concatenate(vals)
        if (a <= 0).any():
            continue
        out.append((t, np.log(a).mean()))
    s = pd.Series(dict(out)).sort_index()
    s = s[s.index >= '1997-12-05']        # CRIS out of calibration 28 Aug - 4 Dec 1997 (release notes)
    return s.groupby(s.index.to_period('M')).mean().rename('ace'), s.groupby(s.index.to_period('M')).size()


def ssn():
    d = json.load(open(D / 'swpc_observed_ssn.json'))
    s = pd.Series({pd.Timestamp(x['Obsdate'][:10]): x['swpc_ssn'] for x in d}).sort_index()
    return s.groupby(s.index.to_period('M')).mean().rename('ssn')


def nm(code, fname):
    from s22_forbush_source import parse_long
    s = parse_long(NM / fname, code)
    s = s[(s > 0) & (s < 99999)].astype(float)
    m = s.groupby(s.index.to_period('M'))
    mm = m.mean()[m.size() >= 24 * 20]
    return np.log(mm).rename(code.lower())


def design(df, cols):
    X = [np.ones(len(df))]
    for c in cols:
        X.append(df[c].values)
    return np.vstack(X).T


def evaluate(name, df, cols, fit_mask, test_mask):
    d = df.dropna(subset=cols + ['U'])
    fm, tm = fit_mask(d.index), test_mask(d.index)
    X = design(d, cols)
    beta, *_ = np.linalg.lstsq(X[fm], d.U.values[fm], rcond=None)
    pred = X @ beta
    e = pred[tm] - d.U.values[tm]
    rel = e / d.U.values[tm]
    return dict(model=name, n_fit=int(fm.sum()), n_test=int(tm.sum()),
                mae_mv=float(np.median(np.abs(e))), p95_mv=float(np.percentile(np.abs(e), 95)),
                med_rel=float(np.median(np.abs(rel)) * 100), p95_rel=float(np.percentile(np.abs(rel), 95) * 100),
                r=float(np.corrcoef(pred[tm], d.U.values[tm])[0, 1])), beta, d.index, pred


def main():
    U = faa()
    A, ace_days = ace()
    S = ssn()
    df = pd.concat([U, A, S], axis=1)
    for w0, w1 in ((0, 3), (3, 9), (9, 18), (18, 30)):
        df[f'ssn_{w0}_{w1}'] = df.ssn.shift(w0).rolling(w1 - w0).mean()
    df['ace2'] = df.ace ** 2
    for code, f in (('MAWSON', 'MAWSON_L_all.txt'), ('KINGST', 'KINGST_L_all.txt')):
        try:
            df = df.join(nm(code, f), how='left')
        except Exception as ex:          # noqa: BLE001
            print('station', code, 'skipped:', ex)
    df = df[df.index >= pd.Period('1996-01', 'M')]
    print('coverage:', {c: (str(df[c].first_valid_index()), str(df[c].last_valid_index())) for c in df.columns if c != 'ace2'})
    models = {
        'ACE log-flux': ['ace'],
        'ACE log-flux, quadratic': ['ace', 'ace2'],
        'NOAA sunspots, lagged windows': ['ssn_0_3', 'ssn_3_9', 'ssn_9_18', 'ssn_18_30'],
        'Mawson + Kingston': ['mawson', 'kingst'],
        'ACE + Mawson + Kingston': ['ace', 'mawson', 'kingst'],
        'ACE + NOAA sunspots': ['ace', 'ssn_0_3', 'ssn_3_9', 'ssn_9_18'],
    }
    splits = {
        'fit 1998-2012, test 2013-2026': (lambda i: (i.year >= 1998) & (i.year <= 2012), lambda i: i.year >= 2013),
        'fit 2012-2026, test 1998-2011': (lambda i: i.year >= 2012, lambda i: (i.year >= 1998) & (i.year <= 2011)),
        'fit odd years, test even years': (lambda i: (i.year % 2 == 1) & (i.year >= 1998), lambda i: (i.year % 2 == 0) & (i.year >= 1998)),
    }
    rows = []
    for sname, (fm, tm) in splits.items():
        for mname, cols in models.items():
            if not all(c in df for c in cols):
                continue
            r, *_ = evaluate(mname, df, cols, fm, tm)
            r['split'] = sname
            rows.append(r)
    res = pd.DataFrame(rows)
    pd.set_option('display.width', 200)
    print(res[['split', 'model', 'n_fit', 'n_test', 'mae_mv', 'p95_mv', 'med_rel', 'p95_rel', 'r']].round(3).to_string(index=False))
    res.to_csv(ROOT / 'calib' / 'solarmod_open_results.csv', index=False)
    df.to_csv(ROOT / 'calib' / 'solarmod_open_monthly.csv')


if __name__ == '__main__':
    main()
