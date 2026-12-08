"""Mawson neutron monitor (Australian Antarctic Division; daily SSE files from the Bureau of Meteorology's World Data
Centre, downloads.sws.bom.gov.au/wdc/wdc_cosray/data/MAW/) to an hourly series of pressure-corrected counts of the
standard (lead-moderated) monitor: corrected and uncorrected counts and station pressure. Columns: year, day of year, hour, minute, corrected, uncorrected, pressure [, bare
monitor corrected, bare uncorrected, interval end] from 14 Feb 2020. Files are read from $MAWSON_DIR, not redistributed.
"""
import glob
import gzip
import os

import numpy as np
import pandas as pd

MAW = os.environ.get('MAWSON_DIR', 'open-inputs-data/maw')


def minutes(path):
    rows = []
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt', errors='replace') as f:
        for ln in f:
            p = ln.split()
            if len(p) < 7:
                continue
            try:
                rows.append((int(p[0]), int(p[1]), int(p[2]), int(p[3]), float(p[4]), float(p[5]), float(p[6])))
            except ValueError:
                pass
    return rows


def hourly(cache=os.path.join(MAW, '..', 'mawson_hourly.csv')):
    files = sorted(glob.glob(os.path.join(MAW, 'MAW*.SSE*')))
    if os.path.exists(cache) and os.path.getmtime(cache) > max(os.path.getmtime(f) for f in files):
        return pd.read_csv(cache, index_col=0, parse_dates=True)
    rows = [r for f in files for r in minutes(f)]
    d = pd.DataFrame(rows, columns=['y', 'doy', 'h', 'mi', 'c', 'u', 'p'])
    d['t'] = pd.to_datetime(d.y.astype(str) + '-01-01') + pd.to_timedelta(d.doy - 1, 'D') + pd.to_timedelta(d.h, 'h')
    d = d[(d.c > 1000) & (d.c < 50000) & (d.u > 1000) & (d.u < 50000) & (d.p > 600) & (d.p < 800)]
    g = d.groupby('t')
    s = g[['c', 'u', 'p']].mean()[g.size() >= 45]          # an hour needs 45 of its 60 minutes
    s.to_csv(cache)
    return s                                               # corrected count, uncorrected count, pressure (hPa)
