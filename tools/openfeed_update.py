#!/usr/bin/env python3
"""Keep the open solar-input feeds current (METHODS section 1c). Run daily, after tools/spaceweather_update.py.

Writes to the feed folder only (OPENCARI_FEED_DIR, default <package>/data/feed):
  potential_feed.txt      YYYY MM U sigma src cover R flag
                          U, sigma in MV; src M = Mawson, A = ACE + GOES (Mawson under 70 % of the month);
                          cover = fraction of the month's hours with Mawson; R = Apatity-scale monthly count;
                          flag F = finished month, P = provisional (the running month, recomputed every run)
  forbush_open_feed.txt   YYYY MM DD HH count month_mean ratio F|P   (the format of forbush_feed.txt)
                          count = 17-tube Mawson count; F = the month has 600+ hours, P = fewer (running month)
  open_status.json        what was fetched and what is missing
  openfeed_cache/         raw downloads (Mawson day files, the ACE/CRIS file, GOES day files)
Only months after the FAA package's data are written; the engine reads the package first.

Sources (all usable commercially, with credit):
  Mawson neutron monitor, Australian Antarctic Division (CC BY 4.0), day files from the Bureau of Meteorology
    World Data Centre: https://downloads.sws.bom.gov.au/wdc/wdc_cosray/data/MAW/<year>/
  ACE/CRIS daily heavy-ion fluxes, NASA ACE Science Center (US government work):
    https://izw1.caltech.edu/ACE/ASC/DATA/level2/cris/cris_data_1day.hdf      (needs pyhdf)
  GOES-19 SGPS >500 MeV proton averages, NOAA NCEI (US government work):
    https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/goes19/l2/data/sgps-l2-avg5m/  (needs netCDF4)
ACE and GOES are only used for months Mawson does not cover; without pyhdf or netCDF4 those months are skipped.

Polite: one request at a time, 0.2 s apart, a User-Agent with a contact; files already fetched are not fetched again
(the last 3 days are refreshed, since BoM appends to the running day's file).
"""
import datetime as dt
import gzip
import json
import os
import pathlib
import re
import sys
import time
import urllib.request

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from opencari import openinputs as oi            # noqa: E402
from opencari import spaceweather as sw          # noqa: E402
from opencari import spectrum                    # noqa: E402

UA = 'opencari openfeed/0.1 (+https://github.com/masterpilots/opencari)'
MAW = 'https://downloads.sws.bom.gov.au/wdc/wdc_cosray/data/MAW/{y}/'
ACE = 'https://izw1.caltech.edu/ACE/ASC/DATA/level2/cris/cris_data_1day.hdf'
GOES = 'https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/goes19/l2/data/sgps-l2-avg5m/{y}/{m:02d}/'
REFRESH_DAYS = 3


def get(url: str, timeout: float = 120.0) -> bytes:
    req = urllib.request.Request(url, headers={'User-Agent': UA, 'Accept': '*/*'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
    time.sleep(0.2)
    return data


def months(first: tuple, last: tuple):
    y, m = first
    while (y, m) <= last:
        yield y, m
        y, m = (y + 1, 1) if m == 12 else (y, m + 1)


# ------------------------------------------------------------------------------------------------ Mawson
def fetch_mawson(cache: pathlib.Path, start: dt.date, today: dt.date, status: dict):
    cache.mkdir(parents=True, exist_ok=True)
    got, missing = 0, []
    for y in range(start.year, today.year + 1):
        idx = get(MAW.format(y=y)).decode('latin-1')
        names = {re.match(r'MAW(\d{8})', n).group(1): n for n in set(re.findall(r'MAW\d{8}\.SSE(?:\.gz)?', idx))}
        d = max(start, dt.date(y, 1, 1))
        while d <= min(today, dt.date(y, 12, 31)):
            key = d.strftime('%Y%m%d')
            path = cache / f'MAW{key}.SSE'
            fresh = (today - d).days < REFRESH_DAYS
            if key in names and (fresh or not path.exists()):
                raw = get(MAW.format(y=y) + names[key])
                if raw[:2] == b'\x1f\x8b':
                    raw = gzip.decompress(raw)
                path.write_bytes(raw)
                got += 1
            elif key not in names:
                missing.append(key)
            d += dt.timedelta(days=1)
    status['mawson'] = {'fetched_files': got, 'days_not_on_server': len(missing),
                        'last_missing': missing[-5:]}


def mawson_hours(cache: pathlib.Path, y: int, m: int) -> dict:
    T, P, X = [], [], []
    for f in sorted(cache.glob(f'MAW{y:04d}{m:02d}*.SSE*')):
        raw = f.read_bytes()
        if raw[:2] == b'\x1f\x8b':
            raw = gzip.decompress(raw)
        t, p, x = oi.parse_sse(raw.decode('latin-1', errors='replace'))
        if len(t):
            T.append(t); P.append(p); X.append(x)
    if not T:
        return {}
    return oi.mawson_hourly(np.concatenate(T), np.concatenate(P), np.vstack(X))


# ------------------------------------------------------------------------------------------------ ACE / GOES
def ace_monthly(cache: pathlib.Path, status: dict) -> dict:
    try:
        from pyhdf.HDF import HDF
        import pyhdf.VS  # noqa: F401
    except ImportError:
        status['ace'] = 'pyhdf not installed: fallback months skipped'
        return {}
    path = cache / 'cris_data_1day.hdf'
    if not path.exists() or time.time() - path.stat().st_mtime > 6 * 86400:
        path.write_bytes(get(ACE, timeout=600))
    v = HDF(str(path)).vstart().attach('CRIS_data_1day')
    names = [f[0] for f in v.fieldinfo()]
    acc = {}
    for r in v.read(v.inquire()[0]):
        rec = dict(zip(names, r))
        a = np.concatenate([np.array(rec['flux_' + el], float) for el in ('C', 'O', 'Ne', 'Mg', 'Si', 'Fe')])
        if not (a > 0).all():
            continue
        day = dt.date(int(rec['year']), 1, 1) + dt.timedelta(days=int(rec['day']) - 1)
        acc.setdefault((day.year, day.month), []).append(float(np.log(a).mean()))
    status['ace'] = {'last_month': '%04d-%02d' % max(acc) if acc else None}
    return {k: float(np.mean(v_)) for k, v_ in acc.items() if len(v_) >= 15}


def goes_monthly(cache: pathlib.Path, y: int, m: int, status: dict):
    try:
        import netCDF4
    except ImportError:
        status['goes'] = 'netCDF4 not installed: fallback months skipped'
        return None
    gdir = cache / 'goes19'
    gdir.mkdir(parents=True, exist_ok=True)
    try:
        idx = get(GOES.format(y=y, m=m)).decode('latin-1')
    except Exception:
        return None
    vals = []
    for name in sorted(set(re.findall(r'sci_sgps-l2-avg5m_g19_d\d{8}_v[\d-]+\.nc', idx))):
        p = gdir / name
        if not p.exists():
            p.write_bytes(get(GOES.format(y=y, m=m) + name))
        d = netCDF4.Dataset(str(p))
        v = np.ma.filled(d.variables['AvgIntProtonFlux'][:].astype(float), np.nan)
        n = np.ma.filled(d.variables['IntValidL1bSamplesInAvg'][:].astype(float), 0)
        d.close()
        v[(n < 200) | (v <= 0) | (v > 100)] = np.nan
        with np.errstate(all="ignore"):
            import warnings; warnings.simplefilter("ignore", RuntimeWarning)
            h = np.nanmean(v.reshape(-1, 12, 2), axis=(1, 2)) if len(v) % 12 == 0 else []
        vals.extend([x for x in h if np.isfinite(x)])
    if len(vals) < 360:
        return None
    f = oi.constants()['fallback_ace_goes']['goes19_to_16']
    return float(np.log(np.median(vals) * f))


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description='update the open potential and Forbush feeds (Mawson, ACE, GOES)')
    ap.add_argument('--data', default=os.environ.get('OPENCARI_DATA'), help='the FAA package folder (to find where its data end)')
    ap.add_argument('--first', help='YYYY-MM: start here instead of the month after the package (backtests)')
    ap.add_argument('--last', help='YYYY-MM: stop here (backtests; default the running month)')
    ap.add_argument('--mawson-dir', help='read Mawson day files from this folder and fetch nothing from BoM (backtests)')
    a = ap.parse_args(argv)
    feed = sw.feed_dir()
    feed.mkdir(parents=True, exist_ok=True)
    cache = feed / 'openfeed_cache'
    cache.mkdir(exist_ok=True)
    today = dt.datetime.now(dt.timezone.utc).date()
    hp = spectrum.HeliocentricPotentials(a.data)
    ly, lm = hp.latest()
    first = (ly + (lm == 12), 1 if lm == 12 else lm + 1)
    if a.first:
        first = tuple(int(v) for v in a.first.split('-'))
    lastm = tuple(int(v) for v in a.last.split('-')) if a.last else (today.year, today.month)
    mdir = pathlib.Path(a.mawson_dir) if a.mawson_dir else cache / 'mawson'
    status = {'run': dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'), 'first_month': '%04d-%02d' % first}
    rc = 0
    try:
        if not a.mawson_dir:
            fetch_mawson(mdir, dt.date(first[0], first[1], 1), today, status)
    except Exception as e:
        status['mawson_error'] = f'{type(e).__name__}: {e}'
        rc = 1
    C = oi.constants()
    pot, fb = [], []
    ace = None
    for y, m in months(first, lastm):
        running = (y, m) == (today.year, today.month)
        n_hours_month = ((dt.date(y + (m == 12), 1 if m == 12 else m + 1, 1) - dt.date(y, m, 1)).days * 24
                         if not running else (today - dt.date(y, m, 1)).days * 24 + 24)
        hrs = mawson_hours(mdir, y, m)
        cover = len(hrs) / n_hours_month if n_hours_month else 0.0
        if hrs:
            M = float(np.mean(list(hrs.values())))
            fl = 'F' if (not running and len(hrs) >= C['forbush']['min_month_hours']) else 'P'
            for t, c in sorted(hrs.items()):
                ts = dt.datetime.fromtimestamp(t, dt.timezone.utc)
                fb.append(f'{ts.year:04d} {ts.month:02d} {ts.day:02d} {ts.hour:02d} {c:.2f} {M:.2f} {c / M:.5f} {fl}')
        flag = 'P' if running else 'F'
        if hrs and cover >= C['mawson']['coverage_needed']:
            R = oi.R_from_mawson(M, m)
            src, sig_frac = 'M', C['mawson']['sigma_R_frac']
        else:
            if ace is None:
                try:
                    ace = ace_monthly(cache, status)
                except Exception as e:
                    status['ace_error'] = f'{type(e).__name__}: {e}'; ace = {}; rc = 1
            g = goes_monthly(cache, y, m, status) if (y, m) in ace else None
            if g is None:
                status.setdefault('months_without_estimate', []).append('%04d-%02d' % (y, m))
                continue
            R = oi.R_fallback(ace[(y, m)], g)
            src, sig_frac = 'A', C['fallback_ace_goes']['sigma_R_frac']
        U = float(oi.U_of_R(R))
        pot.append(f'{y:04d} {m:02d} {U:.1f} {oi.sigma_U(R, sig_frac):.1f} {src} {cover:.3f} {R:.2f} {flag}')
    head = ['# open potential feed (tools/openfeed_update.py; METHODS section 1c). YYYY MM U[MV] sigma[MV] src cover R flag',
            '# credits: ' + '; '.join(C['credits'])]
    (feed / 'potential_feed.txt').write_text('\n'.join(head + pot) + '\n')
    (feed / 'forbush_open_feed.txt').write_text('\n'.join(
        ['# open Forbush feed from the Mawson neutron monitor (Australian Antarctic Division, CC BY 4.0). '
         'YYYY MM DD HH count month_mean ratio F|P'] + fb) + '\n')
    status['potential_months'] = len(pot)
    status['forbush_hours'] = len(fb)
    (feed / 'open_status.json').write_text(json.dumps(status, indent=1, sort_keys=True))
    print(json.dumps(status, indent=1, sort_keys=True))
    return rc


if __name__ == '__main__':
    sys.exit(main())
