#!/usr/bin/env python3
"""Keep the open solar-input feeds current (METHODS section 1c). Run daily, after tools/spaceweather_update.py.

Writes to the feed folder only (OPENCARI_FEED_DIR, default <package>/data/feed):
  potential_feed.txt      YYYY MM U sigma src cover R flag
                          U, sigma in MV; src Y = Apatity (NMDB), M = Mawson (Apatity under 70 % of the month),
                          A = ACE + GOES (both under 70 %); cover = fraction of the month's hours from the source used;
                          R = Apatity-scale monthly count (the program's Forbush-file scale);
                          flag F = finished month, P = provisional (the running month, recomputed every run)
  forbush_open_feed.txt   YYYY MM DD HH count month_mean ratio F|P   (the format of forbush_feed.txt)
                          count = Apatity (NMDB) or 17-tube Mawson count, whichever the month's potential used (Mawson
                          when Apatity covers under 70 % of the month); F = the month has 600+ hours, P = fewer
  open_status.json        what was fetched and what is missing
  openfeed_cache/         raw downloads (Mawson day files, the ACE/CRIS file, GOES day files)
Only months after the FAA package's data are written; the engine reads the package first.

Sources (all usable commercially, with credit):
  Apatity neutron monitor, Polar Geophysical Institute, through NMDB (www.nmdb.eu): hourly counts corrected for
    pressure and efficiency (NEST, revised/original table). The station allows this use with credit to the Apatity NM
    station and the Polar Geophysical Institute (written permission, 9 Dec 2026). The program's own Forbush file reads the
    same monitor on its own scale; the monthly gain to that scale is the median ratio over the package's last
    months, worked out at run time from the package (no FAA data is stored here).
  Mawson neutron monitor, Australian Antarctic Division (CC BY 4.0), day files from the Bureau of Meteorology
    World Data Centre: https://downloads.sws.bom.gov.au/wdc/wdc_cosray/data/MAW/<year>/
  ACE/CRIS daily heavy-ion fluxes, NASA ACE Science Center (US government work):
    https://izw1.caltech.edu/ACE/ASC/DATA/level2/cris/cris_data_1day.hdf      (needs pyhdf)
  GOES-19 SGPS >500 MeV proton averages, NOAA NCEI (US government work):
    https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/goes19/l2/data/sgps-l2-avg5m/  (needs netCDF4)
ACE and GOES are only used for months neither monitor covers; without pyhdf or netCDF4 those months are skipped.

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
NEST = ('https://www.nmdb.eu/nest/draw_graph.php?formchk=1&stations[]=APTY&tabchoice=revori&dtype=corr_for_efficiency'
        '&tresolution=60&yunits=0&date_choice=bydate&start_day=1&start_month={m0}&start_year={y0}&start_hour=0&start_min=0'
        '&end_day={d1}&end_month={m1}&end_year={y1}&end_hour=23&end_min=59&output=ascii')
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


def fetch_apatity(cache: pathlib.Path, first: tuple, last: tuple, today: dt.date, status: dict) -> dict:
    """Hourly Apatity counts (NMDB, corrected for pressure and efficiency) for the months first..last: {hour_epoch: count}.
    One request a month, cached; the running and the previous month are fetched again every run."""
    cache.mkdir(parents=True, exist_ok=True)
    out, fetched, empty = {}, 0, []
    for y, m in months(first, last):
        f = cache / f'APTY_{y:04d}{m:02d}.txt'
        recent = (y, m) >= ((today.year, today.month - 1) if today.month > 1 else (today.year - 1, 12))
        if not f.exists() or recent:
            d1 = (dt.date(y + (m == 12), 1 if m == 12 else m + 1, 1) - dt.timedelta(days=1)).day
            txt = get(NEST.format(y0=y, m0=m, y1=y, m1=m, d1=d1), timeout=180).decode('latin-1')
            rows = [ln for ln in re.sub('<[^>]+>', '', txt).splitlines() if re.match(r'^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d;', ln)]
            f.write_text('\n'.join(rows) + '\n')
            fetched += 1
            time.sleep(0.2)
        n0 = len(out)
        out.update(oi.apatity_parse(f.read_text()))
        if len(out) == n0:
            empty.append('%04d-%02d' % (y, m))
    status['apatity'] = {'fetched_months': fetched, 'months_without_hours': empty}
    return oi.despike(out)


def apatity_gain(data_dir, apty: dict, status: dict):
    """Monthly gain from NMDB Apatity to the program's Forbush-file scale: the median over the file's last months with
    data (gain_months of them) of (file month mean of hourly counts) / (NMDB month mean). Worked out at run time from
    the package; None when it cannot be."""
    C = oi.constants()['apatity']
    path = pathlib.Path(data_dir) / 'FORBUSH' / 'FORBUSH.DAT'
    filem = {}
    with open(path, 'r', encoding='latin-1') as fh:
        for line in fh:
            p = line.split()
            if len(p) < 8:
                continue
            try:
                k = (int(p[0]), int(p[1])); c = float(p[6])
            except ValueError:
                continue
            if k[0] >= 2011 and 0 < c < 99999:
                filem.setdefault(k, []).append(c)
    nm = {}
    for t, c in apty.items():
        d = dt.datetime.fromtimestamp(t, dt.timezone.utc)
        nm.setdefault((d.year, d.month), []).append(c)
    full = sorted(k for k, v in filem.items() if len(v) >= C['min_hours'])[-C['gain_months']:]
    ratios = [float(np.mean(filem[k])) / float(np.mean(nm[k])) for k in full if len(nm.get(k, [])) >= C['min_hours']]
    status['apatity_gain_months'] = len(ratios)
    status['apatity_gain_window'] = ['%04d-%02d' % full[0], '%04d-%02d' % full[-1]] if full else []
    if len(ratios) < C['min_gain_months']:
        return None
    g = float(np.median(ratios))
    status['apatity_gain'] = round(g, 5)
    return g


def file_last_month(data_dir):
    """Last month of the program's Forbush file with any hourly count."""
    last = (2011, 1)
    with open(pathlib.Path(data_dir) / 'FORBUSH' / 'FORBUSH.DAT', 'r', encoding='latin-1') as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 8:
                try:
                    k = (int(p[0]), int(p[1]))
                    if 0 < float(p[6]) < 99999 and k > last:
                        last = k
                except ValueError:
                    pass
    return last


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
    ap = argparse.ArgumentParser(description='update the open potential and Forbush feeds (Apatity via NMDB, Mawson, ACE, GOES)')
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
    hp = spectrum.HeliocentricPotentials(a.data, open_feed=False)   # the table alone: the feed's own months are rewritten
    ly, lm = hp.latest()
    first = (ly + (lm == 12), 1 if lm == 12 else lm + 1)
    if a.first:
        first = tuple(int(v) for v in a.first.split('-'))
    lastm = tuple(int(v) for v in a.last.split('-')) if a.last else (today.year, today.month)
    mdir = pathlib.Path(a.mawson_dir) if a.mawson_dir else cache / 'mawson'
    status = {'run': dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'), 'first_month': '%04d-%02d' % first}
    flast = file_last_month(a.data)
    fb_first = (flast[0] + (flast[1] == 12), 1 if flast[1] == 12 else flast[1] + 1)   # the Forbush file can end before the table
    if a.first:
        fb_first = first
    status['forbush_first_month'] = '%04d-%02d' % fb_first
    rc = 0
    try:
        if not a.mawson_dir:
            fetch_mawson(mdir, dt.date(*min(first, fb_first), 1), today, status)
    except Exception as e:
        status['mawson_error'] = f'{type(e).__name__}: {e}'
        rc = 1
    C = oi.constants()
    pot, fb = [], []
    ace = None
    apty, gain = {}, None
    try:
        g0 = file_last_month(a.data)
        for _ in range(C['apatity']['gain_months'] - 1):
            g0 = (g0[0] - 1, 12) if g0[1] == 1 else (g0[0], g0[1] - 1)
        apty = fetch_apatity(cache / 'apatity', min(g0, first), lastm, today, status)
        gain = apatity_gain(a.data, apty, status)
    except Exception as e:
        status['apatity_error'] = f'{type(e).__name__}: {e}'
        rc = 1
    abym = {}
    for t, c in apty.items():
        d = dt.datetime.fromtimestamp(t, dt.timezone.utc)
        abym.setdefault((d.year, d.month), {})[t] = c
    for y, m in months(min(first, fb_first), lastm):
        pot_month = (y, m) >= first
        running = (y, m) == (today.year, today.month)
        n_hours_month = ((dt.date(y + (m == 12), 1 if m == 12 else m + 1, 1) - dt.date(y, m, 1)).days * 24
                         if not running else (today - dt.date(y, m, 1)).days * 24 + 24)
        ahrs = abym.get((y, m), {})
        acover = len(ahrs) / n_hours_month if n_hours_month else 0.0
        use_apty = gain is not None and acover >= C['apatity']['coverage_needed']
        hrs = ahrs if use_apty else mawson_hours(mdir, y, m)
        cover = len(hrs) / n_hours_month if n_hours_month else 0.0
        if hrs:
            M = float(np.mean(list(hrs.values())))
            fl = 'F' if (not running and len(hrs) >= C['forbush']['min_month_hours']) else 'P'
            for t, c in sorted(hrs.items()):
                ts = dt.datetime.fromtimestamp(t, dt.timezone.utc)
                fb.append(f'{ts.year:04d} {ts.month:02d} {ts.day:02d} {ts.hour:02d} {c:.2f} {M:.2f} {c / M:.5f} {fl}')
        flag = 'P' if running else 'F'
        if not pot_month:
            continue
        if use_apty:
            R = M * gain
            src, sig_frac = 'Y', C['apatity']['sigma_R_frac']
        elif hrs and cover >= C['mawson']['coverage_needed']:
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
        ['# open Forbush feed: Apatity neutron monitor (Polar Geophysical Institute, via NMDB), or Mawson (Australian '
         'Antarctic Division, CC BY 4.0) where Apatity is short. YYYY MM DD HH count month_mean ratio F|P'] + fb) + '\n')
    status['potential_months'] = len(pot)
    status['forbush_hours'] = len(fb)
    (feed / 'open_status.json').write_text(json.dumps(status, indent=1, sort_keys=True))
    print(json.dumps(status, indent=1, sort_keys=True))
    return rc


if __name__ == '__main__':
    sys.exit(main())
