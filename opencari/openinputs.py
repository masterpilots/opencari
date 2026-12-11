"""Open stand-ins for the FAA package's solar inputs after its data end (METHODS section 1c).

The program's monthly heliocentric potential U is a fixed curve of one number: the month's mean hourly count of the
Apatity neutron monitor on the scale of FORBUSH/FORBUSH.DAT (column 6, R). Its hourly Forbush factor is each hour's
count over that mean. Past the package's last month this module rebuilds both from open data:

  R from Apatity itself, through NMDB, put on the file's scale with a gain worked out at run time from the package's
    last months (the station allows this use with credit; written permission from the Polar Geophysical Institute, 9 Dec 2026).
  R from the Mawson neutron monitor (Australian Antarctic Division, CC BY 4.0), cleaned tube by tube and put on the
    Apatity scale with a fitted gain and seasonal term, when Apatity covers less than 70 % of a month; U = curve(R).
  R from ACE/CRIS heavy ions and GOES >500 MeV protons (NASA, NOAA) when neither monitor covers 70 % of a month.
  The hourly factor from the same monitor's hour over its month mean.

Pure functions, no network: tools/openfeed_update.py fetches the data and writes the feed files the engine reads.
Constants: data/derived/open_inputs.json (with their sources and test results).
"""
from __future__ import annotations

import io
import json
import pathlib
import warnings

import numpy as np

CONST_FILE = pathlib.Path(__file__).resolve().parent.parent / 'data' / 'derived' / 'open_inputs.json'
_C = None


def constants() -> dict:
    global _C
    if _C is None:
        _C = json.loads(CONST_FILE.read_text())
    return _C


# ------------------------------------------------------------------ the curve and the monthly models

def U_of_R(R):
    """Heliocentric potential (MV) from the Apatity-scale monthly count R."""
    c = constants()['curve_U_of_R']
    return np.polyval(c['coef'], np.asarray(R, float) / 1000.0 - 7.4)


def dU_dR(R):
    c = constants()['curve_U_of_R']
    return np.polyval(np.polyder(c['coef']), np.asarray(R, float) / 1000.0 - 7.4) / 1000.0


def sigma_U(R, frac):
    """1-sigma of U (MV) for a fractional error `frac` of R."""
    return float(abs(dU_dR(R)) * R * frac)


def _season(month: int) -> float:
    s = constants()['mawson']['season']
    phi = 2 * np.pi * (month - 0.5) / 12
    return s['s1'] * np.sin(phi) + s['c1'] * np.cos(phi) + s['s2'] * np.sin(2 * phi) + s['c2'] * np.cos(2 * phi)


def R_from_mawson(M: float, month: int) -> float:
    """Apatity-scale monthly count from the month mean of the 17-tube Mawson count."""
    return float(np.exp(constants()['mawson']['gain_ln'] + np.log(M) + _season(month)))


def R_fallback(ace_ln: float, goes_ln: float) -> float:
    """Apatity-scale monthly count from ACE/CRIS (month mean of ln heavy-ion flux) and GOES (ln of the month median
    >500 MeV flux on the GOES-16 scale)."""
    f = constants()['fallback_ace_goes']
    c, m = f['coef'], f['means']
    return float(np.exp(c[0] + c[1] * (ace_ln - m['ace']) + c[2] * (goes_ln - m['goes'])))


# ------------------------------------------------------------------ Mawson minute files -> hourly 17-tube count

def parse_sse(text: str):
    """One BoM Mawson day file (MAW*.SSE). Returns (minute_epoch_s, pressure_mmHg, tubes[n,18]) for the 37-column
    format (per-tube counts, from 2024-10-06); empty arrays for other formats."""
    t, p, tubes = [], [], []
    for ln in io.StringIO(text):
        f = ln.split()
        if len(f) < 28:
            continue
        try:
            y, d, h, mi = int(f[0]), int(f[1]), int(f[2]), int(f[3])
            pr = float(f[6])
            tb = [float(x) for x in f[10:28]]
        except ValueError:
            continue
        if not (2000 <= y <= 2100 and 1 <= d <= 366 and 0 <= h <= 23 and 0 <= mi <= 59):
            continue
        t.append(int((np.datetime64(f'{y:04d}-01-01') + np.timedelta64(d - 1, 'D') + np.timedelta64(h, 'h')
                      + np.timedelta64(mi, 'm')).astype('datetime64[s]').astype('int64')))
        p.append(pr)
        tubes.append(tb)
    return np.array(t, dtype='int64'), np.array(p, float), np.array(tubes, float).reshape(-1, 18)


def mawson_hourly(t, p, tubes):
    """Hourly 17-tube-equivalent, pressure-corrected Mawson count from minute data (all tubes): dict hour_epoch -> count.
    Bad tube-minutes, tube-days and tube-hours are left out and the rest scaled by their shares (no outside input)."""
    C = constants()['mawson']
    rules = C['tube_rules']
    w = np.array([np.nan if s is None else s for s in C['tube_shares']], float)
    _, first = np.unique(t[::-1], return_index=True)
    keep = np.sort(len(t) - 1 - first)                          # last copy of a repeated minute
    t, p, X = t[keep], p[keep], tubes[keep]
    lo, hi = C['pressure']['valid_mmHg']
    ok = (p > lo) & (p < hi)
    t, p, X = t[ok], p[ok], X[ok]
    if not len(t):
        return {}
    f = np.exp(C['pressure']['beta_per_mmHg'] * (p - C['pressure']['p0_mmHg']))[:, None]
    a, b = rules['tube_minute_valid']
    X = np.where((X > a) & (X < b), X, np.nan) * f
    hrs = t // 3600
    uh, inv = np.unique(hrs, return_inverse=True)
    nH = len(uh)
    # robust per-hour screening of minutes, then hourly tube means
    mean = np.full((nH, 18), np.nan)
    warnings.filterwarnings('ignore', message='All-NaN slice', category=RuntimeWarning)
    warnings.filterwarnings('ignore', message='Mean of empty slice', category=RuntimeWarning)
    for k in range(nH):
        Y = X[inv == k]
        med = np.nanmedian(Y, axis=0)
        mad = np.nanmedian(np.abs(Y - med), axis=0)
        sig = np.maximum(1.4826 * mad, 1.5 * np.sqrt(np.clip(med, 1, None)))
        Y = np.where(np.abs(Y - med) <= 6 * sig, Y, np.nan)
        n = np.sum(np.isfinite(Y), axis=0)
        with np.errstate(invalid='ignore'):
            m = np.nanmean(Y, axis=0) if len(Y) else np.full(18, np.nan)
        mean[k] = np.where(n >= rules['hour_min_minutes'], m, np.nan)
    est = mean / w                                              # each tube's estimate of the 17-tube total
    est[:, ~np.isfinite(w)] = np.nan
    # day screening: a tube is out for a day when its daily estimate is > tolerance from the median over tubes
    day = uh // 24
    okh = np.isfinite(est)
    for d in np.unique(day):
        r = day == d
        de = np.array([np.nanmean(est[r, j]) if np.isfinite(est[r, j]).any() else np.nan for j in range(18)])
        if np.sum(np.isfinite(de)) < 12:
            okh[r] = False
            continue
        bad = np.abs(de / np.nanmedian(de) - 1) > rules['day_tolerance']
        okh[np.ix_(r, bad | ~np.isfinite(de))] = False
    out = {}
    for k in range(nH):
        o = okh[k]
        if o.sum() < rules['min_tubes']:
            continue
        hm = np.median(est[k, o])
        sig_h = 1.5 * np.sqrt(np.clip(mean[k] * 60, 1, None)) / 60 / w
        o = o & (np.abs(est[k] - hm) <= rules['hour_sigma'] * sig_h)
        if o.sum() < rules['min_tubes']:
            continue
        out[int(uh[k]) * 3600] = float(np.nansum(mean[k, o]) / np.nansum(w[o]))
    return out

def apatity_parse(text: str) -> dict:
    """NMDB NEST ascii rows 'YYYY-MM-DD HH:MM:SS;value' (hour starts, UTC) -> {hour_epoch: count}; 'null' and <=0 dropped."""
    import datetime as _dt
    out = {}
    for ln in text.splitlines():
        p = ln.strip().split(';')
        if len(p) < 2:
            continue
        try:
            v = float(p[1])
            t = _dt.datetime.strptime(p[0].strip(), '%Y-%m-%d %H:%M:%S').replace(tzinfo=_dt.timezone.utc)
        except ValueError:
            continue
        if v > 0:
            out[int(t.timestamp())] = v
    return out


def despike(hours: dict, window: int = 25, limit: float = 0.10) -> dict:
    """Drop hours more than `limit` from the centred running median of `window` hours (NMDB keeps a few bad hours)."""
    if not hours:
        return {}
    ts = sorted(hours)
    v = np.array([hours[t] for t in ts])
    h = window // 2
    keep = {}
    for i, t in enumerate(ts):
        med = float(np.median(v[max(0, i - h):i + h + 1]))
        if med > 0 and abs(v[i] / med - 1.0) < limit:
            keep[t] = float(v[i])
    return keep
