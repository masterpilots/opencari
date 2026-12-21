"""Geomagnetic cutoff rigidity: shipped 1x1 degree grids, epoch interpolation, storm, altitude
and apparent-cutoff adjustments (DOT/FAA/AM-19/04; thesis 6.3).

Grids: CUTOFFS/WGRC1965.1X1, IGRF1980, DGRF1990, IGRF1995, IGRF2000, IGRF2010 (effective
vertical cutoff rigidity at 20 km, GV, latitude -89..89, longitude 0..359 east).
"""
from __future__ import annotations

import math
import pathlib
import re

import numpy as np

EARTH_RADIUS_KM = 6371.0
TABLE_ALT_KM = 20.0
ALT_EXPONENT = 2.0353            # AM-19/04 Eq. 7

EPOCH_FILES = {1965: 'WGRC1965.1X1', 1980: 'IGRF1980.1X1', 1990: 'DGRF1990.1X1',
               1995: 'IGRF1995.1X1', 2000: 'IGRF2000.1X1', 2010: 'IGRF2010.1X1'}


def parse_grid(path: pathlib.Path) -> np.ndarray:
    """Return grid[lat index 0..178 for -89..89, lon 0..359] in GV."""
    grid = np.full((179, 360), np.nan)
    header = None
    txt = path.read_text(encoding='latin-1').replace('\r', '').replace('\x0c', '\n')
    for line in txt.split('\n'):
        # Fortran carriage control: a '0' or '1' in column 1 followed by a blank is not data
        if line[:1] in ('0', '1') and (len(line) == 1 or line[1] == ' '):
            line = ' ' + line[1:]
        p = line.split()
        if not p:
            continue
        if len(p) >= 10 and all(x.isdigit() for x in p):
            header = [int(x) for x in p]
            continue
        if header is None:
            continue
        m = re.match(r'^\s*(-?\d+)\s+(.*)$', line)
        if not m:
            continue
        vals = re.findall(r'-?\d*\.\d+', m.group(2))
        if len(vals) != len(header):
            continue
        lat = int(m.group(1))
        if not -89 <= lat <= 89:
            continue
        for lon, v in zip(header, vals):
            grid[lat + 89, lon] = float(v)
    if np.isnan(grid).any():
        raise ValueError(f'{path}: {np.isnan(grid).sum()} grid cells missing')
    return np.maximum(grid, 0.0)


def decimal_year(year: int, month: int, day: int) -> float:
    """CARI convention (findings F-EPOCH, dt2dyear_ read 20 Dec 2026): year + (day of year)/(days in the year), with
    29 February and a 366-day divisor in leap years; monthly averages use day 15, yearly averages (month 0) mid-year.
    The hour is not used."""
    if month == 0:
        return year + 0.5
    leap = (year % 4 == 0 and year % 100 != 0) or year % 400 == 0
    d = 15 if day == 0 else day
    doy = sum([31, 29 if leap else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31][:month - 1]) + d
    return year + doy / (366.0 if leap else 365.0)


OPEN_DIR = pathlib.Path(__file__).resolve().parent.parent / 'data' / 'derived' / 'cutoff_grids'
SRC_FAA = 'faa-grid'
SRC_OPEN = 'open-computed'
SRC_FORECAST = 'open-forecast'


class CutoffGrids:
    """The program's grids (1965-2010), then, unless open=False, the open grids computed for later epochs
    (data/derived/cutoff_grids/, METHODS section 2a): same method, IGRF-14 field. Linear in decimal year between
    epochs; held at the last epoch after it. faa_only=True in rv_quiet() uses the program's grids alone."""

    def __init__(self, data_dir, cache_dir=None, open: bool = True, open_dir=None):
        d = pathlib.Path(data_dir) / 'CUTOFFS'
        cache_dir = pathlib.Path(cache_dir) if cache_dir else pathlib.Path(data_dir) / '.opencari-cache'
        cache_dir.mkdir(parents=True, exist_ok=True)
        cache = cache_dir / 'cutoffs.npz'
        self.epochs = np.array(sorted(EPOCH_FILES), dtype=float)
        if cache.exists():
            self.grids = np.load(cache)['grids']
        else:
            self.grids = np.stack([parse_grid(d / EPOCH_FILES[int(e)]) for e in self.epochs])
            np.savez_compressed(cache, grids=self.grids)
        self.n_faa = len(self.epochs)
        self.open_kind: dict[float, str] = {}
        od = pathlib.Path(open_dir) if open_dir else OPEN_DIR
        man = od / 'manifest.json'
        if open and man.exists():
            import json
            m = json.loads(man.read_text())
            extra = sorted((float(g['epoch']), g) for g in m['grids'] if float(g['epoch']) > self.epochs[-1])
            if extra:
                more = [np.load(od / g['file'])['smooth'] for _, g in extra]
                self.epochs = np.concatenate([self.epochs, [e for e, _ in extra]])
                self.grids = np.concatenate([self.grids, np.stack(more)])
                self.open_kind = {e: (SRC_FORECAST if g.get('forecast') else SRC_OPEN) for e, g in extra}

    def rv_epoch(self, ei: int, lat: float, lon: float) -> float:
        """Bilinear interpolation on the 1x1 grid of epoch index ei."""
        g = self.grids[ei]
        lat = min(max(lat, -89.0), 89.0)
        lon = lon % 360.0
        i0 = int(math.floor(lat)); i0 = min(i0, 88)
        fi = lat - i0
        j0 = int(math.floor(lon)); j1 = (j0 + 1) % 360
        fj = lon - j0
        r0, r1 = i0 + 89, i0 + 90
        return ((1 - fi) * ((1 - fj) * g[r0, j0] + fj * g[r0, j1]) +
                fi * ((1 - fj) * g[r1, j0] + fj * g[r1, j1]))

    def source(self, dec_year: float, faa_only: bool = False) -> str:
        """Which grids a date's cutoff comes from: 'faa-grid', 'open-computed' or 'open-forecast' (a forecast epoch
        enters the interpolation)."""
        if faa_only or not self.open_kind or dec_year <= self.epochs[self.n_faa - 1]:
            return SRC_FAA
        later = [e for e in self.open_kind if e >= dec_year]
        nxt = min(later) if later else max(self.open_kind)
        return self.open_kind[nxt]

    def rv_quiet(self, lat: float, lon: float, dec_year: float, faa_only: bool = False, skip_1980: bool = False) -> float:
        """Vertical cutoff at 20 km, linear in decimal year between epochs, clamped outside.
        skip_1980: leave out the program's 1980 map, which departs from the trend of its 1965 and 1990 maps by more
        than 1 GV over the equatorial Atlantic (paper Section 3.4, Table S28); dates between 1965 and 1990 then
        interpolate between those two maps. Not the program's behavior: off in compat='faa'."""
        idx = list(range(self.n_faa if faa_only else len(self.epochs)))
        if skip_1980:
            idx = [i for i in idx if int(round(self.epochs[i])) != 1980]
        e = [self.epochs[i] for i in idx]
        if dec_year <= e[0]:
            return self.rv_epoch(idx[0], lat, lon)
        if dec_year >= e[-1]:
            return self.rv_epoch(idx[-1], lat, lon)
        k = int(np.searchsorted(e, dec_year, side='right') - 1)
        t = (dec_year - e[k]) / (e[k + 1] - e[k])
        return (1 - t) * self.rv_epoch(idx[k], lat, lon) + t * self.rv_epoch(idx[k + 1], lat, lon)


def storm_adjust(rv_quiet: float, kp: float | None) -> float:
    """Al Anid et al. (2009) storm correction, applied when Kp >= 5 (AM-19/04 Eqs 8-9)."""
    if kp is None or kp < 5:
        return rv_quiet
    return (rv_quiet + 1.0 - math.exp(rv_quiet / -2.9000000953674316) * 0.5400000214576721) * 0.5   # float32 constants, as the program


def storm_adjust_source(rv_quiet: float, kp: float | None) -> float:
    """The same average in the form of its source: the CREME storm correction (Adams, Letaw & Smart, 1983, NRL MR 5099,
    eq. 2; ECSS-E-ST-10-04C) gives the storm cutoff as Pc[1 - 0.54 exp(-Pc/2.9)], with the factor Pc that the printed
    "noisy sun" value of Al Anid et al. (2009, eq. 5) lacks. Not the program's behavior: off in compat='faa'."""
    if kp is None or kp < 5:
        return rv_quiet
    return 0.5 * (rv_quiet + rv_quiet * (1.0 - 0.54 * math.exp(-rv_quiet / 2.9)))


def altitude_adjust(rv_20km: float, alt_km: float) -> float:
    """AM-19/04 Eq. 7: Rv_adj = Rv * (R_table / R_vehicle)^2.0353 with radii in Earth radii."""
    r_table = EARTH_RADIUS_KM + TABLE_ALT_KM
    r_veh = EARTH_RADIUS_KM + alt_km
    return rv_20km * (r_table / r_veh) ** ALT_EXPONENT


def apparent_cutoff(rv: float) -> float:
    """Three-zone fit to Dorman et al. (2008), AM-19/04 Eqs 4-6. Constants as the binary applies
    them (finding F-APCUT; the report prints two of them with typos)."""
    # thresholds and coefficients as the program holds them (apcut_, read 20 Dec 2026): float32 bounds, double factors
    if 8.663000106811523 > rv:
        return rv * (0.0002912 * rv + 1.00005566)
    if rv > 10.399999618530273:
        return rv * (0.0013621150283142924 * rv + 1.0343751013278961)
    return rv * (0.026416899636387825 * rv + 0.7737244069576263)
