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
    """CARI convention (finding F-EPOCH): year + (day of year)/365, monthly averages use day 15,
    yearly averages (month 0) use mid-year."""
    if month == 0:
        return year + 0.5
    d = 15 if day == 0 else day
    doy = sum([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31][:month - 1]) + d
    return year + doy / 365.0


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

    def rv_quiet(self, lat: float, lon: float, dec_year: float, faa_only: bool = False) -> float:
        """Vertical cutoff at 20 km, linear in decimal year between epochs, clamped outside."""
        e = self.epochs[:self.n_faa] if faa_only else self.epochs
        if dec_year <= e[0]:
            return self.rv_epoch(0, lat, lon)
        if dec_year >= e[-1]:
            return self.rv_epoch(len(e) - 1, lat, lon)
        k = int(np.searchsorted(e, dec_year, side='right') - 1)
        t = (dec_year - e[k]) / (e[k + 1] - e[k])
        return (1 - t) * self.rv_epoch(k, lat, lon) + t * self.rv_epoch(k + 1, lat, lon)


def storm_adjust(rv_quiet: float, kp: float | None) -> float:
    """Al Anid et al. (2009) storm correction, applied when Kp >= 5 (AM-19/04 Eqs 8-9)."""
    if kp is None or kp < 5:
        return rv_quiet
    return 0.5 * (rv_quiet + 1.0 - 0.54 * math.exp(-rv_quiet / 2.9))


def altitude_adjust(rv_20km: float, alt_km: float) -> float:
    """AM-19/04 Eq. 7: Rv_adj = Rv * (R_table / R_vehicle)^2.0353 with radii in Earth radii."""
    r_table = EARTH_RADIUS_KM + TABLE_ALT_KM
    r_veh = EARTH_RADIUS_KM + alt_km
    return rv_20km * (r_table / r_veh) ** ALT_EXPONENT


def apparent_cutoff(rv: float) -> float:
    """Three-zone fit to Dorman et al. (2008), AM-19/04 Eqs 4-6. Constants as the binary applies
    them (finding F-APCUT; the report prints two of them with typos)."""
    if rv <= 8.66:
        return rv * (1.00005566 + 2.912e-4 * rv)
    if rv < 10.4:
        return rv * (0.77372441 + 2.64169e-2 * rv)
    return rv * (1.0343751 + 1.362115e-3 * rv)
