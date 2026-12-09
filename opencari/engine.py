"""The CARI-7A clean-room engine: dose rate at a point in the atmosphere.

Engine(data_dir) loads the shipped data files once (shower tables, cutoff grids, FT-GM,
heliocentric potentials, Kp, Forbush) and the derived LIS. dose_rate() evaluates one point
the way CARI-7A does with its default options (GCR model 4, NVCR = 0 isotropic showers
with the apparent cutoff, no superposition, no vehicle shielding).
"""
from __future__ import annotations

import dataclasses
import functools
import pathlib

import csv

import numpy as np

from . import atmosphere, geomag, response, spaceweather, spectrum, tables

DERIVED_DIR = pathlib.Path(__file__).resolve().parent.parent / 'data' / 'derived'


@dataclasses.dataclass
class Overrides:
    kp: float | None = None          # force Kp (storm correction when >= 5)
    rv: float | None = None          # force the effective vertical cutoff at 20 km (GV)
    forbush: float | None = None     # force the Forbush factor
    faa_maps: bool = False           # use the program's cutoff grids only (held at 2010), as CARI-7A does


@dataclasses.dataclass
class Result:
    value: float                     # dose rate or flux in `unit`
    unit: str
    quantity: str                    # CARI label
    particle: str
    depth: float                     # g/cm2
    alt_km: float
    rv_quiet: float                  # effective vertical cutoff at 20 km, GV (quiet)
    rv_storm: float                  # after the Kp correction (what CARI prints as VCR)
    rv_adj: float                    # after the altitude adjustment
    rapp: float                      # apparent cutoff used for the whole sky
    sky_w: float
    U_mv: float
    forbush: float
    kp: float | None
    by_ion: np.ndarray | None = None  # per-ion contribution (H..Fe) when requested
    ext: float = 0.0                 # EXT_FINAL term included in value
    sigma: float = 0.0               # the FAA program's SIGMA convention (findings F-SIGMA): 50 % on every
                                     # primary-spectrum datum (ion x energy), combined in quadrature
    warnings: tuple = ()             # held extrapolations and other things the caller should know
    potential_source: str = 'faa-table'   # 'faa-table' | 'reconstructed-solar-modulation' | 'open-estimate' | 'bon2014-phi'
    cutoff_source: str = 'faa-grid'       # 'faa-grid' | 'open-computed' | 'open-forecast' (METHODS section 2a)
    kp_source: str = 'not-used'           # dated hours: 'faa-file' | 'feed' | 'feed-nowcast' | 'none' (no storm correction) | 'override'
    forbush_source: str = 'not-used'      # dated runs: 'faa-file' | 'feed' | 'feed-provisional' | 'feed-open' | 'feed-open-provisional' | 'none' (factor 1) | 'override'
    forbush_hours: int = 0                # dated runs: hours with Forbush data (1 for an hourly run, up to 24 for a daily one)
    potential_sigma: float | None = None  # MV, reconstructed and open-estimate months only
    value_range: tuple | None = None      # (low, high) of `value` for U -/+ sigma, reconstructed months only

    @property
    def provisional(self) -> bool:
        """True when a dated-hour input came from a feed value that its source may still revise: GFZ's
        nowcast Kp (replaced by the definitive value about a month later) or a provisional Forbush
        hour (Oulu, Apatity or Mawson). The program's own files and the definitive feed are final; recompute once this is False.
        An open-estimate potential is never final in that sense: see potential_source and potential_sigma."""
        return self.kp_source == 'feed-nowcast' or self.forbush_source in ('feed-provisional', 'feed-open-provisional')


class ExtFinalTable:
    """The FAA program's EXT_FINAL=YES addition, as a function of depth per quantity (derived data,
    data/derived/ext_final_table.csv; see calib/findings.md F-EXT). Totals only."""

    def __init__(self, derived_dir, gcr_model: int = 4):
        d = pathlib.Path(derived_dir)
        suffix = '' if gcr_model == 4 else f'_model{gcr_model}'
        self.kinds, self.logX, self.vals = self._read(d / f'ext_final_table{suffix}.csv')
        self.kinds4, self.logX4, self.vals4 = self._read(d / 'ext_final_table.csv')
        # per-particle tables exist for model 4; for another model they are scaled by the ratio of the
        # totals (the term scales with the spectrum model by a depth-independent factor, F-EXT)
        self.pkinds, self.plogX, self.pvals = self._read(d / 'ext_final_particles.csv')
        self.scaled = gcr_model != 4

    @staticmethod
    def _read(path):
        rows = []
        with open(path, newline='') as f:
            rd = csv.reader(x for x in f if not x.startswith('#'))
            kinds = next(rd)[1:]
            for row in rd:
                rows.append([float(x) for x in row])
        a = np.array(rows)
        order = np.argsort(a[:, 0])
        return kinds, np.log(np.maximum(a[order, 0], 1e-9)), a[order, 1:]

    def has(self, quantity: str, particle: int) -> bool:
        return particle == 0 or f'{quantity}:{particle}' in self.pkinds

    def value(self, quantity: str, depth: float, particle: int = 0) -> float:
        if particle == 0:
            return self._interp(self.logX, self.vals[:, self.kinds.index(quantity)], depth)
        v = self._interp(self.plogX, self.pvals[:, self.pkinds.index(f'{quantity}:{particle}')], depth)
        if self.scaled:
            t4 = self._interp(self.logX4, self.vals4[:, self.kinds4.index(quantity)], depth)
            t = self._interp(self.logX, self.vals[:, self.kinds.index(quantity)], depth)
            v *= (t / t4) if t4 > 0 else 1.0
        return v

    @staticmethod
    def _interp(logX, y, depth) -> float:
        lx = np.log(max(depth, 1e-9))
        lx = min(max(lx, logX[0]), logX[-1])
        pos = np.interp(lx, logX, y) if np.any(y <= 0) else np.exp(np.interp(lx, logX, np.log(y)))
        return float(pos)


class Engine:
    def __init__(self, data_dir, cache_dir=None, derived_dir=None, ext_final: bool = True, gcr_model: int = 4,
                 open_cutoffs: bool = True):
        self.data_dir = pathlib.Path(data_dir)
        self.cache_dir = pathlib.Path(cache_dir) if cache_dir else self.data_dir / '.opencari-cache'
        self.ext_final = ext_final
        self.ext = ExtFinalTable(derived_dir or DERIVED_DIR, int(gcr_model))
        self.tabs = tables.ShowerTables(self.data_dir, self.cache_dir)
        self.atm = atmosphere.Atmosphere(self.data_dir)
        self.cut = geomag.CutoffGrids(self.data_dir, self.cache_dir, open=open_cutoffs)
        self.gcr_model = int(gcr_model)
        if self.gcr_model == 4:
            self.spec = spectrum.HelioIsoSpectrum(self.data_dir, derived_dir or DERIVED_DIR)
        elif self.gcr_model == 3:
            self.spec = spectrum.Bon14Spectrum(derived_dir or DERIVED_DIR)
        elif self.gcr_model == 1:
            self.spec = spectrum.Iso15390Spectrum(self.data_dir)
        else:
            raise ValueError('gcr_model must be 4 (ISO LIS with heliocentric potential, the default), 3 (Badhwar-O\'Neill 2014) or 1 (ISO 15390 with sunspot modulation)')
        self.kp = spaceweather.KpIndex(self.data_dir)
        self._forbush = None

    @property
    def forbush(self):
        if self._forbush is None:
            self._forbush = spaceweather.Forbush(self.data_dir, self.cache_dir)
        return self._forbush

    @functools.lru_cache(maxsize=64)
    def response(self, quantity: str, particle: int = 0) -> response.Response:
        return response.Response(self.tabs, quantity, particle)

    # ----------------------------------------------------------------------------- geometry
    def resolve_altitude(self, alt_ft=None, depth=None, alt_km=None):
        """Return (depth g/cm2, altitude km for the horizon and cutoff adjustment)."""
        if depth is not None:
            return float(depth), float(self.atm.km_from_depth(depth))
        if alt_km is not None:
            return float(self.atm.depth_from_km(alt_km)), float(alt_km)
        if alt_ft is not None:
            return float(self.atm.depth_from_feet(alt_ft)), float(alt_ft) * 0.0003048
        raise ValueError('give alt_ft, alt_km or depth')

    def cutoffs(self, lat, lon, year, month, day, ut_hour, alt_km, ov: Overrides):
        """Quiet, storm-corrected, altitude-adjusted and apparent cutoffs (GV) plus the Kp used."""
        if ov.rv is not None and ov.rv >= 0:
            rv_q = float(ov.rv)
        else:
            rv_q = self.cut.rv_quiet(lat, lon, geomag.decimal_year(year, month, day), faa_only=ov.faa_maps)
        kp, kp_src = None, 'not-used'
        if ov.kp is not None and ov.kp >= 0:
            kp, kp_src = float(ov.kp), 'override'
        elif day > 0 and ut_hour is not None:
            kp, kp_src = self.kp.lookup(year, month, day, ut_hour)
        rv_s = geomag.storm_adjust(rv_q, kp)
        # Altitude adjustment: only applied above the 20-km table altitude (finding F-ALT-ADJ)
        rv_a = rv_s * min(1.0, (geomag.EARTH_RADIUS_KM + geomag.TABLE_ALT_KM) /
                          (geomag.EARTH_RADIUS_KM + max(alt_km, 0.0))) ** geomag.ALT_EXPONENT
        return rv_q, rv_s, rv_a, geomag.apparent_cutoff(rv_a), kp, kp_src

    # ------------------------------------------------------------------------------- points
    def dose_rate(self, lat: float, lon: float, *, alt_ft=None, depth=None, alt_km=None,
                  year: int, month: int, day: int = 0, hour: int = 0,
                  quantity: str = 'E103', particle: int = 0, overrides: Overrides | None = None,
                  by_ion: bool = False) -> Result:
        """Dose rate at (lat, lon, altitude) for a date. hour: 0 = daily/monthly average,
        1..24 = CARI hour code (UT hour + 1). day 0 = monthly average; month 0 = yearly."""
        ov = overrides or Overrides()
        if not (-90.0 <= lat <= 90.0):
            raise ValueError(f'latitude out of range: {lat}')
        if not (1 <= month <= 12) and month != 0:
            raise ValueError(f'month out of range: {month}')
        warns = []
        X, h_km = self.resolve_altitude(alt_ft, depth, alt_km)
        if h_km > 87.5:
            warns.append('altitude above the 87-km table node: response held at that node')
        if X > tables.TALLY_DEPTHS[0]:
            warns.append('depth below the sea-level table node: response held at that node')
        latest = self.spec.latest()
        if month > 0 and (year, month) > latest:
            warns.append(f'solar modulation held at the last available month {latest[0]:04d}/{latest[1]:02d}')
        ut_hour = None if hour <= 0 else int(hour) - 1
        U, src, sigma = self.spec.potential(year, month)           # raises DataUnavailable with a readable message
        flux, U = self.spec.flux(year, month)
        if src == spectrum.SOURCE_RECON:
            warns.append(f'solar modulation for {year:04d}/{month:02d} is an estimate: the program\'s table starts '
                         f'{spectrum.FIRST_TABLE_MONTH[0]}/{spectrum.FIRST_TABLE_MONTH[1]:02d}; the potential '
                         f'{U:.0f} +/- {sigma:.0f} MV is reconstructed from the published neutron-monitor series of '
                         f'Usoskin et al. (2017), calibrated to the table (see value_range for the dose range)')
            first_epoch = int(self.cut.epochs[0]) if hasattr(self.cut, 'epochs') else 1965
            warns.append(f'cutoff map held at its earliest epoch ({first_epoch})')
        elif src == spectrum.SOURCE_OPEN:
            warns.append(f'solar modulation for {year:04d}/{month:02d} is an estimate from open data (the program\'s '
                         f'table ends {self.spec.hp.latest_table()[0]:04d}/{self.spec.hp.latest_table()[1]:02d}): '
                         f'{U:.0f} +/- {sigma:.0f} MV from the Apatity neutron monitor (NMDB), or Mawson, or ACE and GOES when both are down '
                         f'(METHODS section 1c; see value_range for the dose range)')
        rv_q, rv_s, rv_a, rapp, kp, kp_src = self.cutoffs(lat, lon, year, month, day, ut_hour, h_km, ov)
        cut_src = 'override' if (ov.rv is not None and ov.rv >= 0) else \
            self.cut.source(geomag.decimal_year(year, month, day), faa_only=ov.faa_maps)
        if cut_src in (geomag.SRC_OPEN, geomag.SRC_FORECAST):
            last = int(self.cut.epochs[self.cut.n_faa - 1])
            warns.append(f'cutoff map from the open grids computed for epochs after {last} (IGRF-14; METHODS section 2a)'
                         + ('; the date is past the last computed epoch, so the IGRF forecast grid enters'
                            if cut_src == geomag.SRC_FORECAST else '')
                         + '; Overrides(faa_maps=True) gives the program\'s grids')
        W = float(self.atm.sky_weight(h_km))
        fb_src, fb_hours = 'not-used', 0
        if ov.forbush is not None and ov.forbush > 0:
            fb, fb_src = float(ov.forbush), 'override'
        elif day > 0:
            fb, fb_src, fb_hours = self.forbush.lookup(year, month, day, ut_hour)
        else:
            fb = 1.0
        if day > 0:
            when = f'{year:04d}-{month:02d}-{day:02d}' + (f' {ut_hour:02d} UT' if ut_hour is not None else ' (daily average)')
            if ut_hour is not None and kp_src == spaceweather.SRC_NONE and (ov.kp is None or ov.kp < 0):
                warns.append(f'no Kp index for {when}: no storm correction')
            elif kp_src == spaceweather.SRC_FEED_NOWCAST:
                warns.append('Kp from the GFZ nowcast, not yet definitive')
            if fb_src == spaceweather.SRC_NONE and (ov.forbush is None or ov.forbush <= 0):
                warns.append(f'no Forbush (neutron-monitor) data for {when}: factor 1')
            elif fb_src in (spaceweather.SRC_FEED_PROVISIONAL, spaceweather.SRC_FEED_OPEN_PROVISIONAL):
                warns.append('Forbush factor relative to the current month\'s mean so far (provisional)')
            if fb_src in (spaceweather.SRC_FEED_OPEN, spaceweather.SRC_FEED_OPEN_PROVISIONAL):
                warns.append('Forbush factor from the open neutron-monitor feed (Apatity via NMDB, or Mawson), not the program\'s file')
            if ut_hour is None and 0 < fb_hours < 24 and (ov.forbush is None or ov.forbush <= 0):
                warns.append(f'Forbush daily mean from {fb_hours} of 24 hours')
        resp = self.response(quantity, particle)
        contrib = response.contributions(resp, X, W, flux, rapp) * fb      # [26, 100]
        parts = contrib.sum(axis=1) if by_ion else None
        val = float(contrib.sum())
        sigma_prog = float(np.sqrt(np.sum((0.5 * contrib) ** 2)))
        ext = 0.0
        if self.ext_final and self.ext.has(quantity, particle):
            ext = self.ext.value(quantity, X, particle) * fb
            val += ext
        vrange = None
        if src in (spectrum.SOURCE_RECON, spectrum.SOURCE_OPEN) and sigma:
            # the dose range for the potential's uncertainty (the EXT term and the Forbush factor do not depend on U)
            lo_hi = []
            for Uk in (U + sigma, U - sigma):
                fk = self.spec.flux_for_U(Uk)
                lo_hi.append(float(response.contributions(resp, X, W, fk, rapp).sum()) * fb + ext)
            vrange = (min(lo_hi), max(lo_hi))
        pname = 'TOTAL' if particle == 0 else tables.PARTICLES[particle - 1]
        return Result(val, response.UNITS[quantity], response.QUANTITY_LABEL[quantity], pname, X, h_km,
                      rv_q, rv_s, rv_a, rapp, W, U, fb, kp, parts, ext, sigma_prog, tuple(warns),
                      potential_source=src, potential_sigma=sigma, value_range=vrange,
                      kp_source=kp_src, forbush_source=fb_src, forbush_hours=fb_hours, cutoff_source=cut_src)
