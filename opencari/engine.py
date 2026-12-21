"""The OpenCARI engine (an open, independent implementation of the FAA's CARI-7A model): dose rate at a point in the atmosphere.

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

from . import atmosphere, faanum, geomag, response, spaceweather, spectrum, tables, uncertainty

DERIVED_DIR = pathlib.Path(__file__).resolve().parent.parent / 'data' / 'derived'


@dataclasses.dataclass
class Overrides:
    kp: float | None = None          # force Kp (storm correction when >= 5)
    rv: float | None = None          # force the effective vertical cutoff at 20 km (GV)
    forbush: float | None = None     # force the Forbush factor
    faa_maps: bool = False           # use the program's cutoff grids only (held at 2010), as CARI-7A does
    storm_form: str = 'program'      # Kp storm correction: 'program' (as CARI-7A prints and runs it) or 'source' (CREME form)
    map_1980: str = 'program'        # 'program' (its 1980 map) or 'interpolated' (between its 1965 and 1990 maps)
    kp_record: str = 'program'       # 'program' (its Kp file) or 'definitive' (GFZ's definitive Kp where published)
    superposition: bool = False      # the program's superposition approximation (LOC S1, CARI.INI SUPERPOS=YES)
    vehicle: tuple | None = None     # (aluminium, polyethylene, added air) g/cm2: the program's VEHICLE.DAT shielding
    nvcr: int = 0                    # the program's NVCR option: 0 apparent cutoff (default), 4 vertical cutoff for the whole sky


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
    kp_quality: str | None = None         # dated hours: 'definitive' | 'estimated' | 'nowcast' (series behind the Kp used)
    measured_range: tuple | None = None   # (low, high, basis): range from comparison with measurement (uncertainty.py)
    options: dict | None = None           # departures from the program in force (storm_form, map_1980, kp_record)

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
                 open_cutoffs: bool = True, compat: str | None = None, spectrum_file=None, numerics: str = 'faa'):
        """compat='faa': full compatibility with the FAA program. Only the program's own files are used: its cutoff
        grids (held at 2010), its Kp, Forbush and heliocentric-potential tables with no feeds or reconstructions after
        or before them, and (through flight.Airports(faa_raw=True)) its airport positions. Every departure from the
        program that the engine offers must be switched off by this mode."""
        if compat not in (None, 'faa'):
            raise ValueError("compat must be None or 'faa'")
        self.compat = compat
        if numerics not in ('faa', 'engine'):
            raise ValueError("numerics must be 'faa' or 'engine'")
        self.numerics = numerics
        if compat == 'faa':
            open_cutoffs = False
        self.data_dir = pathlib.Path(data_dir)
        self.cache_dir = pathlib.Path(cache_dir) if cache_dir else self.data_dir / '.opencari-cache'
        self.ext_final = ext_final
        # the EXT_FINAL table is derived for models 1, 3 and 4; a spectrum file (models 5-7) has none yet
        self.ext = ExtFinalTable(derived_dir or DERIVED_DIR, int(gcr_model)) if int(gcr_model) in (1, 3, 4) else None
        self.tabs = tables.ShowerTables(self.data_dir, self.cache_dir)
        self.atm = atmosphere.Atmosphere(self.data_dir)
        self.cut = geomag.CutoffGrids(self.data_dir, self.cache_dir, open=open_cutoffs)
        self.gcr_model = int(gcr_model)
        if self.gcr_model == 4:
            self.spec = spectrum.HelioIsoSpectrum(self.data_dir, derived_dir or DERIVED_DIR,
                                                  reconstructed=compat != 'faa', open_feed=compat != 'faa')
        elif self.gcr_model == 3:
            self.spec = spectrum.Bon14Spectrum(derived_dir or DERIVED_DIR)
        elif self.gcr_model == 1:
            self.spec = spectrum.Iso15390Spectrum(self.data_dir)
        elif self.gcr_model in (5, 6, 7):
            self.spec = spectrum.FileSpectrum(spectrum_file or spectrum.find_spectrum_file(self.data_dir, self.gcr_model))
        else:
            raise ValueError('gcr_model must be 4 (ISO LIS with heliocentric potential, the default), 3 (Badhwar-O\'Neill 2014), '
                             '1 (ISO 15390 with sunspot modulation), or 5, 6, 7 (spectrum files: Feb 1956 SPE, Sep 1989 SPE, user)')
        self._no_feed = (self.cache_dir / 'no-feed') if compat == 'faa' else None   # a folder never created: no feed files
        self.kp = spaceweather.KpIndex(self.data_dir, feed=self._no_feed)
        self._forbush = None

    # A spectrum file holding an event's total fluence per (cm2 sr GeV), read as a flux per (m2 s sr GeV), gives a
    # "rate" in unit/h that is the event dose in unit per 3600 s and per 1e-4 m2/cm2: event dose = rate x 1e4 / 3600.
    EVENT_DOSE_FACTOR = 1.0e4 / 3600.0

    def event_dose(self, lat: float, lon: float, **kw) -> tuple[float, Result]:
        """Experimental. For an event-fluence spectrum file (GCR models 5, 6, or 7 with such a file): the dose of the
        whole event at a fixed place, in the quantity's unit (e.g. microSv), with the Result it comes from. The place
        is held for the whole event, the fluence is taken as isotropic, and there is no time profile."""
        if not getattr(self.spec, 'event_fluence', False):
            raise ValueError('event_dose needs an event-fluence spectrum file (GCR model 5 or 6)')
        r = self.dose_rate(lat, lon, **kw)
        return r.value * self.EVENT_DOSE_FACTOR, r

    @property
    def forbush(self):
        if self._forbush is None:
            self._forbush = spaceweather.Forbush(self.data_dir, self.cache_dir, feed=self._no_feed)
        return self._forbush

    @functools.lru_cache(maxsize=64)
    def response(self, quantity: str, particle: int = 0) -> response.Response:
        return response.Response(self.tabs, quantity, particle)

    @functools.lru_cache(maxsize=128)
    def response_super(self, quantity: str, particle: int = 0) -> faanum.SuperResponse:
        return faanum.SuperResponse(self.tabs, quantity, particle, str(self.data_dir))

    @functools.lru_cache(maxsize=512)
    def response_faa(self, quantity: str, particle: int = 0) -> faanum.Response:
        return faanum.Response(self.tabs, quantity, particle)

    def _faa_numerics(self) -> bool:
        """The program's own numerics (faanum) are used for GCR model 4 when the FAA executable that holds the LIS
        parameters is in the data folder; otherwise the engine's earlier approximations (F-INTERP, F-SPECTRUM)."""
        return self.numerics == 'faa' and self.gcr_model == 4 and faanum.lis_parameters(str(self.data_dir)) is not None

    # ----------------------------------------------------------------------------- geometry
    def resolve_altitude(self, alt_ft=None, depth=None, alt_km=None):
        """Return (depth g/cm2, altitude km for the horizon and cutoff adjustment)."""
        exact = self._faa_numerics()
        if depth is not None:
            if exact and float(depth) <= 1035.083740234375:
                return float(depth), faanum.km_from_depth(depth, str(self.data_dir))
            return float(depth), float(self.atm.km_from_depth(depth))
        if alt_km is not None:
            if exact and -600.0 <= float(alt_km) / faanum.FT_TO_KM <= 400000.0:
                return faanum.depth_from_feet(float(alt_km) / faanum.FT_TO_KM, str(self.data_dir)), float(alt_km)
            return float(self.atm.depth_from_km(alt_km)), float(alt_km)
        if alt_ft is not None:
            if exact and -600.0 <= float(alt_ft) <= 400000.0:
                return faanum.depth_from_feet(alt_ft, str(self.data_dir)), float(alt_ft) * faanum.FT_TO_KM
            return float(self.atm.depth_from_feet(alt_ft)), float(alt_ft) * 0.0003048
        raise ValueError('give alt_ft, alt_km or depth')

    def cutoffs(self, lat, lon, year, month, day, ut_hour, alt_km, ov: Overrides):
        """Quiet, storm-corrected, altitude-adjusted and apparent cutoffs (GV) plus the Kp used."""
        if ov.rv is not None and ov.rv >= 0:
            rv_q = float(ov.rv)
        else:
            rv_q = self.cut.rv_quiet(lat, lon, geomag.decimal_year(year, month, day), faa_only=ov.faa_maps,
                                     skip_1980=ov.map_1980 == 'interpolated')
        kp, kp_src = None, 'not-used'
        if ov.kp is not None and ov.kp >= 0:
            kp, kp_src = float(ov.kp), 'override'
        elif day > 0 and ut_hour is not None:
            kp, kp_src = self.kp.lookup(year, month, day, ut_hour, record=ov.kp_record)
        rv_s = (geomag.storm_adjust_source if ov.storm_form == 'source' else geomag.storm_adjust)(rv_q, kp)
        # Altitude adjustment: only applied above the 20-km table altitude (finding F-ALT-ADJ)
        rv_a = rv_s * min(1.0, (geomag.EARTH_RADIUS_KM + geomag.TABLE_ALT_KM) /
                          (geomag.EARTH_RADIUS_KM + max(alt_km, 0.0))) ** geomag.ALT_EXPONENT
        rapp = rv_a if ov.nvcr == 4 else geomag.apparent_cutoff(rv_a)
        return rv_q, rv_s, rv_a, rapp, kp, kp_src

    # ------------------------------------------------------------------------------- points
    def dose_rate(self, lat: float, lon: float, *, alt_ft=None, depth=None, alt_km=None,
                  year: int, month: int, day: int = 0, hour: int = 0,
                  quantity: str = 'E103', particle: int = 0, overrides: Overrides | None = None,
                  by_ion: bool = False) -> Result:
        """Dose rate at (lat, lon, altitude) for a date. hour: 0 = daily/monthly average,
        1..24 = CARI hour code (UT hour + 1). day 0 = monthly average; month 0 (a bare year) is read as January, as
        the program reads it (finding F-BARE-YEAR, 20 Dec 2026)."""
        ov = overrides or Overrides()
        if ov.storm_form not in ('program', 'source'):
            raise ValueError("storm_form must be 'program' or 'source'")
        if ov.map_1980 not in ('program', 'interpolated'):
            raise ValueError("map_1980 must be 'program' or 'interpolated'")
        if ov.kp_record not in ('program', 'definitive'):
            raise ValueError("kp_record must be 'program' or 'definitive'")
        if self.compat == 'faa' and (not ov.faa_maps or ov.storm_form != 'program' or ov.map_1980 != 'program'
                                     or ov.kp_record != 'program'):
            ov = dataclasses.replace(ov, faa_maps=True, storm_form='program', map_1980='program', kp_record='program')
        if not (-90.0 <= lat <= 90.0):
            raise ValueError(f'latitude out of range: {lat}')
        if not (1 <= month <= 12) and month != 0:
            raise ValueError(f'month out of range: {month}')
        warns = []
        if month == 0:
            month = 1
            warns.append('a bare year is read as January of that year, as the FAA program reads it')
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
            elif kp_src == spaceweather.SRC_FILE and ut_hour is not None and spaceweather.faa_kp_quality(year, month) != 'definitive':
                warns.append('Kp from the program\'s file, which carries ' +
                             ('NOAA SWPC\'s estimated Kp' if spaceweather.faa_kp_quality(year, month) == 'estimated'
                              else 'GFZ\'s nowcast Kp') + ' for this month, not the definitive index')
            if fb_src == spaceweather.SRC_NONE and (ov.forbush is None or ov.forbush <= 0):
                warns.append(f'no Forbush (neutron-monitor) data for {when}: factor 1')
            elif fb_src in (spaceweather.SRC_FEED_PROVISIONAL, spaceweather.SRC_FEED_OPEN_PROVISIONAL):
                warns.append('Forbush factor relative to the current month\'s mean so far (provisional)')
            if fb_src in (spaceweather.SRC_FEED_OPEN, spaceweather.SRC_FEED_OPEN_PROVISIONAL):
                warns.append('Forbush factor from the open neutron-monitor feed (Apatity via NMDB, or Mawson), not the program\'s file')
            if ut_hour is None and 0 < fb_hours < 24 and (ov.forbush is None or ov.forbush <= 0):
                warns.append(f'Forbush daily mean from {fb_hours} of 24 hours')
        exact = self._faa_numerics()
        if exact:
            W = faanum.sky_fraction(h_km)
            flux = faanum.flux_model4(float(U), str(self.data_dir))
            resp = self.response_super(quantity, particle) if ov.superposition else self.response_faa(quantity, particle)
            XR, shield_r = faanum.vehicle_shield(ov.vehicle, quantity, X) if ov.vehicle else (X, 1.0)
            contrib = faanum.total(resp, XR, W, flux, rapp) * fb * shield_r
        else:
            resp = self.response(quantity, particle)
            contrib = response.contributions(resp, X, W, flux, rapp) * fb      # [26, 100]
        parts = contrib.sum(axis=1) if by_ion else None
        val = float(contrib.sum())
        sigma_prog = float(np.sqrt(np.sum((0.5 * contrib) ** 2)))
        ext = 0.0
        if exact and self.ext_final:
            mult = faanum.ext_multipliers(self.response_faa(faanum.ext_quantity(quantity), 0), XR, flux)
            ext = float(np.sum(contrib[:, 99] * (mult - 1.0)))
            val += ext
            if by_ion:
                parts = parts + contrib[:, 99] * (mult - 1.0)
        elif self.ext_final and self.ext is None:
            warns.append('no flux above the spectrum\'s last energy bin (the program\'s EXT_FINAL term) for a spectrum file')
        if src == spectrum.SOURCE_FILE:
            warns.append(f'spectrum from {self.spec.path.name}' + (f' ({self.spec.label})' if self.spec.label else '')
                         + ', the same for every date; experimental, not validated against the program')
        if not exact and self.ext_final and self.ext is not None and self.ext.has(quantity, particle):
            ext = self.ext.value(quantity, X, particle) * fb
            val += ext
        vrange = None
        if src in (spectrum.SOURCE_RECON, spectrum.SOURCE_OPEN) and sigma:
            # the dose range for the potential's uncertainty (the EXT term and the Forbush factor do not depend on U)
            lo_hi = []
            for Uk in (U + sigma, U - sigma):
                if exact:
                    fk = faanum.flux_model4(float(Uk), str(self.data_dir))
                    lo_hi.append(float(faanum.total(resp, XR, W, fk, rapp).sum()) * fb * shield_r + ext)
                else:
                    fk = self.spec.flux_for_U(Uk)
                    lo_hi.append(float(response.contributions(resp, X, W, fk, rapp).sum()) * fb + ext)
            vrange = (min(lo_hi), max(lo_hi))
        pname = 'TOTAL' if particle == 0 else tables.PARTICLES[particle - 1]
        return Result(val, response.UNITS[quantity], response.QUANTITY_LABEL[quantity], pname, X, h_km,
                      rv_q, rv_s, rv_a, rapp, W, U, fb, kp, parts, ext, sigma_prog, tuple(warns),
                      potential_source=src, potential_sigma=sigma, value_range=vrange,
                      kp_source=kp_src, forbush_source=fb_src, forbush_hours=fb_hours, cutoff_source=cut_src,
                      kp_quality=self._kp_quality(kp_src, year, month),
                      measured_range=None if self.compat == 'faa' else uncertainty.measured_range(val, quantity),
                      options=None if self.compat == 'faa' else
                      {k: getattr(ov, k) for k in ('storm_form', 'map_1980', 'kp_record') if getattr(ov, k) != 'program'} or None)

    @staticmethod
    def _kp_quality(src, year, month):
        if src == spaceweather.SRC_FILE:
            return spaceweather.faa_kp_quality(year, month)
        if src in (spaceweather.SRC_FEED, spaceweather.SRC_DEFINITIVE):
            return 'definitive'
        if src == spaceweather.SRC_FEED_NOWCAST:
            return 'nowcast'
        return None
