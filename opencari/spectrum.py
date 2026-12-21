"""Primary GCR spectrum at the top of the magnetosphere.

Implemented: CARI-7A "GCR model 4" = ISO 15390 local interstellar spectrum (LIS) modulated
by the CARI-6 heliocentric potential U (month) with the force-field equations of
DOT/FAA/AM-21/4, Eqs 7-9:

    F(E) = F0(E0) * (P(E) / P(E0))^2,   E0 = E + U*Z,   P(E) = sqrt(E^2 + 2*A*E*m)

with E the total kinetic energy in GeV, U in GV, A the mass number, m = 0.938272 GeV.
The LIS table is a derived data file (see data/derived/iso_lis_model4.csv and
calib/findings.md, F-SPECTRUM); the ISO standard itself is not reproduced.

The spectrum is evaluated on the fixed 100-point grid CARI uses: kinetic energy per nucleon
E_n(i) = 0.01 * 10^(6 i / 99) GeV/n, i = 0..99, total energy A_Z * E_n. Flux units are
nuclei per (m2 s sr GeV) as in the program's own spectrum files.
"""
from __future__ import annotations

import csv
import functools
import pathlib
import re

import numpy as np

NUCLEON_MASS_GEV = 0.938272

# Mass numbers used by the program for Z = 1..28 (read from its spectrum files, F-SPECTRUM).
MASS_NUMBER = np.array([1, 4, 7, 9, 11, 12, 14, 16, 19, 20, 23, 24, 27, 28, 31, 32, 35, 40, 39, 40,
                        45, 48, 51, 52, 55, 56, 59, 59], dtype=float)
NZ = 28
NE = 100
E_PER_NUCLEON_GEV = 0.01 * 10.0 ** (6.0 * np.arange(NE) / 99.0)
E_TOTAL_GEV = MASS_NUMBER[:, None] * E_PER_NUCLEON_GEV[None, :]          # [28, 100]
_R = 10.0 ** (6.0 / 99.0)
# Central-difference bin widths (bin edges at arithmetic midpoints), GeV total (F-BINS).
E_EDGES_GEV = np.concatenate([E_TOTAL_GEV[:, :1] / np.sqrt(_R),
                              0.5 * (E_TOTAL_GEV[:, 1:] + E_TOTAL_GEV[:, :-1]),
                              E_TOTAL_GEV[:, -1:] * np.sqrt(_R)], axis=1)              # [28, 101]
DE_GEV = E_TOTAL_GEV * (_R - 1.0 / _R) / 2.0                                        # [28, 100]


def momentum_gev(E_total: np.ndarray, A) -> np.ndarray:
    """Momentum (GeV/c) for total kinetic energy E (GeV) of a nucleus of mass number A."""
    return np.sqrt(E_total * E_total + 2.0 * A * E_total * NUCLEON_MASS_GEV)


def rigidity_gv(E_total: np.ndarray, A, Z) -> np.ndarray:
    return momentum_gev(E_total, A) / Z


class DataUnavailable(ValueError):
    """A date (or other input) outside the data the engine holds; the message is meant for the caller."""


FIRST_TABLE_MONTH = (1958, 1)        # the program's SOLARMOD table starts here
FIRST_RECON_MONTH = (1951, 1)        # the reconstructed potentials (data/derived/solarmod_reconstructed.csv)
SOURCE_TABLE = 'faa-table'
SOURCE_RECON = 'reconstructed-solar-modulation'
SOURCE_OPEN = 'open-estimate'          # after the FAA table: data/feed/potential_feed.txt (tools/openfeed_update.py)
RECON_FILE = pathlib.Path(__file__).resolve().parent.parent / 'data' / 'derived' / 'solarmod_reconstructed.csv'


class HeliocentricPotentials:
    """Monthly heliocentric potentials (MV) from SOLARMOD/MV-DATES.L99 (+ MORDATES.2K overrides), and for
    1951-1957 the reconstructed values of data/derived/solarmod_reconstructed.csv (an estimate from the
    published neutron-monitor series of Usoskin et al. 2017, calibrated to the table; calib/solarmod-1951-fit.md).

    File lines look like "01/1998,    389" (month/year) and "00/1998, 440" (yearly value).
    """

    def __init__(self, data_dir, reconstructed: bool = True, open_feed: bool = True, feed=None):
        d = pathlib.Path(data_dir) / 'SOLARMOD'
        self.monthly: dict[tuple[int, int], float] = {}
        self.yearly: dict[int, float] = {}
        self.recon: dict[tuple[int, int], tuple[float, float]] = {}      # (U, sigma)
        self.open: dict[tuple[int, int], tuple[float, float, str]] = {}  # after the table: (U, sigma, 'M'|'A' + 'F'|'P')
        self._read(d / 'MV-DATES.L99')
        if open_feed:
            from .spaceweather import feed_dir
            fp = (pathlib.Path(feed) if feed else feed_dir(data_dir)) / 'potential_feed.txt'
            if fp.exists():
                last = max(self.monthly)
                for line in fp.read_text().splitlines():
                    q = line.split()
                    if len(q) < 8 or not q[0].isdigit():
                        continue
                    key = (int(q[0]), int(q[1]))
                    if key > last:
                        self.open[key] = (float(q[2]), float(q[3]), q[4] + q[7])
        # MORDATES.2K (the user-modifiable override file) is not read: the 4.2.0 binary did not honor
        # it in our runs (calib/findings.md), and the shipped file holds placeholder entries.
        if reconstructed and RECON_FILE.exists():
            for line in RECON_FILE.read_text().splitlines():
                if line.startswith('#') or not line.strip():
                    continue
                y, m, u, sg = line.split(',')[:4]
                self.recon[(int(y), int(m))] = (float(u), float(sg))

    def _read(self, path):
        pat = re.compile(r'^\s*(\d{1,2})/(\d{4})\s*,\s*([-+]?\d+(?:\.\d*)?)')
        for line in path.read_text(encoding='latin-1').splitlines():
            m = pat.match(line)
            if not m:
                continue
            mo, yr, val = int(m.group(1)), int(m.group(2)), float(m.group(3))
            if mo == 0:
                self.yearly[yr] = val
            elif 1 <= mo <= 12:
                self.monthly[(yr, mo)] = val

    def latest(self) -> tuple[int, int]:
        """Last month answered: the table's, or the open feed's when it runs further."""
        sig = (len(self.monthly), len(self.open))
        c = getattr(self, '_latest_c', None)
        if c is None or c[0] != sig:
            c = self._latest_c = (sig, max(max(self.monthly), max(self.open) if self.open else (0, 0)))
        return c[1]

    def latest_table(self) -> tuple[int, int]:
        c = getattr(self, '_latest_t', None)
        if c is None or c[0] != len(self.monthly):
            c = self._latest_t = (len(self.monthly), max(self.monthly))
        return c[1]

    def earliest(self) -> tuple[int, int]:
        """First month answered (reconstructed months included)."""
        return min(self.recon) if self.recon else min(self.monthly)

    def lookup(self, year: int, month: int) -> tuple[float, str, float | None]:
        """(U in MV, source, sigma): source is 'faa-table' or 'reconstructed-solar-modulation' (sigma in MV);
        month 0 = yearly value; a future month uses the latest available. Raises DataUnavailable before the
        first month there is data for."""
        if month == 0:
            if year in self.yearly:
                return self.yearly[year], SOURCE_TABLE, None
            vals = [v for (y, m), v in self.monthly.items() if y == year]
            if vals:
                return float(np.mean(vals)), SOURCE_TABLE, None
            rec = [v for (y, m), v in self.recon.items() if y == year]
            if rec:
                return float(np.mean([u for u, _ in rec])), SOURCE_RECON, float(max(s for _, s in rec))
            raise DataUnavailable(self._not_supported(year, month))
        key = (year, month)
        if key in self.monthly:
            return self.monthly[key], SOURCE_TABLE, None
        if key in self.open:
            u, sg, _ = self.open[key]
            return u, SOURCE_OPEN, sg
        if key > self.latest():
            last = self.latest()
            if last in self.open:
                u, sg, _ = self.open[last]
                return u, SOURCE_OPEN, sg
            return self.monthly[last], SOURCE_TABLE, None
        if key > self.latest_table():                  # a gap in the open feed: the last earlier month
            prev = max(k for k in list(self.open) + [self.latest_table()] if k < key)
            if prev in self.open:
                u, sg, _ = self.open[prev]
                return u, SOURCE_OPEN, sg
            return self.monthly[prev], SOURCE_TABLE, None
        if key in self.recon:
            u, s = self.recon[key]
            return u, SOURCE_RECON, s
        raise DataUnavailable(self._not_supported(year, month))

    def _not_supported(self, year, month):
        first = self.earliest()
        when = f'{year:04d}' if month == 0 else f'{year:04d}/{month:02d}'
        return (f'dates before {first[0]:04d} are not supported: no solar-modulation data for {when} '
                f'(the program\'s table starts {FIRST_TABLE_MONTH[0]}/{FIRST_TABLE_MONTH[1]:02d}; '
                f'{first[0]}-{FIRST_TABLE_MONTH[0] - 1} are reconstructed estimates)')

    def value(self, year: int, month: int) -> float:
        """U in MV for a month (see lookup)."""
        return self.lookup(year, month)[0]


class IsoLIS:
    """The ISO/Nymmik LIS on the program's grid (derived data), with log-log interpolation."""

    def __init__(self, derived_dir):
        path = pathlib.Path(derived_dir) / 'iso_lis_model4.csv'
        E0 = [[] for _ in range(NZ)]
        F0 = [[] for _ in range(NZ)]
        with open(path, newline='') as f:
            for row in csv.reader(x for x in f if not x.startswith('#')):
                if row[0] == 'Z':
                    continue
                z = int(row[0]); E0[z - 1].append(float(row[2])); F0[z - 1].append(float(row[3]))
        self.logE0 = np.log(np.array(E0))      # [28, 100]
        self.logF0 = np.log(np.array(F0))

    def flux_at(self, z_index: int, E0_total_gev: np.ndarray) -> np.ndarray:
        """LIS flux at total energies E0 (GeV) for ion index z_index (0 = H). Log-log interpolation,
        power-law extrapolation above the table top."""
        x = np.log(E0_total_gev)
        lx, ly = self.logE0[z_index], self.logF0[z_index]
        y = np.interp(x, lx, ly)
        hi = x > lx[-1]
        if np.any(hi):
            slope = (ly[-1] - ly[-6]) / (lx[-1] - lx[-6])
            y = np.where(hi, ly[-1] + slope * (x - lx[-1]), y)
        return np.exp(y)


class HelioIsoSpectrum:
    """GCR model 4: ISO LIS modulated by the heliocentric potential."""

    def __init__(self, data_dir, derived_dir, reconstructed: bool = True, open_feed: bool = True):
        self.lis = IsoLIS(derived_dir)
        self.hp = HeliocentricPotentials(data_dir, reconstructed=reconstructed, open_feed=open_feed)

    @functools.lru_cache(maxsize=256)
    def flux_for_U(self, U_mv: float) -> np.ndarray:
        """Differential flux [28, 100] in nuclei/(m2 s sr GeV) for potential U (MV)."""
        U = U_mv / 1000.0
        out = np.zeros((NZ, NE))
        for zi in range(NZ):
            Z = zi + 1
            A = MASS_NUMBER[zi]
            E = E_TOTAL_GEV[zi]
            E0 = E + U * Z
            F0 = self.lis.flux_at(zi, E0)
            out[zi] = F0 * (momentum_gev(E, A) / momentum_gev(E0, A)) ** 2
        return out

    def latest(self) -> tuple[int, int]:
        return self.hp.latest()

    def flux(self, year: int, month: int) -> tuple[np.ndarray, float]:
        U = self.hp.value(year, month)
        return self.flux_for_U(U), U

    def potential(self, year: int, month: int) -> tuple[float, str, float | None]:
        """(U, source, sigma) as HeliocentricPotentials.lookup."""
        return self.hp.lookup(year, month)


class Bon14Spectrum:
    """GCR model 3: Badhwar-O'Neill 2014, as computed by the NASA BON2014 executable shipped in the
    public CARI-7A package, tabulated against its modulation potential phi (derived data, see
    data/derived/bon14_flux_phi_table.npz and bon14_phi_monthly.csv, and docs/METHODS.md). For a
    month the program averages phi over the month's days; here phi(t) is the mean of the monthly
    series linearly interpolated over the days of the month (0.07 % of the program's value).
    ln(flux) is linear in phi between the table nodes (0.35 % of the program's flux). Dates past
    the end of the phi series hold its last value."""

    def __init__(self, derived_dir):
        d = np.load(pathlib.Path(derived_dir) / 'bon14_flux_phi_table.npz')
        self.phis = d['phi_mv'].astype(float)
        self.E_n = d['energy_mev_per_n'].astype(float)
        self.lnF = np.log(np.maximum(d['flux'].astype(float), 1e-300))        # [nphi, 1000, 28]
        ph = np.array([[float(x) for x in l.split(',')] for l in open(pathlib.Path(derived_dir) / 'bon14_phi_monthly.csv')
                       if l[:1].isdigit()])
        self.phi_t, self.phi_v = ph[:, 0], ph[:, 1]
        self._grid_logEn = [np.log(E_TOTAL_GEV[zi] * 1000.0 / MASS_NUMBER[zi]) for zi in range(NZ)]

    def latest(self) -> tuple[int, int]:
        """Last complete month of the phi series (the series' last entry is a mid-month value and the
        NASA executable's own average for that month is wrong, see calib/findings.md F-BON14)."""
        t = float(self.phi_t[-1])
        y = int(t); m = int((t - y) * 12) + 1
        m = min(m, 12) - 1
        return (y, m) if m >= 1 else (y - 1, 12)

    def phi(self, year: int, month: int) -> float:
        import calendar
        if month <= 0:
            month = 6
        ylen = 366 if calendar.isleap(year) else 365
        start = year + sum(calendar.monthrange(year, k)[1] for k in range(1, month)) / ylen
        days = start + (np.arange(calendar.monthrange(year, month)[1]) + 0.5) / ylen
        return float(np.mean(np.interp(days, self.phi_t, self.phi_v)))

    @functools.lru_cache(maxsize=256)
    def flux_for_phi(self, phi_mv: float) -> np.ndarray:
        """Differential flux [28, 100] in nuclei/(m2 s sr GeV) of total kinetic energy."""
        i = int(np.clip(np.searchsorted(self.phis, phi_mv) - 1, 0, len(self.phis) - 2))
        t = float(np.clip((phi_mv - self.phis[i]) / (self.phis[i + 1] - self.phis[i]), 0.0, 1.0))
        lnF = (1 - t) * self.lnF[i] + t * self.lnF[i + 1]                       # [1000, 28]
        logE = np.log(self.E_n)
        out = np.zeros((NZ, NE))
        for zi in range(NZ):
            out[zi] = np.exp(np.interp(self._grid_logEn[zi], logE, lnF[:, zi])) * 1000.0 / MASS_NUMBER[zi]
        return out

    def flux(self, year: int, month: int) -> tuple[np.ndarray, float]:
        phi = round(self.phi(year, month), 3)
        return self.flux_for_phi(phi), phi

    def potential(self, year: int, month: int) -> tuple[float, str, float | None]:
        """(phi, source, None); the NASA phi series has no reconstruction before its first month."""
        first = float(self.phi_t[0])
        if year + max(month, 1) / 12.0 < first:
            raise DataUnavailable(f'dates before {int(first)} are not supported with GCR model 3: no solar-modulation '
                                  f'data for {year:04d}/{max(month, 1):02d}')
        return self.phi(year, month), 'bon2014-phi', None


class Iso15390Spectrum:
    """GCR model 1: the ISO 15390:2004 spectrum with its own sunspot-driven modulation (opencari/iso15390.py),
    from the monthly sunspot file the program ships (SUNSPOTS/SN_m_tot_V20.csv) and its cycle table
    (GCR_MODELS/ISSTMNX.DAT, MONTHLY.TXT). Like the program, the
    spectrum is evaluated once per month, at the 15th, on the program's energy grid."""

    def __init__(self, data_dir):
        from . import iso15390
        self.iso = iso15390
        self.ss = iso15390.SunspotSeries(pathlib.Path(data_dir) / 'SUNSPOTS' / 'SN_m_tot_V20.csv',
                                           pathlib.Path(data_dir) / 'GCR_MODELS')
        n = len(self.ss.w) - 1
        self._latest = (int(self.ss.t0 + n / 12.0), n % 12 + 1)

    def latest(self) -> tuple[int, int]:
        return self._latest

    @staticmethod
    def _t(year: int, month: int) -> float:
        import calendar, datetime
        doy = datetime.date(year, month, 15).timetuple().tm_yday
        return year + doy / (366.0 if calendar.isleap(year) else 365.0)

    @functools.lru_cache(maxsize=256)
    def _flux(self, year: int, month: int) -> np.ndarray:
        if (year, month) > self._latest:
            year, month = self._latest
        t = self._t(year, month)
        out = np.zeros((NZ, NE))
        for zi in range(NZ):
            out[zi] = self.iso.program_flux(self.ss, t, zi + 1, E_TOTAL_GEV[zi])
        return out

    def flux(self, year: int, month: int) -> tuple[np.ndarray, float]:
        return self._flux(year, month), self.wolf(year, month)

    def wolf(self, year: int, month: int) -> float:
        return self.ss.monthly(self._t(*min((year, month), self._latest)))

    def potential(self, year: int, month: int) -> tuple[float, str, float | None]:
        """(the month's Wolf number, source, None): model 1 has no heliocentric potential."""
        return self.wolf(year, month), SOURCE_TABLE, None


SOURCE_FILE = 'spectrum-file'
SPE_FILES = {5: 'Feb56SPE.OUT', 6: 'Sep89SPE.OUT', 7: 'MY_MODEL.OUT'}


def find_spectrum_file(data_dir, model: int):
    """The program's GCR_MODELS file for model 5, 6 or 7, matched without regard to letter case (the Linux build
    looks for upper-case names that the package does not ship)."""
    d = pathlib.Path(data_dir) / 'GCR_MODELS'
    want = SPE_FILES[int(model)].lower()
    for f in d.iterdir() if d.is_dir() else ():
        if f.name.lower() == want:
            return f
    raise FileNotFoundError(f'{SPE_FILES[int(model)]} not found in {d}')


class FileSpectrum:
    """GCR models 5, 6 and 7 of the program: a spectrum read from a file in the format of BO11_GCR.OUT (a first line
    with a decimal year, header lines, then rows Z, E, F with E the total kinetic energy in GeV on the program's
    100-point grid and F as the program reads it). Models 5 and 6 are NASA Langley's total-event proton spectra for
    the February 1956 and September 1989 solar particle events; model 7 is a user file (MY_MODEL.OUT). The same
    spectrum is used for every date: no solar modulation."""

    def __init__(self, path):
        self.path = pathlib.Path(path)
        lines = self.path.read_text(errors='replace').splitlines()
        self.label = ''
        self.epoch = float(lines[0].split()[0])
        flux = np.zeros((NZ, NE))
        seen = np.zeros((NZ, NE), bool)
        count = np.zeros(NZ, int)
        self.off_grid = set()          # ions whose energies differ from this grid (e.g. another mass number)
        for ln in lines[1:]:
            parts = ln.replace(',', ' ').split()
            try:
                z, e, f = int(parts[0]), float(parts[1]), float(parts[2])
            except (ValueError, IndexError):
                if ln.strip() and not self.label and not ln.strip().upper().startswith('Z'):
                    self.label = ln.strip()
                continue
            if not 1 <= z <= NZ:
                continue
            i = int(count[z - 1])                      # the program reads the rows in order, 100 per ion
            if i >= NE:
                raise ValueError(f'{self.path.name}: more than {NE} rows for Z={z}')
            count[z - 1] += 1
            if abs(np.log(E_TOTAL_GEV[z - 1, i] / e)) > 0.01:
                self.off_grid.add(z)
            flux[z - 1, i] = f
            seen[z - 1, i] = True
        if not seen[0].all():
            raise ValueError(f'{self.path.name}: the proton spectrum is incomplete')
        self._flux = flux
        # NASA Langley's event spectra (models 5, 6) hold the whole event's fluence per (cm2 sr GeV); the program reads
        # every spectrum file as a flux per (m2 s sr GeV). See docs/SPE-SCOPING.md, "Units of the event spectra".
        self.event_fluence = 'SPE' in self.label.upper() or self.path.name.lower() in ('feb56spe.out', 'sep89spe.out')

    def latest(self) -> tuple[int, int]:
        return (9999, 12)

    def flux(self, year: int, month: int) -> tuple[np.ndarray, float]:
        return self._flux, 0.0

    def potential(self, year: int, month: int) -> tuple[float, str, float | None]:
        return 0.0, SOURCE_FILE, None
