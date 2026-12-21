"""The FAA program's own numerics, reproduced (calib/exact/NOTES.md, 20 Dec 2026).

Read from the routines of the CARI-7A 4.2.0 executable (a US Government work) and checked against it at run time
with a debugger: per-call responses identical to 1e-15, point doses within the program's printed digits.

* Response D(ion, energy, depth): for each of the 19 depth nodes, the program's spline rule (kcspline) over the 19
  primary energies (node energies E_MeV x float32(0.001) GeV; query energy = atomic weight x energy per nucleon);
  then the same rule over the 19 depth nodes (float32 values, 0 g/cm2 included) at the query depth. The rule: natural
  cubic spline (Numerical Recipes), its value kept only if it lies between the two bracketing node values, else
  linear between them; zero bracketing nodes count as 1e-30; values outside the node range are held.
  For dose kinds (not fluence) the 0 g/cm2 row is 0.13 x the table's top row + the next row (set at load).
  Deeper than 918 g/cm2: the 918 value x 0.5 ** ((X - 918) / 132).
* GCR model 4 spectrum: the ISO 15390 LIS with the CARI-6 potential (force field), computed as the program does and
  rounded to 4 significant digits (the program writes it to GCR_MODELS/ISO_GCR2.OUT and reads it back). The LIS
  parameters are read from the FAA executable in the data folder (not reproduced here).
* Integration: the program's 100-point energy-per-nucleon grid; bins between arithmetic midpoints; pass band by
  rigidity at the bin edges, partial bin from the cutoff energy (atomic weight x nucleon mass); constant
  2.261946773529053; sky fraction with R = 6374.1 km.
"""
from __future__ import annotations

import functools
import hashlib
import json
import pathlib
import struct

import numpy as np

from . import tables as T

_D = json.loads((pathlib.Path(__file__).resolve().parent.parent / 'data' / 'derived' / 'faa_numerics.json').read_text())
EN_SPEC = np.array(_D['energy_per_nucleon_gev'])            # [100] the grid get_hpd_iso_ computes the spectrum on
# the grid as the rest of the program reads it back from its spectrum file (4 significant digits): response lookups,
# bin edges, pass band and the EXT term all use it (identified 20 Dec 2026 from ftd_ captures)
EN = np.array([float('%.4g' % v) for v in EN_SPEC])
ENQ = EN
AWT = np.array(_D['atomic_weight'])                          # [28]
NUCM = np.array(_D['nucleon_mass_gev'])                      # [28]
AINT = np.floor(AWT + 0.5)                                    # integer mass numbers, as the program rounds them
UNIT = _D['unit_factor']
KQ = _D['k_quantity']
XD = np.array(_D['depth_nodes'])[::-1].copy()                # ascending: 0.0 ... 1035.08
XE = np.asarray(T.E_NODES_MEV, dtype=float) * _D['energy_node_scale']
TOP = _D['top_row_factor']
N_ION = 26

UP = np.empty(100); UP[:99] = EN[:99] + (EN[1:] - EN[:99]) * 0.5; UP[99] = EN[99] + (EN[99] - EN[98]) * 0.5
LO = np.empty(100); LO[1:] = UP[:99]; LO[0] = EN[0] - (EN[1] - EN[0]) * 0.5
E_TOTAL = AINT[:, None] * EN[None, :]                         # [28, 100] total kinetic energy, GeV


def k_quantity(quantity: str) -> float:
    return KQ.get(quantity, KQ['dose'])


def sky_fraction(alt_km: float) -> float:
    R = _D['sky_earth_radius_km']
    a = (_D['sky_half_pi'] - np.arcsin(min(1.0, R / (max(alt_km, 0.0) + R)))) * 57.29577791868205 + 90.0
    return float((1.0 + np.sin((a - 90.0) * 0.017453293005625408)) / 2.0)   # float32 pi/180, as the program


def _natural_y2(x, Y):
    n = len(x); y2 = np.zeros_like(Y); u = np.zeros_like(Y)
    for i in range(1, n - 1):
        sig = (x[i] - x[i - 1]) / (x[i + 1] - x[i - 1]); p = sig * y2[i - 1] + 2.0
        y2[i] = (sig - 1.0) / p
        u[i] = (6.0 * ((Y[i + 1] - Y[i]) / (x[i + 1] - x[i]) - (Y[i] - Y[i - 1]) / (x[i] - x[i - 1]))
                / (x[i + 1] - x[i - 1]) - sig * u[i - 1]) / p
    for k in range(n - 2, -1, -1):
        y2[k] = y2[k] * y2[k + 1] + u[k]
    return y2


def kcspline(x, Y, xq):
    """The program's rule at one query point for many columns: x ascending [n], Y [n, m] -> [m]."""
    if xq <= x[0]:
        return Y[0].copy()
    if xq >= x[-1]:
        return Y[-1].copy()
    i = int(np.searchsorted(x, xq, side='right') - 1)
    ylo, yhi = Y[i].copy(), Y[i + 1].copy()
    lin = yhi + (xq - x[i + 1]) * (yhi - ylo) / (x[i + 1] - x[i])
    Ym = Y.copy()
    Ym[i][Ym[i] == 0] = 1e-30
    Ym[i + 1][Ym[i + 1] == 0] = 1e-30
    y2 = _natural_y2(x, Ym)
    h = x[i + 1] - x[i]; a = (x[i + 1] - xq) / h; b = (xq - x[i]) / h
    s = a * Ym[i] + b * Ym[i + 1] + ((a ** 3 - a) * y2[i] + (b ** 3 - b) * y2[i + 1]) * h * h / 6.0
    v = np.where(((ylo >= s) & (s >= yhi)) | ((s >= ylo) & (yhi >= s)), s, lin)
    return np.where((v < 0) & (ylo >= 0) & (yhi >= 0), 1e-30, v)


def _energy_splines(V: np.ndarray, Q: np.ndarray | None = None) -> np.ndarray:
    """kcspline in energy for every ion and every grid energy at once: [26, 19 E, 19 X] -> [26, 100, 19].
    Same arithmetic as kcspline(XE, V[zi], AWT[zi] * EN[k]), column by column (bit-identical): the queries are grouped
    by their bracketing interval, whose zero nodes the program replaces by 1e-30 before its spline, and all the groups'
    second derivatives are computed in one pass."""
    x = XE
    n = len(x)
    CE = np.empty((N_ION, 100, V.shape[2]))
    groups, cols = [], []
    for zi in range(N_ION):
        q = AWT[zi] * ENQ if Q is None else Q[zi]
        lo = q <= x[0]; hi = q >= x[-1]
        CE[zi, lo] = V[zi][0]; CE[zi, hi] = V[zi][-1]
        mid = ~(lo | hi)
        br = np.searchsorted(x, q, side='right') - 1
        for i in np.unique(br[mid]):
            Ym = V[zi].copy()
            Ym[i][Ym[i] == 0] = 1e-30
            Ym[i + 1][Ym[i + 1] == 0] = 1e-30
            groups.append((zi, int(i), np.nonzero(mid & (br == i))[0], Ym))
            cols.append(Ym)
    if not groups:
        return CE
    m = V.shape[2]
    Y2 = _natural_y2(x, np.concatenate(cols, axis=1))
    for g, (zi, i, ks, Ym) in enumerate(groups):
        y2 = Y2[:, g * m:(g + 1) * m]
        Y = V[zi]
        ylo, yhi = Y[i], Y[i + 1]
        h = x[i + 1] - x[i]
        for k in ks:
            xq = AWT[zi] * ENQ[k] if Q is None else Q[zi][k]
            lin = yhi + (xq - x[i + 1]) * (yhi - ylo) / (x[i + 1] - x[i])
            a = (x[i + 1] - xq) / h; b = (xq - x[i]) / h
            sv = a * Ym[i] + b * Ym[i + 1] + ((a ** 3 - a) * y2[i] + (b ** 3 - b) * y2[i + 1]) * h * h / 6.0
            v = np.where(((ylo >= sv) & (sv >= yhi)) | ((sv >= ylo) & (yhi >= sv)), sv, lin)
            CE[zi, k] = np.where((v < 0) & (ylo >= 0) & (yhi >= 0), 1e-30, v)
    return CE


class Response:
    """D[26, 100] at a depth, the program's way, including the quantity factor (K)."""

    def __init__(self, tabs: T.ShowerTables, quantity: str, particle: int = 0):
        self.quantity, self.particle = quantity, particle
        self.K = k_quantity(quantity)
        V = tabs.values(quantity, particle).astype(float).copy()          # [26, 19 E, 19 X], X index 0 = 1035.1
        if quantity != 'FLUX':
            V[:, :, 18] = V[:, :, 18] * TOP + V[:, :, 17]
        CE = _energy_splines(V)
        self.CEd = CE[:, :, ::-1].reshape(-1, 19).T.copy()                 # [19 ascending depth, 2600]
        self._br = {}

    def _bracket(self, i: int):
        """The rows kcspline needs for bracket i, computed once: the nodes with zeros replaced by 1e-30 and the
        natural spline's second derivatives, by the same recursion as kcspline (so the values are bit-identical)."""
        b = self._br.get(i)
        if b is None:
            Ym = self.CEd.copy()
            Ym[i][Ym[i] == 0] = 1e-30
            Ym[i + 1][Ym[i + 1] == 0] = 1e-30
            y2 = _natural_y2(XD, Ym)
            b = self._br[i] = (Ym[i].copy(), Ym[i + 1].copy(), y2[i].copy(), y2[i + 1].copy())
        return b

    def _kc_depth(self, xq: float) -> np.ndarray:
        """kcspline(XD, self.CEd, xq) with the per-bracket parts precomputed; same expressions, same order."""
        x, Y = XD, self.CEd
        if xq <= x[0]:
            return Y[0].copy()
        if xq >= x[-1]:
            return Y[-1].copy()
        i = int(np.searchsorted(x, xq, side='right') - 1)
        ylo, yhi = Y[i], Y[i + 1]
        lin = yhi + (xq - x[i + 1]) * (yhi - ylo) / (x[i + 1] - x[i])
        Ymi, Ymj, y2i, y2j = self._bracket(i)
        h = x[i + 1] - x[i]; a = (x[i + 1] - xq) / h; b = (xq - x[i]) / h
        s = a * Ymi + b * Ymj + ((a ** 3 - a) * y2i + (b ** 3 - b) * y2j) * h * h / 6.0
        v = np.where(((ylo >= s) & (s >= yhi)) | ((s >= ylo) & (yhi >= s)), s, lin)
        return np.where((v < 0) & (ylo >= 0) & (yhi >= 0), 1e-30, v)

    @functools.lru_cache(maxsize=4096)
    def at_depth(self, depth: float) -> np.ndarray:
        X = float(depth)
        if X > _D['ground_depth']:
            v = self._kc_depth(_D['ground_depth']) * 0.5 ** ((X - _D['ground_depth']) / _D['ground_halving_depth'])
        else:
            v = self._kc_depth(X)
        v = v.reshape(N_ION, 100) * self.K
        v.setflags(write=False)
        return v


_Z = np.arange(1, N_ION + 1, dtype=float)
_RUP = np.array([AWT[zi] / (zi + 1) * np.sqrt(UP * (UP + 2 * NUCM[zi])) for zi in range(N_ION)])   # [26, 100]
_RLO = np.array([AWT[zi] / (zi + 1) * np.sqrt(LO * (LO + 2 * NUCM[zi])) for zi in range(N_ION)])
_MC = NUCM[:N_ION] * AWT[:N_ION]
_WFULL = np.array([AINT[zi] * (UP - LO) for zi in range(N_ION)])
_WUP = np.array([AINT[zi] * UP for zi in range(N_ION)])


def bin_weights(rapp_gv: float) -> np.ndarray:
    """[26, 100] energy-bin widths (GeV total) passed by the apparent cutoff, the program's way. The edge rigidities
    are precomputed with the same expressions as bin_weights_reference (bit-identical)."""
    Ec = np.array([np.sqrt((rapp_gv * Z) ** 2 + Mc * Mc) - Mc for Z, Mc in zip(range(1, N_ION + 1), _MC)])   # scalar, as the reference (an array square rounds differently)
    full = (_RUP >= rapp_gv) & (_RLO > rapp_gv)
    part = (_RUP >= rapp_gv) & ~(_RLO > rapp_gv)
    return np.where(full, _WFULL, 0.0) + np.where(part, _WUP - Ec[:, None], 0.0)


def bin_weights_reference(rapp_gv: float) -> np.ndarray:
    """The loop form of bin_weights, kept for the tests."""
    W = np.zeros((N_ION, 100))
    for zi in range(N_ION):
        Z = zi + 1
        r_up = AWT[zi] / Z * np.sqrt(UP * (UP + 2 * NUCM[zi]))
        r_lo = AWT[zi] / Z * np.sqrt(LO * (LO + 2 * NUCM[zi]))
        Mc = NUCM[zi] * AWT[zi]
        Ec = np.sqrt((rapp_gv * Z) ** 2 + Mc * Mc) - Mc
        full = (r_up >= rapp_gv) & (r_lo > rapp_gv)
        part = (r_up >= rapp_gv) & ~(r_lo > rapp_gv)
        W[zi] = np.where(full, AINT[zi] * (UP - LO), 0.0) + np.where(part, AINT[zi] * UP - Ec, 0.0)
    return W


# --- GCR model 4 spectrum (ISO 15390 LIS + CARI-6 potential), parameters from the FAA executable ---------------
_EXE_SHA = '7546c66edfb030dd00608761f211c816db07e41ce334b3359f71000d8bdd5bfe'
_EXE_NAMES = ('cari7a_4.2.0(intel_linux)', 'opencari')
_PARAM_VA = {'C': 0x79bfd8, 'alpha': 0x79c198, 'gamma': 0x79c0b8}


@functools.lru_cache(maxsize=4)
def lis_parameters(data_dir: str):
    """ISO 15390 LIS parameters as the program holds them, read from its executable (None if absent)."""
    for nm in _EXE_NAMES:
        p = pathlib.Path(data_dir) / nm
        if p.is_file():
            b = p.read_bytes()
            if hashlib.sha256(b).hexdigest() != _EXE_SHA:
                continue
            def rd(va):
                off = va - 0x7996a0 + 0x1996a0
                return np.array(struct.unpack('<29d', b[off:off + 8 * 29]))[1:29]
            return {k: rd(v) for k, v in _PARAM_VA.items()}
    return None


def _e10_3(a):
    a = np.asarray(a, dtype=float)
    return np.vectorize(lambda v: float('%.3E' % v))(a) if a.size else a


@functools.lru_cache(maxsize=512)
def flux_model4(U_mv: float, data_dir: str, rounded: bool = True):
    """[28, 100] flux nuclei/(m2 s sr GeV) on the program's grid, or None without the parameters."""
    P = lis_parameters(data_dir)
    if P is None:
        return None
    U = U_mv / 1000.0
    F = np.zeros((28, 100))
    for zi in range(28):
        Z = zi + 1; M = AWT[zi]; Ai = AINT[zi]; m2 = 2.0 * NUCM[zi]
        e0 = EN_SPEC + U * Z / Ai
        R0 = np.sqrt(e0 * (e0 + m2)) * (M / Z)
        moz = NUCM[zi] * M / Z
        b0 = R0 / np.sqrt(moz * moz + R0 * R0)
        rr = np.sqrt((m2 + EN_SPEC) * EN_SPEC) * (M / Z) / R0
        F[zi] = P['C'][zi] * b0 ** P['alpha'][zi] / R0 ** P['gamma'][zi] * (M / Z * _D['energy_node_scale']) \
            * rr * rr / b0 * 1000.0 / Ai
    F = _e10_3(F) if rounded else F
    F.setflags(write=False)
    return F


def total(resp: Response, depth: float, sky_w: float, flux: np.ndarray, rapp_gv: float, by_ion: bool = False):
    D = resp.at_depth(depth)
    c = D * flux[:N_ION] * bin_weights(rapp_gv) * (UNIT * sky_w)
    return c


def _e4(v):
    return float('%.3E' % v)


# hff_ reads the response of the quantity's TOTAL column (the last of each block of 38), whatever particle was asked;
# for DSI3 the program reads the DSI5 total (its block-6 branch points at column 228). Kept as the program does it.
_EXT_BLOCK = {'FLUX': 'FLUX', 'E103': 'E103', 'E60': 'E60', 'H10': 'H10', 'WBD': 'WBD',
              'DSI5': 'DSI5', 'DSI3': 'DSI5', 'N64': 'N64'}


def ext_quantity(quantity: str) -> str:
    return _EXT_BLOCK[quantity]


_KE49 = np.array([_e4(AINT[zi] * EN[49]) for zi in range(N_ION)])
_KE55 = np.array([_e4(AINT[zi] * EN[55]) for zi in range(N_ION)])
_EXT_LO = np.array([AINT[zi] * LO[99] for zi in range(N_ION)])
_EXT_HI = np.array([AINT[zi] * UP[99] for zi in range(N_ION)])
_EXT_FLUX = {}


def _ext_flux_part(flux: np.ndarray):
    """Per ion, from the spectrum alone (the same scalar arithmetic as ext_multipliers_reference): whether the term
    applies, C/(-g2), C/(-g1), lo**g2, lo**g1 and (hi - lo) * Fl. Cached per spectrum array (flux_model4 caches them)."""
    hit = _EXT_FLUX.get(id(flux))
    if hit is not None and hit[0] is flux:
        return hit[1]
    ok = np.zeros(N_ION, bool); c2 = np.zeros(N_ION); c1 = np.zeros(N_ION); den = np.ones(N_ION)
    p2 = np.zeros(N_ION); p1 = np.zeros(N_ION)
    for zi in range(N_ION):
        A = AINT[zi]
        Fl, Fa = flux[zi, 99], flux[zi, 89]
        if Fl <= 0 or Fa <= 0:
            continue
        g1 = np.log(Fa / Fl) / np.log(_e4(A * EN[89]) / _e4(A * EN[99])) + 1.0
        g2 = g1 + 1.0
        Eu = A * (EN[98] + (EN[99] - EN[98]) * 0.5)
        El = A * (EN[97] + (EN[98] - EN[97]) * 0.5)
        C = (Eu - El) * Fl * g1 / (Eu ** g1 - El ** g1)
        lo, hi = A * LO[99], A * UP[99]
        ok[zi] = True
        c2[zi], c1[zi], p2[zi], p1[zi], den[zi] = C / (-g2), C / (-g1), lo ** g2, lo ** g1, (hi - lo) * Fl
    res = (ok, c2, c1, den, p2, p1)
    if len(_EXT_FLUX) > 1024:
        _EXT_FLUX.clear()
    _EXT_FLUX[id(flux)] = (flux, res)
    return res


def ext_multipliers(resp: Response, depth: float, flux: np.ndarray) -> np.ndarray:
    """As ext_multipliers_reference, with the spectrum's part cached and the response's part done for all ions at
    once: num = C/(-g2) * m * 400 * lo**g2 + C/(-g1) * Db * lo**g1, left to right as the reference evaluates it."""
    ok, c2, c1, den, p2, p1 = _ext_flux_part(flux)
    D = resp.at_depth(depth)
    Da, Db = D[:N_ION, 49], D[:N_ION, 55]
    m = (Db - Da) / (_KE55 - _KE49)
    num = c2 * m * 400.0 * p2 + c1 * Db * p1
    return np.where(ok, np.maximum(1.0, num / den), 1.0)


def ext_multipliers_reference(resp: Response, depth: float, flux: np.ndarray) -> np.ndarray:
    """resp: the total-column response from ext_quantity(). EXT_FINAL = YES (hff_): the factor on each ion's last-bin contribution for the flux above the last bin.
    A power law fitted to the flux at grid points 90 and 100, normalized over the last two bins' midpoints; a
    response linear in energy from grid points 50 and 56 (slope weighted by 400 in the program); integrated from the
    last bin's lower edge to infinity, divided by the bin's own flux x width; at least 1. Energies as the program
    reads them back from its spectrum file (4 significant digits)."""
    D = resp.at_depth(depth)
    out = np.ones(N_ION)
    for zi in range(N_ION):
        A = AINT[zi]
        ke = lambda k: _e4(A * EN[k])
        Fl, Fa = flux[zi, 99], flux[zi, 89]
        if Fl <= 0 or Fa <= 0:
            continue
        g1 = np.log(Fa / Fl) / np.log(ke(89) / ke(99)) + 1.0
        g2 = g1 + 1.0
        Eu = A * (EN[98] + (EN[99] - EN[98]) * 0.5)
        El = A * (EN[97] + (EN[98] - EN[97]) * 0.5)
        C = (Eu - El) * Fl * g1 / (Eu ** g1 - El ** g1)
        lo, hi = A * LO[99], A * UP[99]
        Da, Db = D[zi, 49], D[zi, 55]
        m = (Db - Da) / (ke(55) - ke(49))
        num = C / (-g2) * m * 400.0 * lo ** g2 + C / (-g1) * Db * lo ** g1
        out[zi] = max(1.0, num / ((hi - lo) * Fl))
    return out


# Altitude -> depth, the program's way (ft2gpcms_, km2depth_): a natural cubic spline (tdspline_, end slopes 1e30)
# through ATMOSPHERE/FT-GM.DAT with x in feet (kft x 1000); km are first turned into feet with the float32 factor.
FT_TO_KM = 0.00030479999259114265


@functools.lru_cache(maxsize=4)
def _ftgm(data_dir: str):
    rows = []
    for line in (pathlib.Path(data_dir) / 'ATMOSPHERE' / 'FT-GM.DAT').read_text(encoding='latin-1').splitlines():
        p = [x.strip() for x in line.split(',')]
        try:
            rows.append((float(p[0]) * 1000.0, float(p[1])))
        except (ValueError, IndexError):
            continue
    a = np.array(rows)
    return a[:, 0], a[:, 1], _natural_y2(a[:, 0], a[:, 1][:, None])[:, 0]


def depth_from_feet(feet: float, data_dir: str) -> float:
    x, y, y2 = _ftgm(data_dir)
    f = float(feet)
    if not (-600.0 <= f <= 400000.0):
        raise ValueError('altitude out of the program\'s range (-600 to 400,000 ft)')
    klo, khi = 0, len(x) - 1
    while khi - klo > 1:
        k = (khi + klo) // 2
        if x[k] > f:
            khi = k
        else:
            klo = k
    h = x[khi] - x[klo]; A = (x[khi] - f) / h; B = (f - x[klo]) / h
    return float(A * y[klo] + B * y[khi] + ((A ** 3 - A) * y2[klo] + (B ** 3 - B) * y2[khi]) * h * h / 6.0)


def km_from_depth(depth: float, data_dir: str) -> float:
    """Depth (g/cm2) -> altitude (km), the program's way (km_): its kcspline rule with depth as x through FT-GM.DAT
    (kft), times the float32 0.3048. Depths above 1035.0837 g/cm2 are refused by the program."""
    x, y, _ = _ftgm(data_dir)                    # x: feet ascending, y: depth descending
    order = np.argsort(y, kind='stable')
    g = y[order]; kft = (x[order] / 1000.0)[:, None]
    d = float(depth)
    if d < 1.0000000116860974e-07:
        d = 1.0000000116860974e-07
    return float(kcspline(g, kft, d)[0]) * 0.30480000376701355


# ---------------------------------------------------------------------------------------- superposition (S1, SUPERPOS)
# The program's superposition approximation (pftd_, nftd_ in dose_; read 20 Dec 2026): every ion of mass number A and
# charge Z enters as Z protons and A - Z neutrons. The proton response is the hydrogen table at the ion's energy per
# nucleon as the spectrum file gives it, round4(A E)/A; the neutron response is SHOWERS/nushower.dat at that energy
# divided by A once more (the program divides twice; kept as the program does it). Bins, flux, pass band, sky and
# constants are the ion's own.

def _r4(a):
    return np.array([float('%.4g' % v) for v in a])


@functools.lru_cache(maxsize=2)
def _nu_table(data_dir: str):
    return T.parse_shower_file(pathlib.Path(data_dir) / 'SHOWERS' / 'nushower.dat')


class SuperResponse:
    """Z p + (A - Z) n per ion and grid energy at a depth, with K; same interface as Response."""

    def __init__(self, tabs: T.ShowerTables, quantity: str, particle: int, data_dir: str):
        self.quantity, self.particle = quantity, particle
        self.K = k_quantity(quantity)
        q = T.QUANTITIES.index(quantity)
        s = 37 if particle == 0 else particle - 1
        VH = tabs.values(quantity, particle).astype(float)[0].copy()
        VN = _nu_table(data_dir)[:, :, s, q, 0].copy()
        if quantity != 'FLUX':
            VH[:, 18] = VH[:, 18] * TOP + VH[:, 17]
            VN[:, 18] = VN[:, 18] * TOP + VN[:, 17]
        A = AINT[:N_ION]
        QP = np.array([_r4(A[z] * EN_SPEC) / A[z] for z in range(N_ION)])
        QN = QP / A[:, None]
        CP = _energy_splines(np.repeat(VH[None], N_ION, axis=0), QP)
        CN = _energy_splines(np.repeat(VN[None], N_ION, axis=0), QN)
        self.CPd = CP[:, :, ::-1].reshape(-1, 19).T.copy()
        self.CNd = CN[:, :, ::-1].reshape(-1, 19).T.copy()
        self.Zc = np.arange(1, N_ION + 1, dtype=float)[:, None]
        self.Nc = A[:, None] - self.Zc

    def _depth(self, C, X):
        if X > _D['ground_depth']:
            return kcspline(XD, C, _D['ground_depth']) * 0.5 ** ((X - _D['ground_depth']) / _D['ground_halving_depth'])
        return kcspline(XD, C, X)

    @functools.lru_cache(maxsize=4096)
    def parts_at_depth(self, depth: float):
        X = float(depth)
        p = self._depth(self.CPd, X).reshape(N_ION, 100) * self.K
        n = self._depth(self.CNd, X).reshape(N_ION, 100) * self.K
        return p, n

    @functools.lru_cache(maxsize=4096)
    def at_depth(self, depth: float) -> np.ndarray:
        p, n = self.parts_at_depth(depth)
        v = self.Zc * p + self.Nc * n
        v.setflags(write=False)
        return v


# ---------------------------------------------------------------------------------------- vehicle shielding (VEHICLE)
# CARI.INI VEHICLE = YES with VEHICLE.DAT (aluminium, HDPE, added air, g/cm2), as the program applies it (structures_,
# read 20 Dec 2026): the shower response is taken at the atmospheric depth plus the total shield thickness, and the
# dose is multiplied by the thickness-weighted mean of each material's factor (air 1). The material factors are the
# program's polynomials (aluminum_, polyeth_) with their argument held at 70; for quantities other than the effective
# doses and H*(10) the program uses their square root.
_SH_C0 = (1.0011999607086182, -1.4569999621016905e-05, 1.9140000517836597e-07)
_SH_C1 = (0.006643999833613634, -0.0002674999996088445, 2.897000058510457e-06)
_SH_C2 = (0.0, 2.8459999157348648e-06, -4.382999918561836e-08)
_SH_A0 = 70.0


def _f_aluminium(t):
    C0, C1, C2, a0 = _SH_C0, _SH_C1, _SH_C2, _SH_A0
    return ((C2[1] * t * t + C0[1] + C1[1] * t + (C2[2] * t * t + C0[2] + C1[2] * t) * a0) * a0
            + C2[0] * t * t + C0[0] + C1[0] * t)


def _f_polyethylene(t):
    C0, C1, C2 = _SH_C0, _SH_C1, _SH_C2
    x = t * 1.5
    y = _SH_A0 * 0.20000000298023224
    return 1.0 / ((C2[0] * x + C1[0]) * x + ((C2[1] * x + C1[1]) * x + ((C2[2] * x + C1[2]) * x + C0[2]) * y + C0[1]) * y
                  + C0[0])


def vehicle_shield(vehicle, quantity: str, depth: float):
    """(depth for the response, dose factor) for shields (aluminium, HDPE, air) in g/cm2."""
    al, pe, air = (float(v) for v in vehicle)
    tot = al + pe + air
    if tot <= 0.0:
        return depth, 1.0
    fa, fp = _f_aluminium(al), _f_polyethylene(pe)
    if quantity not in ('E103', 'E60', 'H10'):
        fa, fp = np.sqrt(fa), np.sqrt(fp)
    return depth + tot, float((al * fa + pe * fp + air * 1.0) / tot)
