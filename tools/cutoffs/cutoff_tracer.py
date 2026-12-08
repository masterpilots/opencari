"""Open effective vertical cutoff rigidity by trajectory tracing (build-time tool; numpy + numba).

Method (after Shea, Smart & McCracken 1965; Cooke et al. 1991; Smart & Shea 2013, the report
reproduced as Appendix A of DOT/FAA/AM-19/04):
  * internal geomagnetic field only: IGRF/DGRF spherical harmonics (IGRF-14 file, CC BY 4.0);
  * a negatively charged particle of rigidity R is launched vertically upward from 20 km above
    the reference ellipsoid (the time reverse of a positive particle arriving vertically);
  * the trajectory is ALLOWED if it reaches 25 Earth radii, FORBIDDEN if it comes back below
    the re-entry altitude (or is still wandering after `maxsteps` steps);
  * rigidities are scanned downward in 0.01 GV steps. RU = last allowed rigidity above the
    first forbidden one, RL = lowest allowed rigidity, and the effective cutoff
    RC = RU - (sum of the allowed bands between RL and RU).

Everything here is written from the published equations; no third-party tracing code is used.
Units: km, Gauss, GV.
"""
from __future__ import annotations

import math
import pathlib

import numpy as np
from numba import njit, prange

A_REF = 6371.2            # IGRF reference radius, km
WGS_A = 6378.137          # WGS-84 semi-major axis, km
WGS_B = 6356.7523142      # WGS-84 semi-minor axis, km
GYRO_KM = 33.35641        # gyroradius (km) = GYRO_KM * R(GV) / B(Gauss)
NMAX = 13

HERE = pathlib.Path(__file__).resolve().parent
IGRF_FILE = HERE / 'data' / 'igrf14coeffs.txt'


# ----------------------------------------------------------------------------- coefficients
def load_igrf(path=IGRF_FILE):
    """Return (epochs, g[epoch, n, m], h[epoch, n, m], sv_g, sv_h) in nT (SV in nT/yr)."""
    epochs = None
    rows = []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        p = line.split()
        if p[0] == 'g/h':
            epochs = [float(x) for x in p[3:-1]]
            continue
        if p[0] in ('g', 'h'):
            rows.append((p[0], int(p[1]), int(p[2]), [float(x) for x in p[3:]]))
    ne = len(epochs)
    g = np.zeros((ne, NMAX + 1, NMAX + 1))
    h = np.zeros((ne, NMAX + 1, NMAX + 1))
    svg = np.zeros((NMAX + 1, NMAX + 1))
    svh = np.zeros((NMAX + 1, NMAX + 1))
    for kind, n, m, vals in rows:
        (g if kind == 'g' else h)[:, n, m] = vals[:ne]
        (svg if kind == 'g' else svh)[n, m] = vals[ne]
    return np.array(epochs), g, h, svg, svh


def coeffs_for(year: float, path=IGRF_FILE):
    """Gauss coefficients (nT) at a decimal year: linear between 5-year models, secular
    variation after the last one (valid to last epoch + 5)."""
    ep, g, h, svg, svh = load_igrf(path)
    if year >= ep[-1]:
        dt = year - ep[-1]
        return g[-1] + dt * svg, h[-1] + dt * svh
    if year <= ep[0]:
        return g[0].copy(), h[0].copy()
    k = int(np.searchsorted(ep, year, side='right') - 1)
    t = (year - ep[k]) / (ep[k + 1] - ep[k])
    return (1 - t) * g[k] + t * g[k + 1], (1 - t) * h[k] + t * h[k + 1]


def _recursion_tables():
    cnn = np.ones(NMAX + 1)
    a = np.zeros((NMAX + 1, NMAX + 1))
    b = np.zeros((NMAX + 1, NMAX + 1))
    for n in range(2, NMAX + 1):
        cnn[n] = math.sqrt((2 * n - 1) / (2 * n))
    for n in range(1, NMAX + 1):
        for m in range(0, n):
            d = math.sqrt(n * n - m * m)
            a[n, m] = (2 * n - 1) / d
            b[n, m] = math.sqrt((n - 1) ** 2 - m * m) / d if n >= 2 and (n - 1) >= m else 0.0
    return cnn, a, b


CNN, RA, RB = _recursion_tables()


# ----------------------------------------------------------------------------- field
@njit(cache=True, fastmath=True)
def bfield(x, y, z, g, h, nmax, adaptive, cnn, ra, rb):
    """IGRF field in Gauss, Earth-fixed Cartesian components, position in km.

    adaptive=1 drops high degrees far from Earth, where they are below ~1e-5 of the dipole
    (degree limit 3 + 30/(r/Re + 2), the rule used in Tsyganenko's GEOPACK)."""
    rho2 = x * x + y * y
    r = math.sqrt(rho2 + z * z)
    rho = math.sqrt(rho2)
    ct = z / r
    st = rho / r
    if rho < 1e-9:
        cp = 1.0
        sp = 0.0
        st = 1e-12
    else:
        cp = x / rho
        sp = y / rho
    ar = A_REF / r
    nm = nmax
    if adaptive:
        lim = 3 + int(30.0 / (r / A_REF + 2.0))
        if lim < nm:
            nm = lim
    br = 0.0
    bt = 0.0
    bp = 0.0
    pmm = 1.0
    dpmm = 0.0
    cm = 1.0
    sm = 0.0
    arm = ar * ar
    for m in range(0, nm + 1):
        if m > 0:
            f = cnn[m]
            dnew = f * (st * dpmm + ct * pmm)
            pmm = f * st * pmm
            dpmm = dnew
            cnew = cm * cp - sm * sp
            sm = sm * cp + cm * sp
            cm = cnew
            arm *= ar
        p2 = 0.0
        dp2 = 0.0
        p1 = pmm
        dp1 = dpmm
        arn = arm
        sgr = 0.0
        shr = 0.0
        sgt = 0.0
        sht = 0.0
        sgp = 0.0
        shp = 0.0
        for n in range(m, nm + 1):
            if n > m:
                p = ra[n, m] * ct * p1 - rb[n, m] * p2
                dp = ra[n, m] * (ct * dp1 - st * p1) - rb[n, m] * dp2
                p2 = p1
                dp2 = dp1
                p1 = p
                dp1 = dp
                arn *= ar
            if n >= 1:
                gg = g[n, m] * arn
                hh = h[n, m] * arn
                sgr += (n + 1) * gg * p1
                shr += (n + 1) * hh * p1
                sgt += gg * dp1
                sht += hh * dp1
                sgp += gg * p1
                shp += hh * p1
        br += cm * sgr + sm * shr
        bt -= cm * sgt + sm * sht
        bp += m * (sm * sgp - cm * shp)
    bp /= st
    bh = br * st + bt * ct
    bx = (bh * cp - bp * sp) * 1e-5
    by = (bh * sp + bp * cp) * 1e-5
    bz = (br * ct - bt * st) * 1e-5
    return bx, by, bz


@njit(cache=True, fastmath=True)
def _altitude(x, y, z):
    """Height above the WGS-84 ellipsoid along the radius (km); within ~10 m of geodetic
    height below 100 km."""
    r = math.sqrt(x * x + y * y + z * z)
    c = math.sqrt(x * x + y * y) / r
    s = z / r
    return r - WGS_A * WGS_B / math.sqrt((WGS_B * c) ** 2 + (WGS_A * s) ** 2)


@njit(cache=True)
def start_state(lat, lon, alt_km, geodetic):
    """Position (km) and upward unit vector at a point. geodetic=1: latitude is geodetic and
    'vertical' is the ellipsoid normal; geodetic=0: geocentric latitude, radial vertical on a
    sphere of radius 6371.2 km."""
    la = math.radians(lat)
    lo = math.radians(lon)
    cl = math.cos(la)
    sl = math.sin(la)
    if geodetic:
        e2 = 1.0 - (WGS_B / WGS_A) ** 2
        nn = WGS_A / math.sqrt(1.0 - e2 * sl * sl)
        x = (nn + alt_km) * cl * math.cos(lo)
        y = (nn + alt_km) * cl * math.sin(lo)
        z = (nn * (1.0 - e2) + alt_km) * sl
    else:
        rr = A_REF + alt_km
        x = rr * cl * math.cos(lo)
        y = rr * cl * math.sin(lo)
        z = rr * sl
    return x, y, z, cl * math.cos(lo), cl * math.sin(lo), sl


# ----------------------------------------------------------------------------- one trajectory
@njit(cache=True, fastmath=True)
def trace(x, y, z, ux, uy, uz, rig, g, h, nmax, adaptive, cnn, ra, rb,
          alpha, reentry_km, geodetic, escape_re, maxsteps):
    """Trace one reverse trajectory. Returns (status, steps): 1 allowed (escaped), 0 forbidden
    (re-entered), -1 undecided after maxsteps (counted as forbidden by the caller)."""
    k = -1.0 / (GYRO_KM * rig)          # negative charge: time-reversed positive particle
    r_esc = escape_re * A_REF
    for step in range(maxsteps):
        b1x, b1y, b1z = bfield(x, y, z, g, h, nmax, adaptive, cnn, ra, rb)
        bmag = math.sqrt(b1x * b1x + b1y * b1y + b1z * b1z)
        r = math.sqrt(x * x + y * y + z * z)
        hs = alpha * GYRO_KM * rig / bmag
        cap = 0.08 * r
        if hs > cap:
            hs = cap
        if geodetic:
            alt = _altitude(x, y, z)
        else:
            alt = r - A_REF
        near = 4.0 + 0.25 * (alt - reentry_km)      # fine steps while skimming the atmosphere
        if near < 1.0:
            near = 1.0
        if hs > near:
            hs = near
        # RK4 in arc length: dx/ds = u, du/ds = k u x B
        k1x = k * (uy * b1z - uz * b1y)
        k1y = k * (uz * b1x - ux * b1z)
        k1z = k * (ux * b1y - uy * b1x)
        h2 = 0.5 * hs
        ax = ux + h2 * k1x
        ay = uy + h2 * k1y
        az = uz + h2 * k1z
        bx, by, bz = bfield(x + h2 * ux, y + h2 * uy, z + h2 * uz, g, h, nmax, adaptive, cnn, ra, rb)
        k2x = k * (ay * bz - az * by)
        k2y = k * (az * bx - ax * bz)
        k2z = k * (ax * by - ay * bx)
        cx = ux + h2 * k2x
        cy = uy + h2 * k2y
        cz = uz + h2 * k2z
        bx, by, bz = bfield(x + h2 * ax, y + h2 * ay, z + h2 * az, g, h, nmax, adaptive, cnn, ra, rb)
        k3x = k * (cy * bz - cz * by)
        k3y = k * (cz * bx - cx * bz)
        k3z = k * (cx * by - cy * bx)
        dx = ux + hs * k3x
        dy = uy + hs * k3y
        dz = uz + hs * k3z
        bx, by, bz = bfield(x + hs * cx, y + hs * cy, z + hs * cz, g, h, nmax, adaptive, cnn, ra, rb)
        k4x = k * (dy * bz - dz * by)
        k4y = k * (dz * bx - dx * bz)
        k4z = k * (dx * by - dy * bx)
        x += hs / 6.0 * (ux + 2.0 * ax + 2.0 * cx + dx)
        y += hs / 6.0 * (uy + 2.0 * ay + 2.0 * cy + dy)
        z += hs / 6.0 * (uz + 2.0 * az + 2.0 * cz + dz)
        ux += hs / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        uy += hs / 6.0 * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        uz += hs / 6.0 * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
        un = 1.0 / math.sqrt(ux * ux + uy * uy + uz * uz)
        ux *= un
        uy *= un
        uz *= un
        r = math.sqrt(x * x + y * y + z * z)
        if r > r_esc:
            return 1, step + 1
        if r < WGS_A + reentry_km + 1.0:
            if geodetic:
                alt = _altitude(x, y, z)
            else:
                alt = r - A_REF
            if alt < reentry_km:
                return 0, step + 1
    return -1, maxsteps


# ----------------------------------------------------------------------------- one location
@njit(cache=True, fastmath=True)
def cutoff_point(lat, lon, g, h, nmax, adaptive, cnn, ra, rb, alt_km, reentry_km, geodetic,
                 alpha, escape_re, maxsteps, dr, stop_min, stop_frac, rtop, full):
    """Scan rigidity downward. Returns (RC, RU, RL, n_traj, n_steps, n_undecided).

    A coarse scan (0.5 GV) from rtop finds the neighborhood of the cutoff; the fine scan (dr)
    starts 1 GV above the first coarse forbidden rigidity and runs down until a forbidden run
    of max(stop_min, stop_frac*RU) GV (or to dr when full=1)."""
    x0, y0, z0, ux, uy, uz = start_state(lat, lon, alt_km, geodetic)
    ntraj = 0
    nsteps = 0
    nund = 0
    rf = 0.0
    rr = rtop
    while rr > 0.25:
        s, n = trace(x0, y0, z0, ux, uy, uz, rr, g, h, nmax, adaptive, cnn, ra, rb,
                     alpha, reentry_km, geodetic, escape_re, maxsteps)
        ntraj += 1
        nsteps += n
        if s != 1:
            rf = rr
            break
        rr -= 0.5
    i = int(round(min(rf + 1.0, rtop) / dr))
    iu = -1          # index of RU
    il = -1          # index of RL
    nallow = 0       # allowed rigidities below RU
    run = 0          # current run of forbidden
    while i >= 1:
        s, n = trace(x0, y0, z0, ux, uy, uz, i * dr, g, h, nmax, adaptive, cnn, ra, rb,
                     alpha, reentry_km, geodetic, escape_re, maxsteps)
        ntraj += 1
        nsteps += n
        if s == -1:
            nund += 1
        if s == 1:
            if iu >= 0:
                nallow += 1
                il = i
            run = 0
        else:
            if iu < 0:
                iu = i + 1
            run += 1
            if full == 0:
                need = stop_frac * iu * dr
                if need < stop_min:
                    need = stop_min
                if run * dr >= need:
                    break
        i -= 1
    if iu < 0:       # allowed all the way down
        return 0.0, 0.0, 0.0, ntraj, nsteps, nund
    ru = iu * dr
    rl = il * dr if il > 0 else ru
    rc = ru - nallow * dr
    return rc, ru, rl, ntraj, nsteps, nund


@njit(cache=True, parallel=True, fastmath=True)
def cutoff_points(lats, lons, g, h, nmax, adaptive, cnn, ra, rb, alt_km, reentry_km, geodetic,
                  alpha, escape_re, maxsteps, dr, stop_min, stop_frac, rtop, full):
    n = lats.shape[0]
    out = np.zeros((n, 6))
    for j in prange(n):
        rc, ru, rl, nt, ns, nu = cutoff_point(lats[j], lons[j], g, h, nmax, adaptive, cnn, ra, rb,
                                              alt_km, reentry_km, geodetic, alpha, escape_re,
                                              maxsteps, dr, stop_min, stop_frac, rtop, full)
        out[j, 0] = rc
        out[j, 1] = ru
        out[j, 2] = rl
        out[j, 3] = nt
        out[j, 4] = ns
        out[j, 5] = nu
    return out


DEFAULTS = dict(alt_km=20.0, reentry_km=20.0, geodetic=1, alpha=0.05, escape_re=25.0,
                maxsteps=40000, dr=0.01, stop_min=0.5, stop_frac=0.3, rtop=20.0, full=0,
                adaptive=1)


def compute(lats, lons, year, nmax=None, **kw):
    """Effective vertical cutoffs for arrays of geographic latitude and east longitude at an
    IGRF epoch. Returns an array [n, 6]: RC, RU, RL, trajectories, RK4 steps, undecided."""
    p = dict(DEFAULTS)
    p.update(kw)
    g, h = coeffs_for(year)
    if nmax is None:
        nmax = 13 if (np.abs(g[11:]).sum() + np.abs(h[11:]).sum()) > 0 else 10
    lats = np.ascontiguousarray(lats, dtype=np.float64)
    lons = np.ascontiguousarray(lons, dtype=np.float64)
    return cutoff_points(lats, lons, g, h, nmax, p['adaptive'], CNN, RA, RB, p['alt_km'],
                         p['reentry_km'], p['geodetic'], p['alpha'], p['escape_re'],
                         p['maxsteps'], p['dr'], p['stop_min'], p['stop_frac'], p['rtop'],
                         p['full'])
