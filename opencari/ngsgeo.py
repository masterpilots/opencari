"""The geodesic routines of the FAA program's flight modes, as it runs them (read 20 Dec 2026 from CARI-7A 4.2.0):
NGS's GPNHRI (Vincenty's inverse with Helmert's series, iteration limit 8, tolerance 5e-14) for the distance and the
initial azimuth, and NGS's DIRCT1 inside FORWARD (Vincenty's direct, tolerance 5e-14) for each point, on the GRS 80
ellipsoid the program carries (a = 6378137 m, f = 0.0033528106811836675). Both are public-domain NGS algorithms
(Vincenty, 1975); the engine's own geodesic.py stays the default outside the FAA compatibility mode."""
from __future__ import annotations

import math

A = 6378137.0
F = 0.0033528106811836675
ESQ = F * (2.0 - F)
PI = 3.141592653589793
RAD = 57.29577951308232
TOL0, TOL1, TOL2 = 5e-15, 5e-14, 0.007
EPS = 5e-14


def inverse(lat1, lon1, lat2, lon2):
    """GPNHRI. Degrees in (east positive). Returns (distance m, azimuth 1 rad clockwise from north, azimuth 2 rad)."""
    p1, p2 = lat1 / RAD, lat2 / RAD
    e1, e2 = (lon1 % 360.0) / RAD, (lon2 % 360.0) / RAD
    twopi = PI + PI
    if abs(e2 - e1) < TOL1:
        raise NotImplementedError('meridional arc (GPNARC) not needed for airport pairs')
    dlon = e2 - e1
    if dlon >= 0.0:
        if PI <= dlon < twopi:
            dlon = dlon - twopi
    else:
        ss = abs(dlon)
        if PI <= ss < twopi:
            dlon = dlon + twopi
    ss = abs(dlon)
    if ss > PI:
        ss = twopi - ss
    alimit = PI * (1.0 - F)
    if ss >= alimit:
        r1, r2 = abs(p1), abs(p2)
        if not ((r1 > TOL2 and r2 > TOL2) or (r1 < TOL1 and r2 > TOL2) or (r2 < TOL1 and r1 > TOL2)):
            raise NotImplementedError('near-antipodal equatorial case')
    # the arithmetic in the order the program's compiled GPNHRI does it
    f0 = 1.0 - F
    b = A * f0
    f2 = F * F; f3 = F * f2; f4 = F * f3
    g = 2.25 * F + 1.0
    c26 = f2 * 0.25 * (f2 + F + 1.0)
    c27 = 0.1875 * g * f3
    c28 = 0.25 * g * f3
    c19 = f3 * g * 0.03125
    c29 = 0.29296875 * f4
    c30 = 0.1953125 * f4
    c25 = 0.05859375 * f4
    c15 = f4 * 5.0
    dlon = e2 - e1
    ab = dlon
    kount = 0
    u1 = math.atan(math.sin(p1) * f0 / math.cos(p1))
    u2 = math.atan(math.sin(p2) * f0 / math.cos(p2))
    su1, cu1, su2, cu2 = math.sin(u1), math.cos(u1), math.sin(u2), math.cos(u2)
    cc = cu1 * cu2
    ss12 = su1 * su2
    two_ss = (su1 + su1) * su2
    while True:
        kount += 1
        slon, clon = math.sin(ab), math.cos(ab)
        v33 = cu2 * slon
        v32 = cu1 * su2 - su1 * cu2 * clon
        ssig = math.sqrt(v33 * v33 + v32 * v32)
        csig = cc * clon + ss12
        sig = math.atan2(ssig, csig)
        sinalf = slon * cc / ssig
        w = 1.0 - sinalf * sinalf
        q2 = ((0.0 - two_ss) / w if w > TOL0 else 0.0) + csig
        r2 = (ssig + ssig) * csig
        r3 = (3.0 - ssig * 4.0 * ssig) * ssig
        q4 = (q2 + q2) * q2 - 1.0
        q6 = (4.0 * q2 * q2 - 3.0) * q2
        sv = ((F - w * c26 + w * w * c27 - c30 * w * w * w) * sig
              + (w * c26 - w * w * c28 + w * w * w * c29) * ssig * q2
              + (w * w * c19 - w * w * w * c25) * r2 * q4
              + w * w * w * c15 / 768.0 * q6 * r3) * sinalf
        nxt = dlon + sv
        if 5e-14 > abs(dlon - ab + sv):
            ab = nxt
            break
        ab = nxt
        if kount > 7:
            break
    z = ESQ / (1.0 - ESQ) * w
    dist = b * (((r2 * q4 * ((0.005859375 - 0.0042724609375 * z) * z + -0.0078125)
                  + q6 * r3 * z * (5.0 * z / 6144.0 + -0.0006510416666666666)) * z
                 + q2 * ssig * (((0.01708984375 * z + -0.029296875) * z + 0.0625) * z + -0.25)) * z
                + sig * (z * (((0.01953125 - 0.01068115234375 * z) * z + -0.046875) * z + 0.25) + 1.0))
    if dlon > PI:
        dlon = dlon - 2.0 * PI
    if abs(dlon) > PI:
        dlon = dlon + 2.0 * PI
    az1 = PI / 2.0
    if dlon < 0.0:
        az1 = 3.0 * az1
    az2 = az1 + PI
    if az2 > 2.0 * PI:
        az2 = az2 - 2.0 * PI
    if not (abs(su1) < TOL0 and abs(su2) < TOL0):
        tana1 = slon * cu2 / (su2 * cu1 - clon * su1 * cu2)
        tana2 = slon * cu1 / (su1 * cu2 - clon * su2 * cu1)   # slon, clon of the last iterate, as the program
        sina1 = sinalf / cu1
        sina2 = -sinalf / cu2
        az1 = math.atan2(sina1, sina1 / tana1)
        az2 = PI - math.atan2(sina2, sina2 / tana2)
    if az1 < 0.0:
        az1 = az1 + 2.0 * PI
    if az2 < 0.0:
        az2 = az2 + 2.0 * PI
    return dist, az1, az2


def direct(lat1, lon1, faz, s):
    """FORWARD/DIRCT1: point at distance s (m) along azimuth faz (rad, clockwise from north) from (lat1, lon1) in
    degrees. Returns (lat, lon) in degrees (longitude not wrapped, as the program)."""
    r = 1.0 - F
    glat1 = lat1 / RAD
    glon1 = lon1 / RAD
    if not s > 0.0:
        s = 0.001
    tu = r * math.sin(glat1) / math.cos(glat1)
    sf, cf = math.sin(faz), math.cos(faz)
    baz = 0.0
    if cf != 0.0:
        baz = math.atan2(tu, cf) * 2.0
    cu = 1.0 / math.sqrt(tu * tu + 1.0)
    su = tu * cu
    sa = cu * sf
    c2a = -sa * sa + 1.0
    x = math.sqrt((1.0 / r / r - 1.0) * c2a + 1.0) + 1.0
    x = (x - 2.0) / x
    c = 1.0 - x
    c = (x * x / 4.0 + 1.0) / c
    d = (0.375 * x * x - 1.0) * x
    tu = s / r / A / c
    y = tu
    while True:
        sy, cy = math.sin(y), math.cos(y)
        cz = math.cos(baz + y)
        e = cz * cz * 2.0 - 1.0
        c = y
        x = e * cy
        y = e + e - 1.0
        y = (((sy * sy * 4.0 - 3.0) * y * cz * d / 6.0 + x) * d / 4.0 - cz) * sy * d + tu
        if not abs(y - c) > EPS:
            break
    baz = cu * cy * cf - su * sy
    c = r * math.sqrt(sa * sa + baz * baz)
    d = su * cy + cu * sy * cf
    glat2 = math.atan2(d, c)
    c = cu * cy - su * sy * cf
    x = math.atan2(sy * sf, c)
    c = ((-3.0 * c2a + 4.0) * F + 4.0) * c2a * F / 16.0
    d = ((e * cy * c + cz) * sy * c + y) * sa
    glon2 = glon1 + x - (1.0 - c) * d * F
    return glat2 * RAD, glon2 * RAD
