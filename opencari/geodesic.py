"""Geodesics on the WGS-84 ellipsoid (Vincenty's inverse and direct formulas).

CARI uses the NOAA programs FORWARD and INVERSE (Vincenty, 1975) for great-circle routes
(thesis 6.6; Copeland 2017). Positions along a route are evaluated by the direct formula
from the origin at a fraction of the total geodesic distance.
"""
from __future__ import annotations

import math

A = 6378137.0
F = 1 / 298.257223563
B = A * (1 - F)


def inverse(lat1, lon1, lat2, lon2):
    """Return (distance_m, initial azimuth deg, final azimuth deg) between two points (degrees)."""
    phi1, phi2 = math.radians(lat1), math.radians(lat2)
    L = math.radians(lon2 - lon1)
    U1 = math.atan((1 - F) * math.tan(phi1)); U2 = math.atan((1 - F) * math.tan(phi2))
    sU1, cU1, sU2, cU2 = math.sin(U1), math.cos(U1), math.sin(U2), math.cos(U2)
    lam = L
    for _ in range(200):
        sl, cl = math.sin(lam), math.cos(lam)
        ss = math.sqrt((cU2 * sl) ** 2 + (cU1 * sU2 - sU1 * cU2 * cl) ** 2)
        if ss == 0:
            return 0.0, 0.0, 0.0
        cs = sU1 * sU2 + cU1 * cU2 * cl
        sig = math.atan2(ss, cs)
        sa = cU1 * cU2 * sl / ss
        c2a = 1 - sa * sa
        c2sm = cs - 2 * sU1 * sU2 / c2a if c2a != 0 else 0.0
        C = F / 16 * c2a * (4 + F * (4 - 3 * c2a))
        lam_new = L + (1 - C) * F * sa * (sig + C * ss * (c2sm + C * cs * (-1 + 2 * c2sm * c2sm)))
        if abs(lam_new - lam) < 1e-12:
            lam = lam_new
            break
        lam = lam_new
    u2 = c2a * (A * A - B * B) / (B * B)
    k1 = (math.sqrt(1 + u2) - 1) / (math.sqrt(1 + u2) + 1)
    Acoef = (1 + 0.25 * k1 * k1) / (1 - k1)
    Bcoef = k1 * (1 - 3 / 8 * k1 * k1)
    dsig = Bcoef * ss * (c2sm + Bcoef / 4 * (cs * (-1 + 2 * c2sm * c2sm) - Bcoef / 6 * c2sm * (-3 + 4 * ss * ss) * (-3 + 4 * c2sm * c2sm)))
    s = B * Acoef * (sig - dsig)
    a1 = math.degrees(math.atan2(cU2 * math.sin(lam), cU1 * sU2 - sU1 * cU2 * math.cos(lam)))
    a2 = math.degrees(math.atan2(cU1 * math.sin(lam), -sU1 * cU2 + cU1 * sU2 * math.cos(lam)))
    return s, a1 % 360.0, a2 % 360.0


def direct(lat1, lon1, az1, s):
    """Point at distance s (m) and initial azimuth az1 (deg) from (lat1, lon1). Returns (lat, lon)."""
    phi1 = math.radians(lat1); alpha1 = math.radians(az1)
    sa1, ca1 = math.sin(alpha1), math.cos(alpha1)
    tU1 = (1 - F) * math.tan(phi1); cU1 = 1 / math.sqrt(1 + tU1 * tU1); sU1 = tU1 * cU1
    sig1 = math.atan2(tU1, ca1)
    sa = cU1 * sa1; c2a = 1 - sa * sa
    u2 = c2a * (A * A - B * B) / (B * B)
    k1 = (math.sqrt(1 + u2) - 1) / (math.sqrt(1 + u2) + 1)
    Acoef = (1 + 0.25 * k1 * k1) / (1 - k1)
    Bcoef = k1 * (1 - 3 / 8 * k1 * k1)
    sig = s / (B * Acoef)
    for _ in range(200):
        c2sm = math.cos(2 * sig1 + sig)
        ss, cs = math.sin(sig), math.cos(sig)
        dsig = Bcoef * ss * (c2sm + Bcoef / 4 * (cs * (-1 + 2 * c2sm * c2sm) - Bcoef / 6 * c2sm * (-3 + 4 * ss * ss) * (-3 + 4 * c2sm * c2sm)))
        sig_new = s / (B * Acoef) + dsig
        if abs(sig_new - sig) < 1e-12:
            sig = sig_new
            break
        sig = sig_new
    ss, cs = math.sin(sig), math.cos(sig)
    c2sm = math.cos(2 * sig1 + sig)
    tmp = sU1 * ss - cU1 * cs * ca1
    phi2 = math.atan2(sU1 * cs + cU1 * ss * ca1, (1 - F) * math.sqrt(sa * sa + tmp * tmp))
    lam = math.atan2(ss * sa1, cU1 * cs - sU1 * ss * ca1)
    C = F / 16 * c2a * (4 + F * (4 - 3 * c2a))
    L = lam - (1 - C) * F * sa * (sig + C * ss * (c2sm + C * cs * (-1 + 2 * c2sm * c2sm)))
    lon2 = lon1 + math.degrees(L)
    lon2 = (lon2 + 180.0) % 360.0 - 180.0
    return math.degrees(phi2), lon2
