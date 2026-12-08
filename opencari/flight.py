"""Flight profiles (CARI BIG and DEG formats), airports, and per-minute dose integration.

Rules (thesis 6.6, user's guide, and the binary's long-form DEG output, finding F-FLIGHT):
* the route between consecutive waypoints is a WGS-84 geodesic flown at constant ground
  speed; a BIG flight is one geodesic from origin to destination airport flown at constant
  speed for the whole flight (climb + cruise segments + descent);
* altitude changes linearly in time (constant rate of climb/descent);
* the dose is evaluated once per minute at the middle of the minute (t = k - 0.5) and the
  rate / 60 is added for each minute;
* for a BIG profile, climb from the origin elevation to the first en-route altitude takes the
  stated climb minutes; a later en-route altitude starts as a step at the beginning of its
  segment (as the binary does); descent to the destination elevation takes the stated descent
  minutes. The binary's BIG mode samples climb and descent with its own quirks (F-BIG) and
  gives totals 0.2-1.8 % above its DEG equivalent; this engine follows the DEG behavior.
"""
from __future__ import annotations

import dataclasses
import datetime
import math
import pathlib
import re

import numpy as np

from . import geodesic
from .engine import Engine, Overrides


# ----------------------------------------------------------------------------------- airports
def _overpunch(field: str) -> tuple[str, bool]:
    """Zoned-decimal sign in the last character: '}' and 'J'..'R' mean negative."""
    last = field[-1]
    neg = False
    if last == '}':
        last = '0'; neg = True
    elif last == '{':
        last = '0'
    elif 'J' <= last <= 'R':
        last = str(ord(last) - ord('J') + 1); neg = True
    elif 'A' <= last <= 'I':
        last = str(ord(last) - ord('A') + 1)
    return field[:-1] + last, neg


@dataclasses.dataclass
class Airport:
    icao: str
    name: str
    city: str
    lat: float        # degrees, north positive
    lon: float        # degrees, east positive
    elev_ft: float


def parse_airport_line(line: str) -> Airport | None:
    if len(line) < 89:
        return None
    name = line[0:30].strip(); icao = line[30:36].strip(); city = line[36:66].strip()
    rest = line[66:].rstrip('\n')
    try:
        lat_f = rest[0:8]      # DDMMSSt + sign (0 = N, } = S)
        lon_f = rest[8:17]     # DDDMMSSt + sign (0 = W, } = E)
        ele_f = rest[17:23]    # fffff + sign/extra
        lat_d, lat_neg = _overpunch(lat_f)
        lon_d, lon_neg = _overpunch(lon_f)
        lat = int(lat_d[0:2]) + int(lat_d[2:4]) / 60 + int(lat_d[4:7]) / 10 / 3600
        lon = int(lon_d[0:3]) + int(lon_d[3:5]) / 60 + int(lon_d[5:8]) / 10 / 3600
        if lat_neg:
            lat = -lat
        if not lon_neg:          # '0' = West in CARI's convention
            lon = -lon
        ele_s, ele_neg = _overpunch(ele_f)
        elev = float(ele_s[:5]) if ele_s[:5].strip() else 0.0
        if ele_neg:
            elev = -elev
    except (ValueError, IndexError):
        return None
    return Airport(icao, name, city, lat, lon, elev)


class Airports:
    def __init__(self, data_dir):
        d = pathlib.Path(data_dir) / 'AIRPORTS'
        self.by_code: dict[str, Airport] = {}
        for fn in ('NEWPORTS.DAT', 'AIRPORTS.DAT'):      # user additions take precedence
            p = d / fn
            if not p.exists():
                continue
            for line in p.read_text(encoding='latin-1').splitlines():
                ap = parse_airport_line(line)
                if ap and ap.icao and ap.icao not in self.by_code:
                    self.by_code[ap.icao] = ap

    def __getitem__(self, code: str) -> Airport:
        return self.by_code[code.strip().upper()]


# ----------------------------------------------------------------------------------- profiles
@dataclasses.dataclass
class Waypoint:
    lat: float
    lon: float
    alt_ft: float
    t_min: float


@dataclasses.dataclass
class Profile:
    name: str
    year: int
    month: int
    day: int = 0
    hour: int = 0                 # CARI hour code (0 = average, 1..24 = UT hour + 1)
    waypoints: list[Waypoint] = dataclasses.field(default_factory=list)
    origin: str = ''
    destination: str = ''
    big: tuple | None = None      # (climb_min, [(alt_ft, minutes), ...], descent_min, origin Airport, dest Airport)

    @property
    def minutes(self) -> int:
        return int(round(self.waypoints[-1].t_min))


def parse_date(text: str) -> tuple[int, int, int, int]:
    """CARI flight dates: MM/YYYY, YYYY/MM, YYYY/MM/DD, optionally ', HHMM'. Returns y, m, d, hour code."""
    text = text.strip()
    hour = 0
    if ',' in text:
        text, hhmm = [x.strip() for x in text.split(',', 1)]
        if hhmm:
            hhmm = hhmm.replace(':', '')
            # "HHMM" -> CARI hour code UT+1; a bare "0" means the daily average (as the binary does)
            hour = 0 if int(hhmm) == 0 else int(hhmm) // 100 + 1      # "0000" also means the daily average
    p = text.split('/')
    if len(p) == 2 and len(p[0]) == 4:
        return int(p[0]), int(p[1]), 0, hour
    if len(p) == 2:
        return int(p[1]), int(p[0]), 0, hour
    if len(p) == 3:
        return int(p[0]), int(p[1]), int(p[2]), hour
    raise ValueError(f'bad date {text!r}')


def parse_big(text: str, airports: Airports) -> list[Profile]:
    """Parse a CARI BIG file (several flights separated by dashed lines)."""
    lines = [l.rstrip() for l in text.splitlines()]
    blocks, cur = [], []
    for l in lines:
        if l.strip().startswith('---'):
            if cur:
                blocks.append(cur); cur = []
        elif l.strip():
            cur.append(l)
    if cur:
        blocks.append(cur)
    out = []
    for b in blocks:
        name = b[0].strip()
        y, m, d, hour = parse_date(b[1])
        o, dst = airports[b[2]], airports[b[3]]
        n = int(b[4].split()[0]); climb = float(b[5].split()[0])
        segs = []
        for k in range(n):
            p = b[6 + k].split(); segs.append((float(p[0]), float(p[1])))
        descent = float(b[6 + n].split()[0])
        fixed = [Waypoint(o.lat, o.lon, o.elev_ft, 0.0)]
        t = climb
        fixed.append(Waypoint(float('nan'), float('nan'), segs[0][0], t))     # top of climb
        t += segs[0][1]
        fixed.append(Waypoint(float('nan'), float('nan'), segs[0][0], t))     # end of first level
        for alt, minutes in segs[1:]:
            fixed.append(Waypoint(float('nan'), float('nan'), alt, t))        # step at segment start
            t += minutes
            fixed.append(Waypoint(float('nan'), float('nan'), alt, t))
        fixed.append(Waypoint(dst.lat, dst.lon, dst.elev_ft, t + descent))
        # positions along one geodesic at constant speed
        s, az1, _ = geodesic.inverse(o.lat, o.lon, dst.lat, dst.lon)
        total = fixed[-1].t_min
        for w in fixed[1:-1]:
            la, lo = geodesic.direct(o.lat, o.lon, az1, s * w.t_min / total)
            w.lat, w.lon = la, lo
        out.append(Profile(name, y, m, d, hour, fixed, b[2].strip(), b[3].strip(), (climb, segs, descent, o, dst)))
    return out


def parse_deg(text: str) -> Profile:
    lines = [l for l in text.splitlines() if l.strip()]
    first = lines[0]
    m = re.match(r'^\s*([\d/]+(?:\s*,\s*\d{1,4})?)\s*,\s*(.*)$', first)
    if not m:
        raise ValueError('bad DEG header')
    datepart, name = m.group(1), m.group(2).strip()
    y, mo, d, hour = parse_date(datepart)
    wps = []
    for l in lines[2:]:
        p = [x.strip() for x in l.split(',')]
        if len(p) < 8:
            continue
        lat = int(p[0]) + float(p[1]) / 60; lat = -lat if p[2].upper().startswith('S') else lat
        lon = int(p[3]) + float(p[4]) / 60; lon = -lon if p[5].upper().startswith('W') else lon
        wps.append(Waypoint(lat, lon, float(p[6]), float(p[7])))
    return Profile(name, y, mo, d, hour, wps)


# -------------------------------------------------------------------------------- integration
@dataclasses.dataclass
class FlightResult:
    dose: float                    # integrated over the flight, in the quantity's unit x h
    unit: str
    quantity: str
    steps: list                    # per-minute (t, lat, lon, depth, rate, cumulative)
    profile: Profile
    potential_source: str = 'faa-table'
    dose_range: tuple | None = None        # (low, high) for reconstructed solar modulation (1951-1957)
    warnings: tuple = ()                   # the distinct engine warnings met along the flight
    kp_source: str = 'not-used'            # the least settled Kp source met along the flight (see SOURCE_RANK)
    forbush_source: str = 'not-used'       # same for the Forbush factor
    provisional_minutes: int = 0           # minutes computed on a feed value its source may still revise
    cutoff_source: str = 'faa-grid'        # 'faa-grid' | 'open-computed' | 'open-forecast': the latest met along the flight

    @property
    def provisional(self) -> bool:
        """True when any minute used GFZ's nowcast Kp or a provisional Forbush hour; the dose may change
        slightly once the definitive values are published (about a month later). Recompute then."""
        return self.provisional_minutes > 0


SOURCE_RANK = {'not-used': 0, 'faa-file': 1, 'feed': 2, 'feed-open': 2, 'override': 2, 'none': 3, 'feed-provisional': 4,
               'feed-open-provisional': 4, 'feed-nowcast': 4}
CUT_RANK = {'faa-grid': 0, 'override': 0, 'open-computed': 1, 'open-forecast': 2}


def _later_cut(a: str, b: str) -> str:
    return b if CUT_RANK.get(b, 0) > CUT_RANK.get(a, 0) else a


def _worst(a: str, b: str) -> str:
    return b if SOURCE_RANK.get(b, 3) > SOURCE_RANK.get(a, 3) else a


def _is_provisional(r) -> bool:
    return r.kp_source == 'feed-nowcast' or r.forbush_source in ('feed-provisional', 'feed-open-provisional')


def _when(y, mo, d, h0, t_min):
    """Date and CARI hour code at flight minute t for a flight starting at hour code h0."""
    if h0 > 0 and d > 0:
        when = datetime.datetime(y, mo, d, h0 - 1) + datetime.timedelta(minutes=int(t_min // 60) * 60)
        return when.year, when.month, when.day, when.hour + 1
    return y, mo, d, h0


def sample_profile(prof: Profile, stride: int = 1, year=None, month=None, day=None, hour=None):
    """Yield (t_min, lat, lon, alt_ft, (year, month, day, hour_code)) at the middle of every `stride`-minute
    step along the profile: WGS-84 geodesics at constant ground speed per leg, altitude linear in
    time, the clock advancing across days for timed flights."""
    y = prof.year if year is None else year
    mo = prof.month if month is None else month
    d = prof.day if day is None else day
    h0 = prof.hour if hour is None else hour
    wps = prof.waypoints
    n = int(round(wps[-1].t_min))
    legs = []
    for a, b in zip(wps[:-1], wps[1:]):
        s, az1, _ = geodesic.inverse(a.lat, a.lon, b.lat, b.lon) if (a.lat, a.lon) != (b.lat, b.lon) else (0.0, 0.0, 0.0)
        legs.append((a, b, s, az1))
    for k in range(0, n, stride):
        t = k + 0.5 * min(stride, n - k)
        leg = None
        for a, b, s, az1 in legs:
            if a.t_min <= t <= b.t_min and b.t_min > a.t_min:
                leg = (a, b, s, az1); break
        if leg is None:
            leg = legs[-1]
        a, b, s, az1 = leg
        f = (t - a.t_min) / (b.t_min - a.t_min)
        if s > 0:
            lat, lon = geodesic.direct(a.lat, a.lon, az1, s * f)
        else:
            lat, lon = a.lat, a.lon
        alt = a.alt_ft + f * (b.alt_ft - a.alt_ft)
        yield t, lat, lon, alt, _when(y, mo, d, h0, t)


def integrate_profile(eng: Engine, prof: Profile, quantity='E103', particle=0,
                      overrides: Overrides | None = None, year=None, month=None, day=None, hour=None) -> FlightResult:
    """Per-minute integration of a profile: mid-minute sampling along WGS-84 geodesics at constant
    ground speed, altitude linear in time (the binary's DEG behavior; its BIG mode samples the
    climb and descent differently and gives totals 0.2-1.8 % higher than its own DEG equivalent,
    finding F-BIG). Date overrides replace the profile's date."""
    steps = []
    cum = 0.0
    lo = hi = 0.0
    unit = quantity_label = None
    src = 'faa-table'
    warns: dict = {}
    no_fb: dict = {}; no_kp: dict = {}; n_min = 0
    kp_src = fb_src = 'not-used'; prov = 0; cut_src = 'faa-grid'
    for t, lat, lon, alt, (yy, mm, dd, hour_code) in sample_profile(prof, 1, year, month, day, hour):
        r = eng.dose_rate(lat, lon, alt_ft=alt, year=yy, month=mm, day=dd, hour=hour_code,
                          quantity=quantity, particle=particle, overrides=overrides)
        cum += r.value / 60.0
        n_min += 1
        kp_src = _worst(kp_src, r.kp_source); fb_src = _worst(fb_src, r.forbush_source); prov += _is_provisional(r)
        cut_src = _later_cut(cut_src, r.cutoff_source)
        if r.value_range is not None:
            lo += r.value_range[0] / 60.0; hi += r.value_range[1] / 60.0; src = r.potential_source
        else:
            lo += r.value / 60.0; hi += r.value / 60.0
        when = f'{yy:04d}-{mm:02d}-{dd:02d} {hour_code - 1:02d} UT' if hour_code > 0 else f'{yy:04d}-{mm:02d}-{dd:02d}'
        for w in r.warnings:
            if w.startswith('no Forbush'):
                no_fb[when] = no_fb.get(when, 0) + 1
            elif w.startswith('no Kp index'):
                no_kp[when] = no_kp.get(when, 0) + 1
            else:
                warns[w] = True
        steps.append((t, lat, lon, r.depth, r.value, cum))
        unit, quantity_label = r.unit, r.quantity
    if no_fb:
        warns[f'no Forbush (neutron-monitor) data for {sum(no_fb.values())} of {n_min} minutes (factor 1): ' + ', '.join(sorted(no_fb))] = True
    if no_kp:
        warns[f'no Kp index for {sum(no_kp.values())} of {n_min} minutes (no storm correction): ' + ', '.join(sorted(no_kp))] = True
    return FlightResult(cum, unit.replace('/hr', '').replace('/sec', '/sec*h'), quantity_label, steps, prof,
                        src, (lo, hi) if src != 'faa-table' else None, tuple(warns), kp_src, fb_src, prov, cut_src)


def integrate_big_compat(eng: Engine, prof: Profile, quantity='E103', particle=0,
                         overrides: Overrides | None = None) -> FlightResult:
    """Opt-in reproduction of the FAA program's own BIG-mode sampling (findings F-BIG, identified
    4 Dec 2026 from its DIAGNOSE point list): ground speed v = S / (climb/2 + cruise + descent/2);
    climb points at every minute k = 0..climb at distance k v/2 with altitude linear from the
    origin elevation to the first level; cruise points one per minute at climb_end + (k + 1.5) v;
    the last cruise point repeated once; descent points at every minute at v/2 from there with
    altitude linear down to the destination elevation (the last one lands v/2 beyond the
    destination); every point weighs one minute except the climb's last point, which the program
    drops as the duplicate of the first cruise minute. Reproduces the program's BIG totals to 0.1 %
    where integrate_profile (the DEG-style per-minute integration) is 0.2-1.8 % away. Use it only to
    match the program; integrate_profile is the better integration."""
    if prof.big is None:
        raise ValueError('integrate_big_compat needs a profile from parse_big')
    climb, segs, descent, o, dst = prof.big
    y, mo, d, h0 = prof.year, prof.month, prof.day, prof.hour
    S, az1, _ = geodesic.inverse(o.lat, o.lon, dst.lat, dst.lon)
    cruise = sum(m for _, m in segs)
    v = S / (0.5 * climb + cruise + 0.5 * descent)
    pts = []                                    # (t_min for the clock, distance, alt_ft, weight)
    nc = int(round(climb))
    for k in range(nc + 1):
        pts.append((k, k * v / 2, o.elev_ft + (segs[0][0] - o.elev_ft) * k / nc, 0.0 if k == nc else 1.0))
    t = nc
    dist = nc * v / 2
    for alt, minutes in segs:
        for k in range(int(round(minutes))):
            t += 1
            pts.append((t, dist + (k + 1.5) * v if alt == segs[0][0] and k == 0 and len(pts) == nc + 1 else pts[-1][1] + v,
                        alt, 1.0))
        dist = pts[-1][1]
    pts.append((t, dist, segs[-1][0], 1.0))      # the last cruise point repeated
    nd = int(round(descent))
    for k in range(1, nd + 1):
        t += 1
        pts.append((t, dist + k * v / 2, segs[-1][0] + (dst.elev_ft - segs[-1][0]) * k / nd, 1.0))
    steps = []
    cum = 0.0
    unit = quantity_label = None
    kp_src = fb_src = 'not-used'; prov = 0; cut_src = 'faa-grid'
    for t_min, s, alt, w in pts:
        lat, lon = geodesic.direct(o.lat, o.lon, az1, s) if s > 0 else (o.lat, o.lon)
        yy, mm, dd, hour_code = _when(y, mo, d, h0, t_min)
        r = eng.dose_rate(lat, lon, alt_ft=alt, year=yy, month=mm, day=dd, hour=hour_code,
                          quantity=quantity, particle=particle, overrides=overrides)
        cum += w * r.value / 60.0
        if w > 0:
            kp_src = _worst(kp_src, r.kp_source); fb_src = _worst(fb_src, r.forbush_source); prov += _is_provisional(r)
            cut_src = _later_cut(cut_src, r.cutoff_source)
        steps.append((t_min, lat, lon, r.depth, r.value, cum))
        unit, quantity_label = r.unit, r.quantity
    return FlightResult(cum, unit.replace('/hr', '').replace('/sec', '/sec*h'), quantity_label, steps, prof,
                        kp_source=kp_src, forbush_source=fb_src, provisional_minutes=prov, cutoff_source=cut_src)
