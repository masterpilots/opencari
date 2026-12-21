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
import datetime as dt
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
    lat_prog: float | None = None   # the FAA program's own reading: whole seconds (tenths dropped), float32 terms
    lon_prog: float | None = None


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
        if lon_f[-1] == '{':          # '{' marks East too (French airports); the FAA program reads it so
            lon_neg = True
        lat = int(lat_d[0:2]) + int(lat_d[2:4]) / 60 + int(lat_d[4:7]) / 10 / 3600
        lon = int(lon_d[0:3]) + int(lon_d[3:5]) / 60 + int(lon_d[5:8]) / 10 / 3600
        f32 = lambda v: float(np.float32(v))
        lat_p = int(lat_d[0:2]) + f32(int(lat_d[2:4]) / 60) + f32(int(lat_d[4:6]) / 3600)
        lon_p = int(lon_d[0:3]) + f32(int(lon_d[3:5]) / 60) + f32(int(lon_d[5:7]) / 3600)
        if lat_neg:
            lat, lat_p = -lat, -lat_p
        if not lon_neg:          # '0' = West in CARI's convention
            lon, lon_p = -lon, -lon_p
        ele_s, ele_neg = _overpunch(ele_f)
        e6 = ele_s[:6].strip()         # feet and tenths ("000197" = 19.7 ft), as the program reads it
        if '-' in e6:                  # a few entries write a minus inside the field ("00-110" = -11 ft)
            elev = -float(e6.replace('-', '') or 0) / 10
        else:
            elev = float(e6) / 10 if e6 else 0.0
        if ele_neg:
            elev = -elev
    except (ValueError, IndexError):
        return None
    return Airport(icao, name, city, lat, lon, elev, lat_p, lon_p)


class Airports:
    """The FAA airport files. By default, entries with a wrong sign or digit in a coordinate are corrected
    (airport_corrections.py) and each correction used is recorded in `corrected`; faa_raw=True keeps the file as
    the FAA program reads it."""
    def __init__(self, data_dir, faa_raw: bool = False):
        d = pathlib.Path(data_dir) / 'AIRPORTS'
        self.by_code: dict[str, Airport] = {}
        self.faa_raw = faa_raw
        self.corrected: dict[str, tuple] = {}
        if faa_raw:
            # as the FAA program: at start it rebuilds PORT.NDX as AIRPORTS.DAT and NEWPORTS.DAT sorted line by line,
            # and takes the first record with the code (this decides which of two records with one code it uses)
            lines = []
            for fn in ('AIRPORTS.DAT', 'NEWPORTS.DAT'):
                p = d / fn
                if p.exists():
                    lines += [l.rstrip() for l in p.read_text(encoding='latin-1').splitlines()
                              if l.strip() and not l.startswith('END OF FILE')]
            for line in sorted(lines):
                ap = parse_airport_line(line)
                if ap and ap.icao and ap.icao not in self.by_code:
                    self.by_code[ap.icao] = ap
            return
        for fn in ('NEWPORTS.DAT', 'AIRPORTS.DAT'):      # user additions take precedence
            p = d / fn
            if not p.exists():
                continue
            for line in p.read_text(encoding='latin-1').splitlines():
                ap = parse_airport_line(line)
                if ap and ap.icao and ap.icao not in self.by_code:
                    self.by_code[ap.icao] = ap

    def __getitem__(self, code: str) -> Airport:
        ap = self.by_code[code.strip().upper()]
        if not self.faa_raw:
            from .airport_corrections import CORRECTIONS
            fix = CORRECTIONS.get(ap.icao)
            if fix:
                self.corrected[ap.icao] = fix
                return dataclasses.replace(ap, lat=fix[0], lon=fix[1])
        return ap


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
    start_minute: int = 0         # minutes past the hour of the stated start time (BIG "HHMM"), for the program's clock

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
        mm = re.search(r',\s*(\d{1,2}):?(\d{2})\s*$', b[1])
        start_minute = int(mm.group(2)) if (mm and hour > 0) else 0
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
        out.append(Profile(name, y, m, d, hour, fixed, b[2].strip(), b[3].strip(), (climb, segs, descent, o, dst),
                           start_minute))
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
    kp_quality: str | None = None          # weakest Kp series met along the dated hours: nowcast < estimated < definitive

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


KPQ_RANK = {None: 0, 'definitive': 1, 'estimated': 2, 'nowcast': 3}


def _weaker_kpq(a, b):
    """The weaker of two Kp-series labels (nowcast, then estimated, then definitive); None when no Kp was used."""
    return a if KPQ_RANK.get(a, 0) >= KPQ_RANK.get(b, 0) else b


def _is_provisional(r) -> bool:
    return r.kp_source == 'feed-nowcast' or r.forbush_source in ('feed-provisional', 'feed-open-provisional')


def _when(y, mo, d, h0, t_min):
    """Date and CARI hour code at flight minute t for a flight starting at hour code h0."""
    if h0 > 0 and d > 0:
        when = datetime.datetime(y, mo, d, h0 - 1) + datetime.timedelta(minutes=int(t_min // 60) * 60)
        return when.year, when.month, when.day, when.hour + 1
    return y, mo, d, h0


def _track_time(t) -> dt.datetime:
    if isinstance(t, dt.datetime):
        return t if t.tzinfo else t.replace(tzinfo=dt.timezone.utc)
    if isinstance(t, (int, float)):
        return dt.datetime.fromtimestamp(float(t), dt.timezone.utc)
    s = str(t).strip().replace('Z', '+00:00')
    x = dt.datetime.fromisoformat(s)
    return x if x.tzinfo else x.replace(tzinfo=dt.timezone.utc)


def profile_from_track(points, name: str = '', origin: str = '', destination: str = '',
                       min_spacing_s: float = 30.0, max_gap_min: float = 30.0) -> tuple['Profile', list[str]]:
    """A flown track (from ADS-B or FAA surveillance data) as a Profile, instead of a planned route.

    points: iterable of (time, lat, lon, alt_ft), time a datetime, an ISO 8601 string (UTC if no zone) or epoch
    seconds. Points are sorted by time; repeated times are dropped, and points closer than min_spacing_s to the last
    kept one are skipped (the last point is always kept). Between points the engine flies the geodesic at constant
    speed with altitude linear in time, as for any profile. Negative altitudes (below sea level at some airports) are
    kept as 0. Returns (profile, notes); a note reports gaps longer than max_gap_min, which are filled by that
    interpolation. The profile is dated by the first point's UT date and hour (CARI hour code = UT hour + 1).
    """
    rows = sorted(((_track_time(t), float(la), float(lo), max(0.0, float(al))) for t, la, lo, al in points), key=lambda r: r[0])
    if len(rows) < 2:
        raise ValueError('a track needs at least two points')
    kept = [rows[0]]
    for r in rows[1:-1]:
        if (r[0] - kept[-1][0]).total_seconds() >= min_spacing_s:
            kept.append(r)
    if rows[-1][0] > kept[-1][0]:
        kept.append(rows[-1])
    if len(kept) < 2:
        raise ValueError('the track\'s points all have the same time')
    for r in kept:
        if not -90.0 <= r[1] <= 90.0:
            raise ValueError(f'latitude out of range in the track: {r[1]}')
    t0 = kept[0][0]
    wps = [Waypoint(r[1], r[2], r[3], (r[0] - t0).total_seconds() / 60.0) for r in kept]
    notes = []
    gaps = [(a.t_min, b.t_min) for a, b in zip(wps, wps[1:]) if b.t_min - a.t_min > max_gap_min]
    if gaps:
        notes.append(f'{len(gaps)} gap(s) longer than {max_gap_min:g} min in the track, filled by interpolation '
                     f'(longest {max(b - a for a, b in gaps):.0f} min)')
    prof = Profile(name=name, year=t0.year, month=t0.month, day=t0.day, hour=t0.hour + 1, waypoints=wps,
                   origin=origin, destination=destination)
    return prof, notes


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
    kp_src = fb_src = 'not-used'; prov = 0; cut_src = 'faa-grid'; kpq = None
    for t, lat, lon, alt, (yy, mm, dd, hour_code) in sample_profile(prof, 1, year, month, day, hour):
        r = eng.dose_rate(lat, lon, alt_ft=alt, year=yy, month=mm, day=dd, hour=hour_code,
                          quantity=quantity, particle=particle, overrides=overrides)
        cum += r.value / 60.0
        n_min += 1
        kp_src = _worst(kp_src, r.kp_source); fb_src = _worst(fb_src, r.forbush_source); prov += _is_provisional(r)
        kpq = _weaker_kpq(kpq, getattr(r, 'kp_quality', None))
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
                        src, (lo, hi) if src != 'faa-table' else None, tuple(warns), kp_src, fb_src, prov, cut_src, kpq)


def integrate_big_compat(eng: Engine, prof: Profile, quantity='E103', particle=0,
                         overrides: Overrides | None = None) -> FlightResult:
    """Opt-in reproduction of the FAA program's own BIG-mode sampling (findings F-BIG, from its DIAGNOSE point list,
    4 Dec 2026; weights and airport reading from the program's own accumulation, captured 20 Dec 2026): ground speed
    v = S / (climb/2 + cruise + descent/2); climb points at every minute k = 0..climb at distance k v/2 with altitude
    linear from the origin elevation to the first level; cruise points one per minute at climb_end + (k + 1.5) v; the
    last cruise point repeated once; descent points at every minute at v/2 from there with altitude linear down to the
    destination elevation (the last one lands v/2 beyond the destination). Weights in minutes, as the program sums
    them: 1/2 for the first and last climb points, 1 for the others and for every cruise minute, 1/2 for the repeated
    cruise point and (n-1)/n for each of the n descent points. Airports are placed where the program reads them (whole
    seconds of arc). Reproduces the program's BIG totals to its printed digits; integrate_profile (the DEG-style
    per-minute integration) is the better integration, and this is only for matching the program."""
    if prof.big is None:
        raise ValueError('integrate_big_compat needs a profile from parse_big')
    climb, segs, descent, o, dst = prof.big
    y, mo, d, h0 = prof.year, prof.month, prof.day, prof.hour
    olat, olon = (o.lat_prog, o.lon_prog) if o.lat_prog is not None else (o.lat, o.lon)
    dlat, dlon = (dst.lat_prog, dst.lon_prog) if dst.lat_prog is not None else (dst.lat, dst.lon)
    # the program's geodesics (NGS GPNHRI and FORWARD on GRS 80) and its arithmetic: speed in nautical miles per minute
    # (distance times the float32 1/1852), every point placed from the origin at 1852 m per nautical mile
    from . import ngsgeo
    S, az1, _ = ngsgeo.inverse(olat, olon, dlat, dlon)
    nc, nd = int(round(climb)), int(round(descent))
    cruise = int(round(sum(m for _, m in segs)))
    v = S * 0.0005399567889980972 / (float(cruise) + float(nc + nd) * 0.5)
    pts = []                                    # (t_min for the clock, distance nm, alt_ft, weight)
    half = 0.5 * v
    lvl0 = float(int(segs[0][0]))
    dz = (lvl0 - o.elev_ft) / nc
    for k in range(nc + 1):
        pts.append((k, half * float(k), o.elev_ft + float(k) * dz, 0.5 if k in (0, nc) else 1.0))
    c_end = half * float(nc)
    alts = [float(int(a)) for a, m in segs for _ in range(int(round(m)))]
    t = nc
    for j in range(2, cruise + 2):
        t += 1
        pts.append((t, (float(j) - 0.5) * v + c_end, alts[j - 2], 1.0))
    last = pts[-1][1]
    pts.append((t, last, alts[-1], 0.5))         # the last cruise point repeated
    dz = (alts[-1] - dst.elev_ft) / nd
    for k in range(1, nd + 1):
        t += 1
        pts.append((t, half * float(k) + last, alts[-1] - float(k) * dz, (nd - 1.0) / nd))
    steps = []
    cum = 0.0
    unit = quantity_label = None
    kp_src = fb_src = 'not-used'; prov = 0; cut_src = 'faa-grid'; kpq = None
    clock_w = 0.0                               # the program's clock: whole minutes of the weights summed so far
    for t_min, s, alt, w in pts:
        if s > 0:
            lat, lon = ngsgeo.direct(olat, olon, az1, 1852.0 * s)
            if -180.0 > lon:
                lon += 360.0
        else:
            lat, lon = olat, olon
        if h0 > 0 and d > 0:
            when = (datetime.datetime(y, mo, d, h0 - 1)
                    + datetime.timedelta(minutes=prof.start_minute + int(0.10000000149011612 + clock_w)))
            yy, mm, dd, hour_code = when.year, when.month, when.day, when.hour + 1
        else:
            yy, mm, dd, hour_code = _when(y, mo, d, h0, t_min)
        clock_w += w
        r = eng.dose_rate(lat, lon, alt_ft=alt, year=yy, month=mm, day=dd, hour=hour_code,
                          quantity=quantity, particle=particle, overrides=overrides)
        cum += w * r.value / 60.0
        if w > 0:
            kp_src = _worst(kp_src, r.kp_source); fb_src = _worst(fb_src, r.forbush_source); prov += _is_provisional(r)
            kpq = _weaker_kpq(kpq, getattr(r, 'kp_quality', None))
            cut_src = _later_cut(cut_src, r.cutoff_source)
        steps.append((t_min, lat, lon, r.depth, r.value, cum))
        unit, quantity_label = r.unit, r.quantity
    return FlightResult(cum, unit.replace('/hr', '').replace('/sec', '/sec*h'), quantity_label, steps, prof,
                        kp_source=kp_src, forbush_source=fb_src, provisional_minutes=prov, cutoff_source=cut_src,
                        kp_quality=kpq)
