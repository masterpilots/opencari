"""CARI-format input and output files: LOC (locations), ANS (results), BIG/DEG summaries."""
from __future__ import annotations

import dataclasses
import math
import re

from .engine import Engine, Overrides, Result
from . import flight as fl

_LOC_RE = re.compile(r'^\s*([NS])\s*,\s*([\d.]+)\s*,\s*([EW])\s*,\s*([\d.]+)\s*,\s*([GFK])\s*,\s*([-\d.]+)\s*,\s*'
                     r'(\d{4})/(\d{2})/(\d{2})\s*,\s*H(\d+)\s*,\s*D(\d)\s*,\s*P(\d+)\s*,\s*C(\d)\s*,\s*S(\d)', re.I)
_APT_RE = re.compile(r'^\s*A\s*,\s*(\S+)\s*,\s*([GFK])\s*,\s*([-\d.]+)\s*,\s*(\d{4})/(\d{2})/(\d{2})\s*,\s*H(\d+)\s*,\s*'
                     r'D(\d)\s*,\s*P(\d+)\s*,\s*C(\d)\s*,\s*S(\d)', re.I)


@dataclasses.dataclass
class LocRequest:
    lat: float
    lon: float
    unit: str          # G, F or K
    alt: float
    year: int
    month: int
    day: int
    hour: int
    kind: int          # D code 1..8
    particle: int      # P code 0..37
    gcr: int
    superposition: int
    comment: str = ''
    airport: str = ''


def parse_loc(text: str, airports: fl.Airports | None = None) -> list[LocRequest | str]:
    """Return requests and comment strings (comments are kept so the ANS mirrors the LOC)."""
    out: list[LocRequest | str] = []
    active = False
    for line in text.splitlines():
        s = line.strip()
        if not active:
            if s.upper().startswith('START-'):
                active = True
            continue
        if s.upper().startswith('STOP-'):
            break
        if not s or s.upper().startswith('C'):
            out.append(line.rstrip())
            continue
        m = _LOC_RE.match(s)
        if m:
            lat = float(m.group(2)) * (1 if m.group(1).upper() == 'N' else -1)
            lon = float(m.group(4)) * (1 if m.group(3).upper() == 'E' else -1)
            out.append(LocRequest(lat, lon, m.group(5).upper(), float(m.group(6)), int(m.group(7)), int(m.group(8)),
                                  int(m.group(9)), int(m.group(10)), int(m.group(11)), int(m.group(12)),
                                  int(m.group(13)), int(m.group(14))))
            continue
        m = _APT_RE.match(s)
        if m and airports is not None:
            ap = airports[m.group(1)]
            out.append(LocRequest(ap.lat, ap.lon, m.group(2).upper(), float(m.group(3)), int(m.group(4)), int(m.group(5)),
                                  int(m.group(6)), int(m.group(7)), int(m.group(8)), int(m.group(9)), int(m.group(10)),
                                  int(m.group(11)), airport=m.group(1)))
            continue
        out.append(line.rstrip())
    return out


KIND_CODES = {1: 'FLUX', 2: 'E103', 3: 'E60', 4: 'H10', 5: 'WBD', 6: 'DSI5', 7: 'DSI3', 8: 'N64'}


_LINE_ENGINES: dict = {}


def _engine_for(eng: Engine, gcr: int) -> Engine:
    """The engine for a LOC line's own GCR model (C field), sharing the base engine's settings."""
    if gcr == eng.gcr_model or gcr not in (1, 2, 3, 4, 5, 6, 7):
        return eng
    key = (id(eng), gcr)
    if key not in _LINE_ENGINES:
        _LINE_ENGINES[key] = Engine(eng.data_dir, ext_final=eng.ext_final, gcr_model=gcr, compat=eng.compat,
                                    numerics=eng.numerics)
    return _LINE_ENGINES[key]


def run_loc(eng: Engine, requests, overrides: Overrides | None = None) -> list[tuple[LocRequest | str, Result | None]]:
    """Each line's C (GCR model) and S (superposition) fields are honored as the FAA program reads them. The program
    finds the S field by the first letter S on the line, so a southern-latitude line ("S, ...") never gets the
    superposition approximation, whatever its S field says (identified 20 Dec 2026); that is reproduced too."""
    out = []
    for rq in requests:
        if isinstance(rq, str):
            out.append((rq, None)); continue
        kw = {'G': 'depth', 'F': 'alt_ft', 'K': 'alt_km'}[rq.unit]
        ov = overrides or Overrides()
        sup = bool(rq.superposition) and math.copysign(1.0, rq.lat) > 0 and not rq.airport
        if sup != ov.superposition:
            ov = dataclasses.replace(ov, superposition=sup)
        e = _engine_for(eng, rq.gcr)
        r = e.dose_rate(rq.lat, rq.lon, **{kw: rq.alt}, year=rq.year, month=rq.month, day=rq.day, hour=rq.hour,
                        quantity=KIND_CODES[rq.kind], particle=rq.particle, overrides=ov)
        out.append((rq, r))
    return out


def format_ans(results) -> str:
    lines = [ANS_HEADER]
    for rq, r in results:
        if r is None:
            lines.append(' ' + rq + '\n'); continue
        sigma = float('nan')
        lines.append(f"{rq.lat:10.5f},{rq.lon:11.5f},{rq.alt:11.4f},{rq.unit},{rq.year:04d}/{rq.month:02d}/{rq.day:02d},"
                     f"{rq.hour:4d},{r.rv_storm:6.2f},{r.particle:<10s},{r.value:11.4E},{'   -nan-':>11s},"
                     f"{r.unit:>22s}, {r.quantity} \n")
    return ''.join(lines)
