"""OpenCARI public API: the engine for other people's software, with API keys, daily quotas and limits.

A separate process from the application's own service (opencari.service), so outside traffic cannot slow it.
No FAA program runs behind it (the comparison with the program is the application service's job).
Standard library only.

    OPENCARI_DATA=... OPENCARI_KEYS=~/opencari/keys.json OPENCARI_ADMIN_FILE=~/.opencari-admin \\
        python3 -m opencari.public_api --host 127.0.0.1 --port 8791

Authentication: `Authorization: Bearer <api key>` or `X-API-Key: <api key>`. Keys are stored as SHA-256 hashes.
Usage is counted per key and UTC day in units: one point = 1, a flight = 1 per started hour of flight time.

  GET  /v1/health                    -> ok, engine version, data status (no key needed)
  GET  /v1/options                   -> every option, its values and default; credits (no key needed)
  POST /v1/point   {...}             -> one dose rate
  POST /v1/points  {points: [...]}   -> up to MAX_POINTS dose rates
  POST /v1/flight  {...}             -> the dose of one flight (waypoints)
  GET  /v1/usage                     -> this key's use today and its daily quota

Admin (Authorization: Bearer <admin token>):
  POST /v1/admin/keys   {name, email, daily?, note?}   -> {id, key}   (the key is shown once)
  GET  /v1/admin/keys                                  -> keys and today's use
  POST /v1/admin/keys/revoke  {id}                     -> {ok}

Defaults are the most accurate settings: ICRP 103 effective dose, the cutoff grids of today's magnetic field,
the program's GCR model 4 with its EXT term, and the dated hour's Kp and Forbush factor when a day and UT hour are
given (METHODS sections 1c and 2a).
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import pathlib
import secrets
import sys
import threading
import time
import traceback
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse

from . import __version__
from . import backends as B
from . import flight as fl
from . import response, spectrum, tables
from .engine import Overrides
from .service import _answer_json, _error_text, _hour_code

ENGINE_VERSION = __version__.split('+')[0]
MAX_BODY = 2_000_000
MAX_POINTS = 1000
MAX_WAYPOINTS = 5000
DEFAULT_DAILY = 2000
RATE_PER_S = 5.0            # per key, token bucket
BURST = 20
QUANTITIES = ['E103', 'E60', 'H10', 'WBD', 'DSI5', 'DSI3', 'N64', 'FLUX']
CREDITS = [
    'OpenCARI (Apache 2.0), an open, independent implementation of the FAA CARI-7A model: https://github.com/masterpilots/opencari, '
    'https://doi.org/10.5281/zenodo.24905855. Not an FAA product; not endorsed by the FAA.',
    'Kp index: GFZ Helmholtz Centre for Geosciences, Potsdam (CC BY 4.0).',
    'Apatity NM station, Polar Geophysical Institute (via NMDB). We acknowledge the NMDB database (www.nmdb.eu), '
    "founded under the European Union's FP7 programme (contract no. 213007) for providing data.",
    'Mawson neutron monitor: Australian Antarctic Division (CC BY 4.0).',
    'ACE/CRIS: NASA ACE Science Center. GOES SGPS: NOAA NCEI.',
    'Geomagnetic field after 2010: IGRF-14, International Association of Geomagnetism and Aeronomy (CC BY 4.0).',
    'Solar modulation 1951-1957: Usoskin et al. (2017).',
]
NOTICE = ('Model estimates, not measurements; not a dosimeter. Months the FAA has not published yet use labeled '
          'estimates from open data and may be revised.')


def _hash(key: str) -> str:
    return hashlib.sha256(key.encode()).hexdigest()


class Keys:
    """API keys (hashed) in a JSON file; today's use per key in memory, written to the file's .usage.json."""

    def __init__(self, path):
        self.path = pathlib.Path(path).expanduser()
        self.lock = threading.Lock()
        self.keys = json.loads(self.path.read_text()) if self.path.exists() else []
        self.usage_path = self.path.with_suffix('.usage.json')
        u = json.loads(self.usage_path.read_text()) if self.usage_path.exists() else {}
        self.day = u.get('day', '')
        self.used = u.get('used', {})
        self.buckets: dict[str, list] = {}
        self._dirty = 0

    def _save_keys(self):
        tmp = self.path.with_suffix('.tmp')
        tmp.write_text(json.dumps(self.keys, indent=1))
        os.chmod(tmp, 0o600)
        tmp.replace(self.path)

    def _today(self):
        d = dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d')
        if d != self.day:
            self.day, self.used = d, {}
        return d

    def flush(self):
        with self.lock:
            self.usage_path.write_text(json.dumps({'day': self.day, 'used': self.used}))
            self._dirty = 0

    def find(self, key: str):
        h = _hash(key)
        for k in self.keys:
            if k['hash'] == h and k.get('active', True):
                return k
        return None

    def charge(self, rec, units: int):
        """(ok, message) after spending `units` of today's quota and one token of the rate limit."""
        with self.lock:
            self._today()
            now = time.monotonic()
            rate = float(rec.get('rate', RATE_PER_S))      # a key may carry its own rate (the website's gateway key)
            burst = float(rec.get('burst', BURST))
            tok, last = self.buckets.get(rec['id'], [burst, now])
            tok = min(burst, tok + (now - last) * rate)
            if tok < 1:
                self.buckets[rec['id']] = [tok, now]
                return False, 'rate limit: at most %g requests a second' % rate, 429
            used = self.used.get(rec['id'], 0)
            quota = int(rec.get('daily', DEFAULT_DAILY))
            if used + units > quota:
                self.buckets[rec['id']] = [tok, now]
                return False, f'daily quota reached ({used} of {quota} units used today, UTC)', 429
            self.buckets[rec['id']] = [tok - 1, now]
            self.used[rec['id']] = used + units
            self._dirty += 1
        if self._dirty >= 50:
            self.flush()
        return True, '', 200

    def usage(self, rec):
        with self.lock:
            self._today()
            return {'day_utc': self.day, 'used': self.used.get(rec['id'], 0), 'daily_quota': int(rec.get('daily', DEFAULT_DAILY))}

    def create(self, name: str, email: str, daily: int, note: str = ''):
        key = 'oc_' + secrets.token_urlsafe(30)
        rec = {'id': 'k' + secrets.token_hex(6), 'hash': _hash(key), 'name': name[:120], 'email': email[:200],
               'daily': int(daily), 'note': note[:300], 'active': True,
               'created': dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')}
        with self.lock:
            self.keys.append(rec)
            self._save_keys()
        return rec, key

    def revoke(self, kid: str) -> bool:
        with self.lock:
            for k in self.keys:
                if k['id'] == kid:
                    k['active'] = False
                    self._save_keys()
                    return True
        return False

    def listing(self):
        with self.lock:
            self._today()
            return [{k2: v for k2, v in k.items() if k2 != 'hash'} | {'used_today': self.used.get(k['id'], 0)}
                    for k in self.keys]


def options() -> dict:
    return {
        'engine': {'name': 'OpenCARI', 'version': ENGINE_VERSION},
        'defaults_note': 'Every default is the most accurate setting.',
        'point': {
            'lat': 'degrees, -90..90 (required)', 'lon': 'degrees, -180..360 (required)',
            'altitude': 'one of alt_ft (0..60,000+), alt_km, or depth (g/cm2) (required)',
            'year, month': 'required; from 1951/01 (1951-1957 use a published reconstruction, labeled)',
            'day': 'optional, 1..31; with ut_hour gives the hour\'s storm (Kp) and Forbush corrections',
            'ut_hour': 'optional, 0..23 (UT); omitted with a day = that day\'s average',
            'quantity': {'default': 'E103', 'values': {q: response.QUANTITY_LABEL[q] for q in QUANTITIES}},
            'particle': {'default': 0, 'values': {'0': 'TOTAL', **{str(i + 1): p for i, p in enumerate(tables.PARTICLES)}}},
            'field': {'default': 'current', 'values': {
                'current': 'cutoff grids of the magnetic field as it is today (IGRF-14; most accurate)',
                '2010': 'the FAA program\'s grids, held at 2010 for later dates (matches CARI-7A 4.2.0)'}},
            'mode': {'default': 'current', 'values': {
                'current': 'this engine with the updates listed here',
                'faa': 'full compatibility with the FAA program CARI-7A 4.2.0: only its own files (cutoff grids held at '
                       '2010, its Kp, Forbush and solar-potential tables, its airport positions) and none of the options below'}},
            'storm': {'default': 'program', 'values': {
                'program': 'the Kp storm correction as CARI-7A prints and runs it (Copeland 2020, eq. 8)',
                'source': 'the same correction in the form of its CREME source, with the factor of the quiet cutoff '
                          '(Adams et al. 1983); see the OpenCARI paper, Section 3.5'}},
            'map_1980': {'default': 'program', 'values': {
                'program': 'the program\'s 1980 cutoff map',
                'interpolated': 'between its 1965 and 1990 maps, leaving out the 1980 map\'s equatorial Atlantic anomaly '
                                '(paper Section 3.4)'}},
            'kp_record': {'default': 'program', 'values': {
                'program': 'the program\'s Kp file (from May 2018 SWPC\'s estimated Kp, from November 2024 GFZ\'s nowcast)',
                'definitive': 'GFZ\'s definitive Kp wherever it is published (CC BY 4.0)'}},
            'kp, forbush, rv': 'optional overrides of the storm index, Forbush factor and cutoff (GV); for studies',
            'detail': 'true adds depth, cutoffs, solar potential and the factors used',
            'answer': 'kp_quality (definitive | estimated | nowcast) for dated hours; measured_range {low, high, basis} '
                      'for H10 and effective dose (from 63 measured flights; not in mode faa); options in force',
        },
        'flight': {
            'waypoints': f'[{{lat, lon, alt_ft, t_min}}, ...], 2..{MAX_WAYPOINTS}, t_min from takeoff, increasing',
            'year, month, day, ut_hour': 'takeoff date and UT hour (the engine steps through later hours)',
            'quantity, particle, field, mode, storm, map_1980, kp_record': 'as for a point',
            'steps': 'true returns the minute-by-minute rates',
        },
        'track': {
            'points': '[{time, lat, lon, alt_ft}, ...]: a flown track (ADS-B or FAA surveillance), time in ISO 8601 UTC or '
                      'epoch seconds; points closer than 30 s are thinned; dated by the first point',
            'quantity, particle, field, mode, storm, map_1980, kp_record, steps': 'as for a flight',
        },
        'limits': {'points_per_request': MAX_POINTS, 'waypoints_per_flight': MAX_WAYPOINTS,
                   'requests_per_second': RATE_PER_S, 'default_daily_units': DEFAULT_DAILY,
                   'units': 'a point = 1; a flight = 1 per started hour of flight time'},
        'credits': CREDITS, 'notice': NOTICE,
    }


def _faa_maps(d: dict) -> bool:
    if 'field' in d:
        f = str(d['field']).lower()
        if f not in ('current', '2010'):
            raise ValueError("field must be 'current' or '2010'")
        return f == '2010'
    return bool(d.get('faa_maps', False))


def _options(d: dict) -> dict:
    """mode and the options that depart from the program; mode 'faa' refuses them."""
    mode = str(d.get('mode', 'current')).lower()
    if mode not in ('current', 'faa'):
        raise ValueError("mode must be 'current' or 'faa'")
    o = {'mode': mode}
    for k, field, allowed in (('storm', 'storm_form', ('program', 'source')), ('map_1980', 'map_1980', ('program', 'interpolated')),
                              ('kp_record', 'kp_record', ('program', 'definitive'))):
        v = str(d.get(k, 'program')).lower()
        if v not in allowed:
            raise ValueError(f"{k} must be " + ' or '.join(f"'{a}'" for a in allowed))
        if mode == 'faa' and v != 'program':
            raise ValueError(f"mode 'faa' reproduces the FAA program: {k} must be 'program'")
        o[field] = v
    if mode == 'faa' and str(d.get('field', '2010')).lower() != '2010':
        raise ValueError("mode 'faa' reproduces the FAA program: field must be '2010' or left out")
    return o


def _check_point(d: dict):
    if 'lat' not in d or 'lon' not in d or 'year' not in d or 'month' not in d:
        raise KeyError('lat, lon, year and month are required')
    if not any(d.get(k) is not None for k in ('alt_ft', 'alt_km', 'depth')):
        raise KeyError('give alt_ft, alt_km or depth')
    if not -90 <= float(d['lat']) <= 90:
        raise ValueError('lat must be -90..90')
    q = d.get('quantity', 'E103')
    if q not in QUANTITIES:
        raise ValueError('quantity must be one of ' + ', '.join(QUANTITIES))
    if d.get('ut_hour') is not None and not 0 <= int(d['ut_hour']) <= 23:
        raise ValueError('ut_hour must be 0..23')


def _point(d: dict) -> B.PointRequest:
    _check_point(d)
    return B.PointRequest(lat=float(d['lat']), lon=float(d['lon']), year=int(d['year']), month=int(d['month']),
                          day=int(d.get('day', 0)), hour=_hour_code(d), alt_ft=d.get('alt_ft'), alt_km=d.get('alt_km'),
                          depth=d.get('depth'), quantity=d.get('quantity', 'E103'), particle=int(d.get('particle', 0)),
                          kp=d.get('kp'), rv=d.get('rv'), forbush=d.get('forbush'), faa_maps=_faa_maps(d), **_options(d))


def _public(out: dict) -> dict:
    """Adds the engine name and version and the notice to an answer."""
    out['engine'] = {'name': 'OpenCARI', 'version': ENGINE_VERSION}
    if out.get('warnings'):
        out['warnings'] = [w.replace("Overrides(faa_maps=True) gives the program's grids", "field '2010' gives the program's grids")
                           for w in out['warnings']]
    out['notice'] = NOTICE
    return out


class Handler(BaseHTTPRequestHandler):
    backend = None
    keys: Keys = None
    admin: str | None = None
    protocol_version = 'HTTP/1.1'

    def log_message(self, fmt, *args):
        pass

    def _send(self, code: int, obj, extra=None):
        body = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header('Content-Type', 'application/json')
        self.send_header('Content-Length', str(len(body)))
        self.send_header('Access-Control-Allow-Origin', '*')
        self.send_header('Cache-Control', 'no-store')
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def do_OPTIONS(self):
        self.send_response(204)
        self.send_header('Access-Control-Allow-Origin', '*')
        self.send_header('Access-Control-Allow-Methods', 'GET, POST, OPTIONS')
        self.send_header('Access-Control-Allow-Headers', 'Authorization, X-API-Key, Content-Type')
        self.send_header('Access-Control-Max-Age', '86400')
        self.send_header('Content-Length', '0')
        self.end_headers()

    def _token(self) -> str:
        a = self.headers.get('Authorization', '')
        if a.startswith('Bearer '):
            return a[7:].strip()
        return self.headers.get('X-API-Key', '').strip()

    def _key(self):
        t = self._token()
        return self.keys.find(t) if t else None

    def _is_admin(self) -> bool:
        return bool(self.admin) and secrets.compare_digest(self._token(), self.admin)

    def _path(self):
        p = urlparse(self.path).path.rstrip('/')
        return p[len('/opencari'):] if p.startswith('/opencari') else p

    def do_GET(self):
        p = self._path()
        try:
            if p in ('/v1/health', '/v1'):
                hp = self.backend.engine.spec.hp
                return self._send(200, {'ok': True, 'engine': {'name': 'OpenCARI', 'version': ENGINE_VERSION},
                                        'faa_table_through': '%04d-%02d' % hp.latest_table(),
                                        'estimates_through': '%04d-%02d' % hp.latest()})
            if p == '/v1/options':
                return self._send(200, options())
            if p == '/v1/usage':
                rec = self._key()
                if not rec:
                    return self._send(401, {'error': 'missing or unknown API key'})
                return self._send(200, self.keys.usage(rec))
            if p == '/v1/admin/keys' and self._is_admin():
                return self._send(200, {'keys': self.keys.listing()})
            return self._send(404, {'error': 'not found'})
        except Exception as e:
            traceback.print_exc()
            return self._send(500, {'error': f'internal error: {_error_text(e)}'})

    def do_POST(self):
        p = self._path()
        n = int(self.headers.get('Content-Length', '0') or 0)
        if n > MAX_BODY:
            return self._send(413, {'error': f'request body over {MAX_BODY} bytes'})
        try:
            body = json.loads(self.rfile.read(n) or b'{}')
            if not isinstance(body, dict):
                raise ValueError
        except ValueError:
            return self._send(400, {'error': 'bad json'})
        try:
            if p.startswith('/v1/admin/'):
                if not self._is_admin():
                    return self._send(401, {'error': 'unauthorized'})
                if p == '/v1/admin/keys':
                    if not body.get('name') or not body.get('email'):
                        return self._send(400, {'error': 'name and email are required'})
                    rec, key = self.keys.create(str(body['name']), str(body['email']),
                                                int(body.get('daily', DEFAULT_DAILY)), str(body.get('note', '')))
                    if body.get('rate') or body.get('burst'):
                        with self.keys.lock:
                            if body.get('rate'):
                                rec['rate'] = float(body['rate'])
                            if body.get('burst'):
                                rec['burst'] = float(body['burst'])
                            self.keys._save_keys()
                    return self._send(200, {'id': rec['id'], 'key': key, 'daily': rec['daily']})
                if p == '/v1/admin/keys/revoke':
                    return self._send(200, {'ok': self.keys.revoke(str(body.get('id', '')))})
                return self._send(404, {'error': 'not found'})
            rec = self._key()
            if not rec:
                return self._send(401, {'error': 'missing or unknown API key'})
            be = self.backend
            if p == '/v1/point':
                req = _point(body)
                ok, msg, code = self.keys.charge(rec, 1)
                if not ok:
                    return self._send(code, {'error': msg})
                out = _answer_json(be.point(req), bool(body.get('detail', False)))
                out['mode'] = req.mode
                return self._send(200, _public(out))
            if p == '/v1/points':
                pts = body.get('points')
                if not isinstance(pts, list) or not pts:
                    return self._send(400, {'error': 'points must be a non-empty list'})
                if len(pts) > MAX_POINTS:
                    return self._send(400, {'error': f'at most {MAX_POINTS} points per request'})
                reqs = [_point(d) for d in pts]
                ok, msg, code = self.keys.charge(rec, len(reqs))
                if not ok:
                    return self._send(code, {'error': msg})
                res = [_public(dict(_answer_json(a, bool(body.get('detail', False))), mode=q.mode)) for a, q in zip(be.points(reqs), reqs)]
                for r in res:
                    r.pop('notice', None); r.pop('engine', None)
                return self._send(200, {'results': res, 'engine': {'name': 'OpenCARI', 'version': ENGINE_VERSION},
                                        'notice': NOTICE})
            track_notes = []
            if p == '/v1/track':
                pts = body.get('points')
                if not isinstance(pts, list) or len(pts) < 2:
                    return self._send(400, {'error': 'points must be a list of at least two {time, lat, lon, alt_ft}'})
                try:
                    prof_t, track_notes = fl.profile_from_track(
                        [(x['time'], x['lat'], x['lon'], x['alt_ft']) for x in pts], name=str(body.get('name', ''))[:80],
                        origin=str(body.get('origin', ''))[:8], destination=str(body.get('destination', ''))[:8])
                except (KeyError, TypeError):
                    return self._send(400, {'error': 'each point needs time (ISO 8601 UTC or epoch seconds), lat, lon and alt_ft'})
                body = dict(body, year=prof_t.year, month=prof_t.month, day=prof_t.day, ut_hour=prof_t.hour - 1,
                            waypoints=[{'lat': w.lat, 'lon': w.lon, 'alt_ft': w.alt_ft, 't_min': w.t_min} for w in prof_t.waypoints])
                p = '/v1/flight'
            if p == '/v1/flight':
                w = body.get('waypoints')
                if not isinstance(w, list) or len(w) < 2:
                    return self._send(400, {'error': 'need at least two waypoints'})
                if len(w) > MAX_WAYPOINTS:
                    return self._send(400, {'error': f'at most {MAX_WAYPOINTS} waypoints'})
                wps = [fl.Waypoint(float(x['lat']), float(x['lon']), float(x['alt_ft']), float(x['t_min'])) for x in w]
                if any(b.t_min <= a.t_min for a, b in zip(wps, wps[1:])):
                    return self._send(400, {'error': 't_min must increase along the waypoints'})
                if wps[-1].t_min > 24 * 60:
                    return self._send(400, {'error': 'flights up to 24 hours'})
                q = body.get('quantity', 'E103')
                if q not in QUANTITIES:
                    return self._send(400, {'error': 'quantity must be one of ' + ', '.join(QUANTITIES)})
                if 'year' not in body or 'month' not in body:
                    return self._send(400, {'error': 'year and month are required'})
                prof = fl.Profile(name=str(body.get('name', ''))[:80], year=int(body['year']), month=int(body['month']),
                                  day=int(body.get('day', 0)), hour=_hour_code(body), waypoints=wps,
                                  origin=str(body.get('origin', ''))[:8], destination=str(body.get('destination', ''))[:8])
                ok, msg, code = self.keys.charge(rec, max(1, -(-int(wps[-1].t_min) // 60)))
                if not ok:
                    return self._send(code, {'error': msg})
                opt = _options(body)
                mode = opt.pop('mode')
                o = Overrides(kp=body.get('kp'), rv=body.get('rv'), forbush=body.get('forbush'), faa_maps=_faa_maps(body), **opt)
                a = be.flight(prof, quantity=q, particle=int(body.get('particle', 0)), overrides=o, mode=mode)
                out = {'dose': a.dose, 'unit': a.unit, 'quantity': a.quantity, 'minutes': prof.minutes}
                r = a.result
                if r is not None:
                    out.update(potential_source=r.potential_source, cutoff_source=getattr(r, 'cutoff_source', 'faa-grid'))
                    if r.kp_source != 'not-used' or r.forbush_source != 'not-used':
                        out.update(kp_source=r.kp_source, forbush_source=r.forbush_source, provisional=r.provisional,
                                   provisional_minutes=r.provisional_minutes)
                        if getattr(r, 'kp_quality', None):
                            out['kp_quality'] = r.kp_quality
                    if r.dose_range is not None:
                        out['dose_range'] = list(r.dose_range)
                    if mode != 'faa':
                        from . import uncertainty
                        mr = uncertainty.measured_range(a.dose, q)
                        if mr:
                            out['measured_range'] = {'low': mr[0], 'high': mr[1], 'basis': mr[2]}
                    if any(getattr(o, k) != 'program' for k in ('storm_form', 'map_1980', 'kp_record')):
                        out['options'] = {k: getattr(o, k) for k in ('storm_form', 'map_1980', 'kp_record') if getattr(o, k) != 'program'}
                    out['mode'] = mode
                    if track_notes:
                        out['warnings'] = list(out.get('warnings', [])) + track_notes
                    if r.warnings:
                        out['warnings'] = list(r.warnings)
                    if body.get('steps'):
                        out['steps'] = [{'t': t, 'lat': la, 'lon': lo, 'depth': dp, 'rate': rt, 'cumulative': cu}
                                        for t, la, lo, dp, rt, cu in r.steps]
                return self._send(200, _public(out))
            return self._send(404, {'error': 'not found'})
        except spectrum.DataUnavailable as e:
            return self._send(400, {'error': str(e), 'code': 'date-not-supported'})
        except (KeyError, ValueError, TypeError) as e:
            return self._send(400, {'error': _error_text(e)})
        except Exception as e:
            traceback.print_exc()
            return self._send(500, {'error': f'internal error: {_error_text(e)}'})


def main(argv=None):
    ap = argparse.ArgumentParser(description='OpenCARI public API')
    ap.add_argument('--host', default=os.environ.get('OPENCARI_HOST', '127.0.0.1'))
    ap.add_argument('--port', type=int, default=int(os.environ.get('OPENCARI_PORT', '8791')))
    ap.add_argument('--keys', default=os.environ.get('OPENCARI_KEYS', '~/opencari/keys.json'))
    ap.add_argument('--admin-file', default=os.environ.get('OPENCARI_ADMIN_FILE'))
    a = ap.parse_args(argv)
    Handler.backend = B.make_backend('ours')
    Handler.keys = Keys(a.keys)
    if a.admin_file:
        Handler.admin = pathlib.Path(a.admin_file).expanduser().read_text().strip() or None
    srv = ThreadingHTTPServer((a.host, a.port), Handler)
    t = threading.Thread(target=lambda: [time.sleep(60) or Handler.keys.flush() for _ in iter(int, 1)], daemon=True)
    t.start()
    print(f'OpenCARI public API {ENGINE_VERSION} on {a.host}:{a.port}', file=sys.stderr, flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        Handler.keys.flush()


if __name__ == '__main__':
    main()
