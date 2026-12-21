"""HTTP service for a host application: one process, our engine loaded once, the FAA program as the
reference in dual mode. Standard library only.

    OPENCARI_DATA=... OPENCARI_FAA_RUN=... OPENCARI_MODE=dual OPENCARI_KEY_FILE=/path/to/keyfile \\
        python3 -m opencari.service --host 127.0.0.1 --port 8790

Every request needs `Authorization: Bearer <key>` (the key file's content) unless no key file
is configured. JSON in, JSON out. Times are UT; `hour` is the CARI hour code (0 = daily
average, 1..24 = UT hour + 1) or, with `ut_hour` given (0..23), that hour.

  GET  /health                       -> mode, versions, pending comparisons (pending = all waiting, pending_redo =
                                        the low-priority redo part), oldest_age_s / oldest_live_age_s, store stats
  Any POST may carry "redo": true (the site's recompute of stored legs): compared 1 in 10, by a hash of the request,
  except in the first hour of a new engine version (all), and queued behind live requests.
  POST /point      {lat, lon, alt_ft|alt_km|depth, year, month, day?, hour?|ut_hour?, quantity?,
                    particle?, kp?, rv?, forbush?}            -> {value, unit, ...}
  POST /points     {points: [ ... as above ... ]}             -> {results: [...]}
  POST /flight     {name?, origin?, destination?, year, month, day?, hour?|ut_hour?, quantity?,
                    waypoints: [{lat, lon, alt_ft, t_min}, ...]}
                                                              -> {dose, unit, ..., kp_source?, provisional?,
                                                                  kp_quality? (weakest series among the dated hours), steps?: [...]}
  POST /track      {points: [{time, lat, lon, alt_ft}, ...], name?, origin?, destination?, year?, month?, day?,
                    ut_hour?, quantity?, ...}                 -> as /flight, plus track: {date, start_ut_hour, points_used, notes}
                    (a flown track: sorted, thinned to 30 s, dated by its first point unless date fields are given)
  GET  /discrepancies?since=ISO&limit=N                       -> rows of (ours, faa, conditions) above tolerance (kept)
  GET  /comparisons?since=ISO&limit=N                         -> every comparison of the last 30 days
  GET  /stats                                                 -> per-day comparison counts
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import os
import pathlib
import signal
import sys
import time
import traceback
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse, parse_qs

from . import __version__
from . import backends as B
from . import flight as fl
from . import spectrum
from .engine import Overrides

# the HTTP wrapper's own version; the engine version (/health "version") is separate, and a change to it makes the
# site redo every stored leg, so wrapper changes never touch it
SERVICE_VERSION = 'svc-2026.12.11'


def _hour_code(d: dict) -> int:
    if d.get('ut_hour') is not None:
        return int(d['ut_hour']) + 1
    return int(d.get('hour', 0))


def _point_request(d: dict) -> B.PointRequest:
    return B.PointRequest(lat=float(d['lat']), lon=float(d['lon']), year=int(d['year']), month=int(d['month']),
                          day=int(d.get('day', 0)), hour=_hour_code(d),
                          alt_ft=d.get('alt_ft'), alt_km=d.get('alt_km'), depth=d.get('depth'),
                          quantity=d.get('quantity', 'E103'), particle=int(d.get('particle', 0)),
                          kp=d.get('kp'), rv=d.get('rv'), forbush=d.get('forbush'),
                          faa_maps=bool(d.get('faa_maps', False)))


def _answer_json(a: B.PointAnswer, detail: bool) -> dict:
    out = {'value': a.value, 'unit': a.unit, 'quantity': a.quantity, 'source': a.source}
    if a.faa_sigma is not None:
        out['sigma'] = a.faa_sigma
    r = a.detail
    if r is not None:
        # always: where the solar modulation came from, and anything estimated or held
        out['potential_source'] = r.potential_source
        out['cutoff_source'] = getattr(r, 'cutoff_source', 'faa-grid')
        if r.kp_source != 'not-used' or r.forbush_source != 'not-used':
            out['kp_source'] = r.kp_source; out['forbush_source'] = r.forbush_source
            out['provisional'] = r.provisional      # True: a feed value its source may still revise; recompute later
        if r.potential_source in (spectrum.SOURCE_RECON, spectrum.SOURCE_OPEN):
            out['potential_sigma_mv'] = r.potential_sigma
            out['value_range'] = list(r.value_range) if r.value_range else None
        if getattr(r, 'kp_quality', None):
            out['kp_quality'] = r.kp_quality       # series behind the Kp used: definitive | estimated | nowcast
        if getattr(r, 'measured_range', None):
            out['measured_range'] = {'low': r.measured_range[0], 'high': r.measured_range[1], 'basis': r.measured_range[2]}
        if getattr(r, 'options', None):
            out['options'] = dict(r.options)
        if r.warnings:
            out['warnings'] = list(r.warnings)
    if detail and r is not None:
        out.update(depth=r.depth, alt_km=r.alt_km, rv_quiet=r.rv_quiet, rv_storm=r.rv_storm, rapp=r.rapp,
                   sky_w=r.sky_w, U_mv=r.U_mv, forbush=r.forbush, kp=r.kp, ext=r.ext)
    return out


def _error_text(e: BaseException) -> str:
    """A readable message, never a bare exception name."""
    msg = str(e).strip().strip("'\"")
    if isinstance(e, KeyError):
        return f'missing input or data: {msg}' if msg else 'missing input'
    if isinstance(e, (TypeError, ValueError)) and not isinstance(e, spectrum.DataUnavailable):
        return f'bad input: {msg}' if msg else f'bad input ({type(e).__name__})'
    return msg or type(e).__name__


class Handler(BaseHTTPRequestHandler):
    backend: object = None
    key: str | None = None

    def log_message(self, fmt, *args):     # quiet; the systemd journal gets errors only
        pass

    def _send(self, code: int, obj):
        body = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header('Content-Type', 'application/json')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _auth(self) -> bool:
        if not self.key:
            return True
        return self.headers.get('Authorization', '') == f'Bearer {self.key}'

    def do_GET(self):
        if not self._auth():
            return self._send(401, {'error': 'unauthorized'})
        u = urlparse(self.path)
        q = parse_qs(u.query)
        be = self.backend
        try:
            if u.path == '/health':
                out = {'ok': True, 'service': 'opencari', 'version': __version__, 'mode': be.name}
                if isinstance(be, B.DualBackend):
                    out.update(service_version=SERVICE_VERSION, pending=be.pending(), pending_redo=be.pending_redo(),
                           oldest_age_s=be.oldest_age_s(), oldest_live_age_s=be.oldest_age_s(live_only=True),
                           redo={'sample': be.redo_sample, 'all_until': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(be.version_since + be.redo_full_seconds)),
                                 'all_now': be.redo_full(), 'seen': be.redo_seen, 'queued': be.redo_queued},
                           started_at=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(be.started_at)),
                           dropped_last_restart=be.dropped_last_restart, tolerance=be.tolerance, sample=be.sample, faa_errors=be.errors,
                               last_faa_error=be.last_error, faa_version=be.faa.version, no_reference=be.no_reference,
                               reference_from=f'{B.FAA_FIRST_MONTH[0]}/{B.FAA_FIRST_MONTH[1]:02d}', stats=be.store.stats()[:7],
                               store_failures=be.store.failures, last_store_failure=be.store.last_failure, store=be.store.counts())
                return self._send(200, out)
            if u.path == '/discrepancies' and isinstance(be, B.DualBackend):
                since = q.get('since', [None])[0]
                limit = int(q.get('limit', ['1000'])[0])
                return self._send(200, {'rows': be.store.list(since, limit)})
            if u.path == '/comparisons' and isinstance(be, B.DualBackend):
                since = q.get('since', [None])[0]
                limit = int(q.get('limit', ['1000'])[0])
                return self._send(200, {'rows': be.store.list(since, limit, table='comparisons')})
            if u.path == '/map-effect' and isinstance(be, B.DualBackend):
                # current-field cutoff grids against the program's grids, on the sampled answers (METHODS section 2a)
                since = q.get('since', [None])[0]
                limit = int(q.get('limit', ['200'])[0])
                return self._send(200, {'summary': be.store.map_effect_summary(since),
                                        'rows': be.store.list(since, limit, table='map_effect')})
            if u.path == '/stats' and isinstance(be, B.DualBackend):
                return self._send(200, {'days': be.store.stats()})
            return self._send(404, {'error': 'not found'})
        except Exception as e:
            traceback.print_exc()
            return self._send(500, {'error': f'internal error: {_error_text(e)}'})

    def do_POST(self):
        if not self._auth():
            return self._send(401, {'error': 'unauthorized'})
        n = int(self.headers.get('Content-Length', '0'))
        try:
            body = json.loads(self.rfile.read(n) or b'{}')
        except json.JSONDecodeError:
            return self._send(400, {'error': 'bad json'})
        be = self.backend
        try:
            redo = {'redo': True} if body.get('redo') is True and isinstance(be, B.DualBackend) else {}
            if self.path == '/point':
                a = be.point(_point_request(body), **redo)
                return self._send(200, _answer_json(a, bool(body.get('detail', True))))
            if self.path == '/points':
                reqs = [_point_request(d) for d in body.get('points', [])]
                if len(reqs) > 20000:
                    return self._send(400, {'error': 'too many points'})
                ans = be.points(reqs, **redo)
                return self._send(200, {'results': [_answer_json(a, bool(body.get('detail', False))) for a in ans]})
            if self.path in ('/flight', '/track'):
                notes = []
                if self.path == '/flight':
                    wps = [fl.Waypoint(float(w['lat']), float(w['lon']), float(w['alt_ft']), float(w['t_min']))
                           for w in body['waypoints']]
                    if len(wps) < 2 or wps[-1].t_min <= 0:
                        return self._send(400, {'error': 'need at least two waypoints with increasing t_min'})
                    prof = fl.Profile(name=body.get('name', ''), year=int(body['year']), month=int(body['month']),
                                      day=int(body.get('day', 0)), hour=_hour_code(body), waypoints=wps,
                                      origin=body.get('origin', ''), destination=body.get('destination', ''))
                else:
                    pts = body.get('points')
                    if not isinstance(pts, list) or len(pts) < 2:
                        return self._send(400, {'error': 'need at least two track points'})
                    prof, notes = fl.profile_from_track([(p['time'], p['lat'], p['lon'], p['alt_ft']) for p in pts],
                                                        name=body.get('name', ''), origin=body.get('origin', ''),
                                                        destination=body.get('destination', ''))
                    # the track dates itself; date fields given with it replace that date, as for /flight
                    if 'year' in body:
                        prof.year, prof.month = int(body['year']), int(body['month'])
                        prof.day, prof.hour = int(body.get('day', 0)), _hour_code(body)
                o = Overrides(kp=body.get('kp'), rv=body.get('rv'), forbush=body.get('forbush'),
                              faa_maps=bool(body.get('faa_maps', False)))
                a = be.flight(prof, quantity=body.get('quantity', 'E103'), particle=int(body.get('particle', 0)), overrides=o, **redo)
                out = {'dose': a.dose, 'unit': a.unit, 'quantity': a.quantity, 'source': a.source, 'minutes': prof.minutes}
                if a.result is not None and getattr(a.result, 'potential_source', None):
                    out['potential_source'] = a.result.potential_source
                    out['cutoff_source'] = getattr(a.result, 'cutoff_source', 'faa-grid')
                    if a.result.kp_source != 'not-used' or a.result.forbush_source != 'not-used':
                        out['kp_source'] = a.result.kp_source; out['forbush_source'] = a.result.forbush_source
                        out['provisional'] = a.result.provisional
                        out['provisional_minutes'] = a.result.provisional_minutes
                        if getattr(a.result, 'kp_quality', None):
                            out['kp_quality'] = a.result.kp_quality   # weakest series among the dated hours
                    if a.result.dose_range is not None:
                        out['dose_range'] = list(a.result.dose_range)
                    if a.result.warnings:
                        out['warnings'] = list(a.result.warnings)
                if self.path == '/track':
                    out['track'] = {'date': f'{prof.year:04d}-{prof.month:02d}-{prof.day:02d}', 'start_ut_hour': prof.hour - 1,
                                    'points_used': len(prof.waypoints), 'notes': notes}
                if body.get('steps') and a.result is not None:
                    out['steps'] = [{'t': t, 'lat': la, 'lon': lo, 'depth': dp, 'rate': rt, 'cumulative': cu}
                                    for t, la, lo, dp, rt, cu in a.result.steps]
                return self._send(200, out)
            return self._send(404, {'error': 'not found'})
        except spectrum.DataUnavailable as e:
            return self._send(400, {'error': str(e), 'code': 'date-not-supported'})
        except (KeyError, ValueError, TypeError) as e:
            return self._send(400, {'error': _error_text(e)})
        except Exception as e:
            traceback.print_exc()
            return self._send(500, {'error': f'internal error: {_error_text(e)}'})


def main(argv=None):
    ap = argparse.ArgumentParser(description='opencari HTTP service')
    ap.add_argument('--host', default=os.environ.get('OPENCARI_HOST', '127.0.0.1'))
    ap.add_argument('--port', type=int, default=int(os.environ.get('OPENCARI_PORT', '8790')))
    ap.add_argument('--mode', default=None, help='ours | faa | dual (default from OPENCARI_MODE, else dual)')
    ap.add_argument('--key-file', default=os.environ.get('OPENCARI_KEY_FILE'))
    a = ap.parse_args(argv)
    key = None
    if a.key_file:
        key = pathlib.Path(a.key_file).expanduser().read_text().strip()
    Handler.backend = B.make_backend(a.mode)
    if isinstance(Handler.backend, B.DualBackend):
        def _stop(*_):          # systemd stop/restart: record how many comparisons this stop throws away
            Handler.backend._save_state()
            sys.exit(0)
        signal.signal(signal.SIGTERM, _stop)
    Handler.key = key
    srv = ThreadingHTTPServer((a.host, a.port), Handler)
    print(f'opencari service {__version__} mode={Handler.backend.name} on {a.host}:{a.port}', file=sys.stderr, flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == '__main__':
    main()
