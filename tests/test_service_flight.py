"""The private service's /flight and /track answers: kp_quality per leg (made-up flights, no real flight numbers)."""
import json, os, threading, urllib.request, urllib.error
import pytest
from http.server import ThreadingHTTPServer

DATA = os.environ.get('OPENCARI_DATA')
pytestmark = pytest.mark.skipif(not DATA, reason='needs OPENCARI_DATA')

WPS = [{'lat': 42.36, 'lon': -71.01, 'alt_ft': 20, 't_min': 0}, {'lat': 47.0, 'lon': -55.0, 'alt_ft': 37000, 't_min': 75},
       {'lat': 51.0, 'lon': -35.0, 'alt_ft': 37000, 't_min': 150}]


@pytest.fixture(scope='module')
def svc():
    from opencari import service as S, backends as B
    S.Handler.backend = B.make_backend('ours', data_dir=DATA)
    S.Handler.key = None
    srv = ThreadingHTTPServer(('127.0.0.1', 0), S.Handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield f'http://127.0.0.1:{srv.server_port}'
    srv.shutdown()


def post(u, path, body):
    req = urllib.request.Request(u + path, data=json.dumps(body).encode(), headers={'Content-Type': 'application/json'})
    try:
        with urllib.request.urlopen(req) as r:
            return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def flight(u, y, m, d, h):
    return post(u, '/flight', {'waypoints': WPS, 'year': y, 'month': m, 'day': d, 'ut_hour': h})


def test_kp_quality_by_period(svc):
    c, a = flight(svc, 2020, 5, 10, 6)            # the program's Kp file, NOAA SWPC estimated era
    assert c == 200 and a['kp_quality'] == 'estimated' and a['provisional'] is False and a['provisional_minutes'] == 0
    c, b = flight(svc, 2016, 5, 10, 6)            # the program's file, definitive era
    assert c == 200 and b['kp_quality'] == 'definitive' and b['provisional'] is False


def test_kp_quality_mixed_takes_the_weakest(svc):
    # departs 2024-10-31 22 UT (definitive in the program's file), lands after midnight, in November (nowcast era)
    c, a = flight(svc, 2024, 10, 31, 22)
    assert c == 200 and a['kp_quality'] == 'nowcast'
    assert a['provisional'] is False               # the program's own file is final: never provisional


def test_monthly_flight_has_no_kp_quality(svc):
    c, a = post(svc, '/flight', {'waypoints': WPS, 'year': 2020, 'month': 5})
    assert c == 200 and 'kp_quality' not in a and 'provisional' not in a


def test_track_matches_flight(svc):
    import datetime as dt
    t0 = dt.datetime(2020, 5, 10, 6, 0, tzinfo=dt.timezone.utc)
    pts = [{'time': (t0 + dt.timedelta(minutes=w['t_min'])).isoformat(), 'lat': w['lat'], 'lon': w['lon'], 'alt_ft': w['alt_ft']}
           for w in WPS]
    c, tr = post(svc, '/track', {'points': pts})
    _, fl = flight(svc, 2020, 5, 10, 6)
    assert c == 200 and abs(tr['dose'] / fl['dose'] - 1) < 1e-12
    assert tr['kp_quality'] == fl['kp_quality'] and tr['provisional'] == fl['provisional']
    assert tr['track']['date'] == '2020-05-10' and tr['track']['start_ut_hour'] == 6
    assert tr['track']['notes'][0].startswith('2 gap(s) longer than 30 min')      # the points are 75 min apart
    assert post(svc, '/track', {'points': pts[:1]})[0] == 400
