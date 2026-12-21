"""The public API: keys, quota, limits and answers (opencari.public_api)."""
import json, os, threading, urllib.request, urllib.error
import pytest
from http.server import ThreadingHTTPServer

DATA = os.environ.get('OPENCARI_DATA')
pytestmark = pytest.mark.skipif(not DATA, reason='needs OPENCARI_DATA')


@pytest.fixture(scope='module')
def api(tmp_path_factory):
    from opencari import public_api as P, backends as B
    d = tmp_path_factory.mktemp('oc')
    P.Handler.backend = B.make_backend('ours', data_dir=DATA)
    P.Handler.keys = P.Keys(d / 'keys.json')
    P.Handler.admin = 'admin-test'
    srv = ThreadingHTTPServer(('127.0.0.1', 0), P.Handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield f'http://127.0.0.1:{srv.server_port}', P
    srv.shutdown()


def call(url, body=None, key=None):
    req = urllib.request.Request(url, data=json.dumps(body).encode() if body is not None else None,
                                 headers={'Authorization': f'Bearer {key}'} if key else {})
    try:
        with urllib.request.urlopen(req) as r:
            return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def test_public_api(api):
    u, P = api
    assert call(u + '/v1/health')[1]['engine']['name'] == 'OpenCARI'
    opts = call(u + '/v1/options')[1]
    assert opts['point']['field']['default'] == 'current' and opts['point']['quantity']['default'] == 'E103'
    assert call(u + '/v1/admin/keys', {'name': 'x', 'email': 'x@example.com'})[0] == 401
    c, k = call(u + '/v1/admin/keys', {'name': 'x', 'email': 'x@example.com', 'daily': 5}, 'admin-test')
    key = k['key']
    assert c == 200 and key.startswith('oc_') and 'hash' not in json.dumps(call(u + '/v1/admin/keys', key='admin-test')[1])
    assert call(u + '/v1/point', {'lat': 60, 'lon': -30, 'alt_ft': 37000, 'year': 2024, 'month': 6})[0] == 401
    c, a = call(u + '/v1/point', {'lat': 60, 'lon': -30, 'alt_ft': 37000, 'year': 2024, 'month': 6}, key)
    c2, b = call(u + '/v1/point', {'lat': 60, 'lon': -30, 'alt_ft': 37000, 'year': 2024, 'month': 6, 'field': '2010'}, key)
    assert c == c2 == 200 and a['cutoff_source'] == 'open-computed' and b['cutoff_source'] == 'faa-grid'
    assert not any('Overrides(' in w for w in a.get('warnings', []))
    assert call(u + '/v1/point', {'lat': 95, 'lon': 0, 'alt_ft': 1, 'year': 2024, 'month': 6}, key)[0] == 400
    assert call(u + '/v1/point', {'lat': 0, 'lon': 0, 'alt_ft': 1, 'year': 2024, 'month': 6, 'quantity': 'X'}, key)[0] == 400
    c, r = call(u + '/v1/points', {'points': [{'lat': 0, 'lon': 0, 'alt_ft': 35000, 'year': 2020, 'month': 1}] * 3}, key)
    assert c == 200 and len(r['results']) == 3
    assert call(u + '/v1/usage', key=key)[1]['used'] == 5
    c, e = call(u + '/v1/point', {'lat': 60, 'lon': -30, 'alt_ft': 37000, 'year': 2024, 'month': 6}, key)
    assert c == 429 and 'quota' in e['error']
    assert call(u + '/v1/points', {'points': [{}] * (P.MAX_POINTS + 1)}, key)[0] == 400


def test_key_with_its_own_rate(tmp_path):
    """The website's gateway key carries a higher rate and burst than the default 5 a second, burst 20."""
    from opencari import public_api as P
    ks = P.Keys(tmp_path / 'k.json')
    normal, _ = ks.create('a', 'a@example.org', 10**6)
    fast, _ = ks.create('gw', 'gw@example.org', 10**6)
    fast['rate'], fast['burst'] = 1000.0, 200.0
    ok_normal = sum(ks.charge(normal, 1)[0] for _ in range(100))
    ok_fast = sum(ks.charge(fast, 1)[0] for _ in range(100))
    assert ok_normal <= P.BURST + 2 and ok_fast == 100


def test_modes_and_options(api):
    u, P = api
    key = call(u + '/v1/admin/keys', {'name': 'm', 'email': 'm@example.com', 'daily': 100}, 'admin-test')[1]['key']
    opts = call(u + '/v1/options')[1]['point']
    assert set(opts['mode']['values']) == {'current', 'faa'} and opts['storm']['default'] == 'program'
    base = {'lat': 20, 'lon': 100, 'alt_ft': 35000, 'year': 2003, 'month': 10, 'day': 29, 'ut_hour': 19}
    c, cur = call(u + '/v1/point', base, key)
    c2, faa = call(u + '/v1/point', dict(base, mode='faa'), key)
    c3, src = call(u + '/v1/point', dict(base, storm='source'), key)
    assert c == c2 == c3 == 200 and faa['mode'] == 'faa' and cur['mode'] == 'current'
    assert 'measured_range' in cur and 'measured_range' not in faa
    assert src['value'] < cur['value'] and src['options'] == {'storm_form': 'source'}
    assert call(u + '/v1/point', dict(base, mode='faa', storm='source'), key)[0] == 400
    assert call(u + '/v1/point', dict(base, mode='faa', field='current'), key)[0] == 400
    assert call(u + '/v1/point', dict(base, mode='x'), key)[0] == 400
    fl = {'year': 2003, 'month': 10, 'day': 29, 'ut_hour': 18,
          'waypoints': [{'lat': 20, 'lon': 100, 'alt_ft': 35000, 't_min': 0}, {'lat': 21, 'lon': 103, 'alt_ft': 35000, 't_min': 60}]}
    c, f1 = call(u + '/v1/flight', fl, key)
    c2, f2 = call(u + '/v1/flight', dict(fl, mode='faa'), key)
    assert c == c2 == 200 and f2['mode'] == 'faa' and 'measured_range' in f1 and 'measured_range' not in f2


def test_track(api):
    u, P = api
    key = call(u + '/v1/admin/keys', {'name': 't', 'email': 't@example.com', 'daily': 100}, 'admin-test')[1]['key']
    pts = [{'time': '2024-03-01T10:00:00Z', 'lat': 40.6, 'lon': -73.8, 'alt_ft': 0},
           {'time': '2024-03-01T10:00:10Z', 'lat': 40.61, 'lon': -73.79, 'alt_ft': 500},      # thinned (10 s)
           {'time': '2024-03-01T10:20:00Z', 'lat': 41.5, 'lon': -71.0, 'alt_ft': 30000},
           {'time': '2024-03-01T11:30:00Z', 'lat': 44.0, 'lon': -60.0, 'alt_ft': 37000},
           {'time': 1709296200, 'lat': 45.0, 'lon': -55.0, 'alt_ft': 37000}]
    c, a = call(u + '/v1/track', {'points': pts}, key)
    assert c == 200 and a['dose'] > 0 and a['minutes'] == 150 and 'measured_range' in a
    c, b = call(u + '/v1/track', {'points': pts[:1]}, key)
    assert c == 400
    c, e = call(u + '/v1/track', {'points': [{'lat': 1}] * 3}, key)
    assert c == 400 and 'time' in e['error']
