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
