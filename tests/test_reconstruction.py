"""Reconstructed solar modulation for 1951-1957: the join with the program's table, the labels and warnings,
the clear error before 1951, the service's answers and the dual mode's skip (no FAA reference before 1958)."""
import json
import os
import pathlib
import threading
import urllib.request
from http.server import ThreadingHTTPServer

import numpy as np
import pytest

import opencari
from opencari import backends as B, flight as fl, service, spectrum
from opencari.spectrum import DataUnavailable

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', HERE.parents[1] / 'cari' / 'extract' / 'CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')
JOIN_SIGMA_MV = 44.0          # the stated sigma of the reconstructed 1957-12 value (calib/solarmod-1951-fit.md)


@pytest.fixture(scope='module')
def eng():
    return opencari.Engine(DATA)


def test_join_at_1958():
    hp = spectrum.HeliocentricPotentials(DATA)
    u_dec, src, sg = hp.lookup(1957, 12)
    u_jan, src_jan, _ = hp.lookup(1958, 1)
    assert src == spectrum.SOURCE_RECON and src_jan == spectrum.SOURCE_TABLE and sg is not None
    assert abs(u_dec - u_jan) <= sg                         # the jump at the join is inside the stated scatter
    # and smaller than the table's own month-to-month scatter right after the join
    m = [hp.monthly[(y, mo)] for y in range(1958, 1961) for mo in range(1, 13)]
    assert abs(u_dec - u_jan) < np.std(np.diff(m))
    assert hp.earliest() == (1951, 1) and len(hp.recon) == 84
    # every reconstructed month carries a sigma, and the yearly value of a reconstructed year is their mean
    assert all(s > 0 for _, s in hp.recon.values())
    u53, src53, s53 = hp.lookup(1953, 0)
    assert src53 == spectrum.SOURCE_RECON and abs(u53 - np.mean([hp.recon[(1953, k)][0] for k in range(1, 13)])) < 1e-9


def test_reconstructed_dose_is_labeled(eng):
    r = eng.dose_rate(45, 0, alt_ft=35000, year=1955, month=3)
    assert r.potential_source == spectrum.SOURCE_RECON and r.potential_sigma and r.value_range
    lo, hi = r.value_range
    assert lo < r.value < hi and (hi - lo) / r.value < 0.1
    assert any('estimate' in w and 'Usoskin' in w for w in r.warnings)
    assert any('cutoff map held' in w for w in r.warnings)
    # dated hour: Kp missing (and Forbush before 1957-07) said in the warnings, no storm correction, factor 1
    r2 = eng.dose_rate(45, 0, alt_ft=35000, year=1956, month=4, day=10, hour=13)
    assert r2.kp is None and r2.forbush == 1.0 and r2.rv_storm == r2.rv_quiet
    assert any(w.startswith('no Kp index') for w in r2.warnings) and any(w.startswith('no Forbush') for w in r2.warnings)
    r3 = eng.dose_rate(45, 0, alt_ft=35000, year=1957, month=8, day=15, hour=13)      # Forbush file has Aug 1957
    assert r3.forbush != 1.0 and any(w.startswith('no Kp index') for w in r3.warnings) and not any(w.startswith('no Forbush') for w in r3.warnings)
    # the table itself is unlabeled
    r4 = eng.dose_rate(45, 0, alt_ft=35000, year=1958, month=1)
    assert r4.potential_source == spectrum.SOURCE_TABLE and r4.value_range is None and not r4.warnings
    # the dose joins smoothly too: 1957-12 vs 1958-01 at the same place within the stated range
    r5 = eng.dose_rate(45, 0, alt_ft=35000, year=1957, month=12)
    assert r5.value_range[0] - 0.02 * r5.value < r4.value < r5.value_range[1] + 0.02 * r5.value


def test_before_1951_is_a_clear_error(eng):
    with pytest.raises(DataUnavailable) as e:
        eng.dose_rate(45, 0, alt_ft=35000, year=1950, month=12)
    assert 'dates before 1951 are not supported' in str(e.value) and 'solar-modulation' in str(e.value)
    with pytest.raises(DataUnavailable):
        eng.dose_rate(45, 0, alt_ft=35000, year=1949, month=0)
    eng.dose_rate(45, 0, alt_ft=35000, year=1951, month=1)        # the first supported month answers


def _serve(backend):
    service.Handler.backend = backend
    service.Handler.key = None
    srv = ThreadingHTTPServer(('127.0.0.1', 0), service.Handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f'http://127.0.0.1:{srv.server_address[1]}'


def _post(url, path, body):
    req = urllib.request.Request(url + path, data=json.dumps(body).encode(), headers={'Content-Type': 'application/json'})
    try:
        with urllib.request.urlopen(req) as resp:
            return resp.status, json.loads(resp.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def test_service_dates():
    srv, url = _serve(B.OursBackend(DATA))
    try:
        base = dict(lat=45, lon=0, alt_ft=35000)
        s, a = _post(url, '/point', dict(base, year=1951, month=6))
        assert s == 200 and a['potential_source'] == spectrum.SOURCE_RECON and a['potential_sigma_mv'] > 0
        assert a['value_range'][0] < a['value'] < a['value_range'][1] and any('estimate' in w for w in a['warnings'])
        s, a = _post(url, '/point', dict(base, year=1957, month=12))
        assert s == 200 and a['potential_source'] == spectrum.SOURCE_RECON
        s, b = _post(url, '/point', dict(base, year=1958, month=1))
        assert s == 200 and b['potential_source'] == spectrum.SOURCE_TABLE and 'value_range' not in b and 'warnings' not in b
        assert abs(a['value'] / b['value'] - 1) < 0.05
        s, e = _post(url, '/point', dict(base, year=1950, month=6))
        assert s == 400 and e['code'] == 'date-not-supported' and e['error'].startswith('dates before 1951 are not supported')
        assert 'KeyError' not in e['error']
        # other bad input is readable too
        s, e = _post(url, '/point', dict(lat=45, lon=0, year=2000, month=6))          # no altitude
        assert s == 400 and 'alt' in e['error'] and 'Error(' not in e['error']
        s, e = _post(url, '/point', dict(base, year=2000))                                # no month
        assert s == 400 and e['error'].startswith('missing input') and 'KeyError' not in e['error']
        # a flight in 1956 carries the label, the range and the warnings
        s, f = _post(url, '/flight', dict(year=1956, month=7, waypoints=[dict(lat=40, lon=-74, alt_ft=0, t_min=0),
                                                                        dict(lat=51, lon=0, alt_ft=35000, t_min=60),
                                                                        dict(lat=51, lon=0, alt_ft=0, t_min=120)]))
        assert s == 200 and f['potential_source'] == spectrum.SOURCE_RECON and f['dose_range'][0] < f['dose'] < f['dose_range'][1]
        assert any('estimate' in w for w in f['warnings'])
    finally:
        srv.shutdown()


class _NoFaa:
    """A stand-in for the FAA backend that must never be called."""
    name = 'faa'; version = 'none'
    def points(self, reqs):
        raise AssertionError('the FAA side was called for a date it cannot answer')


def test_dual_mode_skips_dates_before_1958(tmp_path):
    be = B.DualBackend(B.OursBackend(DATA), _NoFaa(), B.DiscrepancyStore(tmp_path / 'd.sqlite'), asynchronous=False)
    a = be.points([B.PointRequest(45, 0, 1955, 3, alt_ft=35000), B.PointRequest(45, 0, 1957, 12, alt_ft=35000)])
    assert len(a) == 2 and a[0].detail.potential_source == spectrum.SOURCE_RECON
    assert be.no_reference == 2 and be.errors == 0 and be.store.list() == []
    st = be.store.stats()[0]
    assert st['no_reference'] == 2 and st['compared'] == 0 and st['above'] == 0
    prof = fl.Profile('t', 1956, 7, waypoints=[fl.Waypoint(45, -70, 37000, 0), fl.Waypoint(46, -60, 37000, 60)])
    be.flight(prof)
    assert be.no_reference == 3 and be.store.stats()[0]['no_reference'] == 3 and be.store.list() == []
    # the first month with a reference does reach the comparison (and here raises the stand-in's error, counted as an FAA error)
    be.points([B.PointRequest(45, 0, 1958, 1, alt_ft=35000)])
    assert be.errors == 1 and be.no_reference == 3
