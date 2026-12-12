"""The backend layer: ours, faa (skipped without the executable) and dual with the discrepancy store."""
import os
import pathlib

import pytest

import opencari
from opencari import backends as B, flight as fl

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', HERE.parents[1] / 'cari' / 'extract' / 'CARI_7A_DVD'))
FAA = os.environ.get('OPENCARI_FAA_RUN')
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')


def test_ours_backend():
    be = B.OursBackend(DATA)
    a = be.point(B.PointRequest(45, -70, 2010, 6, alt_ft=37000))
    assert a.source == 'ours' and a.unit == 'microSv/hr' and 4 < a.value < 9
    prof = fl.Profile('t', 2010, 6, waypoints=[fl.Waypoint(45, -70, 37000, 0), fl.Waypoint(46, -60, 37000, 60)])
    f = be.flight(prof)
    assert abs(f.dose - a.value) / a.value < 0.1       # one hour at about the same place


def test_store(tmp_path):
    st = B.DiscrepancyStore(tmp_path / 's.sqlite')
    assert st.record('point', 1.0, 1.001, 0.02, {'lat': 1}, 'v', 'w') is False
    assert st.record('point', 1.0, 1.1, 0.02, {'lat': 2}, 'v', 'w') is True
    rows = st.list()
    assert len(rows) == 1 and rows[0]['conditions'] == {'lat': 2} and abs(rows[0]['rel'] + 0.0909) < 1e-3
    assert st.stats()[0]['compared'] == 2 and st.stats()[0]['above'] == 1


@pytest.mark.skipif(not FAA, reason='OPENCARI_FAA_RUN not set')
def test_dual_backend(tmp_path):
    be = B.make_backend('dual', data_dir=DATA, faa_run_dir=FAA, store_path=tmp_path / 'd.sqlite', tolerance=0.0005,
                        asynchronous=False)
    ans = be.points([B.PointRequest(45, -70, 2010, 6, alt_ft=37000), B.PointRequest(0, 0, 1998, 1, alt_ft=1000)])
    st = be.store.stats()[0]
    assert st['compared'] == 2 and st['above'] >= 1          # 0.05 % tolerance: at least one point differs by more
    rows = be.store.list()
    # what is compared is ours on the program's own cutoff grids (the answer itself may use the current field)
    import dataclasses
    on_faa_maps = [x.value for x in be.ours.points([dataclasses.replace(r, faa_maps=True) for r in (
        B.PointRequest(45, -70, 2010, 6, alt_ft=37000), B.PointRequest(0, 0, 1998, 1, alt_ft=1000))])]
    assert rows[0]['ours'] in on_faa_maps
    prof = fl.Profile('t', 2019, 1, 15, 22, [fl.Waypoint(42.36, -71.0, 0, 0), fl.Waypoint(45, -60, 37000, 30),
                                             fl.Waypoint(51.47, -0.46, 0, 200)], 'KBOS', 'EGLL')
    be.flight(prof)
    assert be.store.stats()[0]['compared'] == 3


@pytest.mark.skipif(not FAA, reason='OPENCARI_FAA_RUN not set')
def test_dual_async(tmp_path):
    be = B.make_backend('dual', data_dir=DATA, faa_run_dir=FAA, store_path=tmp_path / 'd.sqlite', tolerance=0.01)
    be.batch_seconds = 0.2
    be.points([B.PointRequest(45, -70, 2010, 6, alt_ft=37000)] * 3)
    be.flush()
    assert be.store.stats()[0]['compared'] == 3 and be.errors == 0


def test_store_keeps_every_comparison(tmp_path):
    import datetime as dt, sqlite3
    st = B.DiscrepancyStore(tmp_path / 's.sqlite')
    cond = dict(lat=45.0, lon=-70.0, year=2026, month=11, day=12, hour=14, alt_ft=37000.0, quantity='E60', particle=0)
    assert st.record('point', 1.0, 1.001, 0.02, cond, 'v', 'w') is False
    assert st.record('point', 1.0, 1.1, 0.02, cond, 'v', 'w') is True
    fcond = {'flight': 'T01', 'origin': 'KBOS', 'destination': 'EGLL', 'date': '2026/11/12', 'hour': 21, 'quantity': 'E103', 'particle': 0,
             'stride_min': 5, 'waypoints': [{'lat': 42.4, 'lon': -71.0, 'alt_ft': 0, 't_min': 0}, {'lat': 51.5, 'lon': -0.5, 'alt_ft': 0, 't_min': 390}], 'ours_full': 24.0}
    assert st.record('flight', 24.0, 24.1, 0.02, fcond, 'v', 'w') is False
    rows = st.list(table='comparisons')
    assert len(rows) == 3 and len(st.list()) == 1                      # three comparisons, one discrepancy
    pt = rows[-1]
    assert pt['kind'] == 'point' and pt['quantity'] == 'E60' and pt['conditions'] == {'lat': 45.0, 'lon': -70.0, 'alt_ft': 37000.0, 'quantity': 'E60', 'particle': 0, 'date': '2026/11/12', 'ut_hour': 13}
    fl_row = rows[0]
    assert fl_row['kind'] == 'flight' and fl_row['conditions']['minutes'] == 390 and fl_row['conditions']['ut_hour'] == 20 and 'waypoints' not in fl_row['conditions']
    assert abs(fl_row['rel'] - (24.0 / 24.1 - 1)) < 1e-12 and fl_row['ours_version'] == 'v' and fl_row['faa_version'] == 'w'
    assert st.counts()['comparisons'] == 3 and st.stats()[0]['compared'] == 3 and st.stats()[0]['above'] == 1
    # retention: rows older than 30 days go, discrepancies and stats stay; VACUUM runs once a week
    old = (dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=31)).isoformat(timespec='seconds')
    with sqlite3.connect(st.path) as c:
        c.execute("UPDATE comparisons SET ts=? WHERE id=1", (old,))
        c.execute("UPDATE discrepancies SET ts=?", (old,))
    done = st.maintain()                                                # the first call after a start runs
    assert done == {'deleted': 1, 'vacuum': True}
    assert st.counts()['comparisons'] == 2 and len(st.list()) == 1 and st.stats()[0]['compared'] == 3
    assert st.maintain() is None                                        # then not before a day has passed
    assert st.maintain(force=True) == {'deleted': 0, 'vacuum': False}   # vacuum not due again for a week
    assert st.failures == 0


def test_store_failure_is_counted_not_raised(tmp_path):
    st = B.DiscrepancyStore(tmp_path / 'f.sqlite')
    st.path = tmp_path / 'no-such-dir' / 'f.sqlite'                     # every write from now on fails
    assert st.record('point', 1.0, 1.0, 0.02, {'lat': 1, 'quantity': 'E103'}, 'v', 'w') is None
    st.note_no_reference(1)
    assert st.failures == 2 and 'OperationalError' in st.last_failure
    # the dual backend's answer path does not notice
    class NoFaa:
        name = 'faa'; version = 'none'
        def points(self, reqs):
            return [B.PointAnswer(r.lat, 'microSv/hr', 'E103', 'faa') for r in reqs]
    be = B.DualBackend(B.OursBackend(DATA), NoFaa(), st, asynchronous=False)
    a = be.points([B.PointRequest(45, -70, 2010, 6, alt_ft=37000)])
    assert len(a) == 1 and a[0].value > 0 and st.failures == 4 and be.errors == 0   # 2010-06 uses the 2015 grid: one more (map-effect) write fails too


def test_map_effect_logged(tmp_path):
    """Answers on the current-field grids record their change against the program's grids (METHODS 2a)."""
    ours = B.OursBackend(DATA)

    class EchoFaa:
        name = 'faa'; version = 'echo'
        def points(self, reqs):
            return [B.PointAnswer(ours.points([r])[0].value, 'microSv/hr', r.quantity, 'faa') for r in reqs]

    st = B.DiscrepancyStore(tmp_path / 'm.sqlite')
    be = B.DualBackend(ours, EchoFaa(), st, asynchronous=False)
    be._past_table = lambda y, m: False                  # treat the month as inside the program's table
    a = be.points([B.PointRequest(18.4, -66.0, 2024, 6, alt_ft=37000), B.PointRequest(45, -70, 2005, 6, alt_ft=37000)])
    rows = st.list(table='map_effect')
    assert len(rows) == 1 and rows[0]['kind'] == 'point' and rows[0]['current'] == a[0].value
    assert rows[0]['rel'] < -0.02                         # San Juan: the cutoff has risen since 2010
    assert st.counts()['map_effect'] == 1 and st.map_effect_summary()['point']['n'] == 1
    prof = fl.Profile('t', 2024, 6, 15, 12, [fl.Waypoint(18.44, -66.0, 0, 0), fl.Waypoint(30, -70, 37000, 60),
                                             fl.Waypoint(42.36, -71.0, 0, 180)], 'TJSJ', 'KBOS')
    be.flight(prof)
    s = st.map_effect_summary()
    assert s['flight']['n'] == 1 and s['flight']['max_abs_pct'] > 0.5
