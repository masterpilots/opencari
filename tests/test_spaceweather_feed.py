"""The Kp and Forbush feed files: read after the program's files, labeled, missing data = factor 1 and a warning;
the update script's parsing and writing (its downloads replaced by canned answers)."""
import datetime as dt
import json
import os
import pathlib

import pytest

import opencari
from opencari import spaceweather as sw

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', HERE.parents[1] / 'cari' / 'extract' / 'CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')

KP_FEED = '''# test
20260731 9.000 9.000 9.000 9.000 9.000 9.000 9.000 9.000 D
20260801 2.333 2.667 5.000 6.333 -1.000 1.000 1.000 1.000 D
20260802 3.333 3.333 3.333 3.333 3.333 3.333 3.333 3.333 N
'''
FB_FEED = '''# test
2026 07 31 23 9999 6000.0 1.6665 F
2026 08 01 00 6120 6000.0 1.0200 F
2026 08 01 01 5880 6000.0 0.9800 F
2026 08 01 02 0 6000.0 0.0000 F
2026 09 05 12 6300 6000.0 1.0500 P
'''


@pytest.fixture
def feed(tmp_path):
    (tmp_path / 'kp_feed.txt').write_text(KP_FEED)
    (tmp_path / 'forbush_feed.txt').write_text(FB_FEED)
    return tmp_path


def test_kp_digit():
    assert sw.kp_digit(2.333) == 2 and sw.kp_digit(2.667) == 3 and sw.kp_digit(9.0) == 9 and sw.kp_digit(0.0) == 0


def test_kp_feed_after_file(feed):
    kp = sw.KpIndex(DATA, feed=feed)
    assert kp.last_file_day == 20260731
    assert kp.lookup(2026, 7, 31, 23) != (9, sw.SRC_FEED)            # the program's file wins on its last day
    assert kp.lookup(2026, 7, 31, 23)[1] == sw.SRC_FILE
    assert kp.lookup(2026, 8, 1, 0) == (2, sw.SRC_FEED)               # 2.333 -> 2
    assert kp.lookup(2026, 8, 1, 4) == (3, sw.SRC_FEED)               # 2.667 -> 3
    assert kp.lookup(2026, 8, 1, 9) == (6, sw.SRC_FEED)               # 6.333 -> 6 (storm)
    assert kp.lookup(2026, 8, 1, 13) == (None, sw.SRC_NONE)           # -1 = missing
    assert kp.lookup(2026, 8, 2, 12) == (3, sw.SRC_FEED_NOWCAST)
    assert kp.lookup(2026, 8, 3, 0) == (None, sw.SRC_NONE)


def test_forbush_feed_after_file(feed):
    fb = sw.Forbush(DATA, feed=feed)
    assert fb.last_file_hour == 2026073123
    assert fb.lookup_hour(2026, 7, 31, 23)[1] == sw.SRC_FILE and fb.lookup_hour(2026, 7, 31, 23)[0] < 1.1
    assert fb.lookup_hour(2026, 8, 1, 0) == (1.02, sw.SRC_FEED)
    assert fb.lookup_hour(2026, 8, 1, 2) == (1.0, sw.SRC_NONE)          # count 0 = gap
    assert fb.lookup_hour(2026, 8, 1, 3) == (1.0, sw.SRC_NONE)
    assert fb.lookup_hour(2026, 9, 5, 12) == (1.05, sw.SRC_FEED_PROVISIONAL)
    f, src, n = fb.lookup(2026, 8, 1, None)                            # daily mean over the hours known
    assert n == 2 and abs(f - 1.0) < 1e-9 and src == sw.SRC_FEED
    assert fb.lookup(2026, 8, 7, None) == (1.0, sw.SRC_NONE, 0)
    assert fb.has_month(2026, 9) and not fb.has_month(2027, 1)
    # the program's own days are unchanged by the feed: full 24 hours, file source
    f, src, n = fb.lookup(2003, 10, 29, None)
    assert src == sw.SRC_FILE and n == 24 and 0.85 < f < 0.95


def test_engine_uses_feed_and_warns(feed, monkeypatch):
    monkeypatch.setenv('OPENCARI_FEED_DIR', str(feed))
    eng = opencari.Engine(DATA)
    r = eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=8, day=1, hour=10)       # 09 UT: Kp 6 (storm), Forbush none
    assert r.kp == 6 and r.kp_source == sw.SRC_FEED and r.rv_storm < r.rv_quiet
    assert r.forbush == 1.0 and r.forbush_source == sw.SRC_NONE and any(w.startswith('no Forbush') for w in r.warnings)
    r = eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=8, day=1, hour=1)        # 00 UT: both from the feed
    assert r.kp == 2 and r.forbush == 1.02 and r.forbush_source == sw.SRC_FEED and not any(w.startswith('no ') for w in r.warnings)
    r = eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=9, day=5, hour=13)       # provisional month + nowcast missing
    assert r.forbush_source == sw.SRC_FEED_PROVISIONAL and any('provisional' in w for w in r.warnings)
    assert r.kp is None and any(w.startswith('no Kp index') for w in r.warnings)
    r = eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=8, day=1, hour=0)        # daily: 2 of 24 hours
    assert r.forbush_hours == 2 and any('2 of 24 hours' in w for w in r.warnings)
    r = eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=8, day=2, hour=13)       # nowcast Kp
    assert r.kp_source == sw.SRC_FEED_NOWCAST and any('nowcast' in w for w in r.warnings)
    # a flight across hours without data gets one summary line, not one per minute
    from opencari import flight as fl
    prof = fl.Profile('t', 2026, 8, 3, 1, waypoints=[fl.Waypoint(50, 0, 37000, 0), fl.Waypoint(51, 5, 37000, 120)])
    res = fl.integrate_profile(eng, prof)
    assert sum(w.startswith('no Forbush') for w in res.warnings) == 1 and '120 of 120 minutes' in [w for w in res.warnings if w.startswith('no Forbush')][0]


def test_update_script_offline(tmp_path, monkeypatch):
    import importlib.util
    spec = importlib.util.spec_from_file_location('swu', HERE.parent / 'tools' / 'spaceweather_update.py')
    swu = importlib.util.module_from_spec(spec); spec.loader.exec_module(swu)
    gfz = {'Kp': [2.333, 2.667, 5.0, None, 9.0], 'datetime': ['2026-08-01T00:00:00Z', '2026-08-01T03:00:00Z', '2026-08-01T06:00:00Z',
                                                                '2026-08-01T09:00:00Z', '2026-08-02T00:00:00Z'],
           'status': ['def', 'def', 'def', 'def', 'now'], 'meta': {'license': 'CC BY 4.0'}}
    oulu = ('Timestamp,FractionalDate,UncorrectedCountRate[cts/min],CorrectedCountRate[cts/min],Pressure[mbar]\n'
            + ''.join(f'2026-08-01T{h:02d}:00:00Z,213.0,5900,{6000 + (h % 3) * 30},1000.0\n' for h in range(24))
            + '2026-08-02T00:00:00Z,214.0,0,,1000.0\n'
            + ''.join(f'2026-12-01T{h:02d}:00:00Z,335.0,5900,{6100},1000.0\n' for h in range(5)))
    definitive = ('# GFZ Kp test\n2026 07 31 00.0 01.50 0 0 2.333 9 1\n2026 07 31 03.0 04.50 0 0 6.000 80 1\n'
                  '2026 07 31 06.0 07.50 0 0 1.000 4 0\n')
    def fake_get(url, params=None, timeout=60.0):
        if 'Kp_ap_since' in url:
            return definitive
        return json.dumps(gfz) if 'gfz' in url else oulu
    monkeypatch.setattr(swu, 'get', fake_get)
    monkeypatch.setenv('OPENCARI_FEED_FORBUSH', '1')
    monkeypatch.setattr(sw, 'feed_dir', lambda data_dir=None: tmp_path)
    assert swu.main([]) == 0
    kp = (tmp_path / 'kp_feed.txt').read_text().splitlines()
    rows = [l for l in kp if l[:1].isdigit()]
    assert rows[0].startswith('20260801 2.333 2.667 5.000 -1.000') and rows[0].endswith(' D')
    assert rows[1].startswith('20260802 9.000') and rows[1].endswith(' N')
    fb = [l for l in (tmp_path / 'forbush_feed.txt').read_text().splitlines() if l[:1].isdigit()]
    aug = [l for l in fb if l.startswith('2026 08')]
    assert len(aug) == 25 and aug[-1].split()[4] == '0' and aug[0].split()[7] == 'P'     # 24 hours only: provisional month
    dec = [l for l in fb if l.startswith('2026 12')]
    assert dec and dec[0].split()[7] == 'P' and abs(float(dec[0].split()[6]) - 1.0) < 1e-6
    st = json.loads((tmp_path / 'feed_status.json').read_text())
    assert st['kp']['last_definitive_day'] == '20260801' and st['forbush']['hours'] == 30
    kd = [l for l in (tmp_path / 'kp_definitive.txt').read_text().splitlines() if l[:1].isdigit()]
    assert kd == ['20260731 2.333 6.000 -1.000 -1.000 -1.000 -1.000 -1.000 -1.000'] and st['kp_definitive']['days'] == 1
    # the engine reads what the script wrote
    monkeypatch.setenv('OPENCARI_FEED_DIR', str(tmp_path))
    eng = opencari.Engine(DATA)
    r = eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=8, day=1, hour=7)        # 06 UT: Kp 5 definitive, Forbush provisional
    assert r.kp == 5 and r.kp_source == sw.SRC_FEED and r.forbush_source == sw.SRC_FEED_PROVISIONAL


def test_provisional_flag(feed, monkeypatch):
    """A point or flight on GFZ nowcast Kp (or a provisional Forbush hour) is marked provisional; the
    program's file and the definitive feed are final (Carlos, 6 Dec 2026: mark provisional, recompute once)."""
    monkeypatch.setenv('OPENCARI_FEED_DIR', str(feed))
    eng = opencari.Engine(DATA)
    assert not eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=7, day=31, hour=13).provisional    # program's file
    assert not eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=8, day=1, hour=1).provisional      # definitive feed
    assert eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=8, day=2, hour=13).provisional          # nowcast Kp
    assert eng.dose_rate(55, 10, alt_ft=37000, year=2026, month=9, day=5, hour=13).provisional          # provisional Forbush
    assert not eng.dose_rate(55, 10, alt_ft=37000, year=2020, month=6).provisional                      # monthly: not used
    from opencari import flight as fl
    wp = [fl.Waypoint(50, 0, 37000, 0), fl.Waypoint(51, 5, 37000, 90)]
    res = fl.integrate_profile(eng, fl.Profile('t', 2026, 8, 1, 1, waypoints=wp))                       # definitive
    assert not res.provisional and res.kp_source == sw.SRC_FEED and res.provisional_minutes == 0
    res = fl.integrate_profile(eng, fl.Profile('t', 2026, 8, 2, 13, waypoints=wp))                      # nowcast
    assert res.provisional and res.kp_source == sw.SRC_FEED_NOWCAST and res.provisional_minutes == 90
    res = fl.integrate_profile(eng, fl.Profile('t', 2026, 8, 1, 24, waypoints=wp))                      # 23 UT: crosses into 2 Aug
    assert res.provisional and res.provisional_minutes == 30 and res.kp_source == sw.SRC_FEED_NOWCAST


def test_igrf_check_offline(tmp_path, monkeypatch):
    import importlib.util
    if not (HERE.parent / 'tools' / 'igrf_check.py').exists():
        pytest.skip('tools/igrf_check.py not in this tree')
    spec = importlib.util.spec_from_file_location('igc', HERE.parent / 'tools' / 'igrf_check.py')
    igc = importlib.util.module_from_spec(spec); spec.loader.exec_module(igc)
    monkeypatch.setattr(sw, 'feed_dir', lambda data_dir=None: tmp_path)
    monkeypatch.setattr(igc, 'exists', lambda url: url.endswith('igrf15coeffs.txt'))
    assert igc.main([]) == 0
    st = json.loads((tmp_path / 'igrf_status.json').read_text())
    assert st['new_generation_available'] is True and 'IGRF-15' in st['action']
    calls = []
    monkeypatch.setattr(igc, 'exists', lambda url: calls.append(url) or False)
    igc.main([])                                   # within the week: no new request
    assert calls == []
