"""The comparison queue of the dual backend (11 Dec 2026): redo requests sampled 1 in 10 by a hash of the request
(all of them in the first hour of a new engine version) and served after live requests; pending counts down one item
at a time; the oldest waiting item's age; the count a stop threw away. The FAA side is a stand-in here."""
import json
import os
import pathlib
import threading
import time

import pytest

from opencari import backends as B, flight as fl

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', HERE.parents[1] / 'cari' / 'extract' / 'CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')


class FakeFaa:
    """Answers like the program, one call at a time, slowly; records the order of the calls."""
    version = 'fake'

    def __init__(self, delay=0.05, gate=None):
        self.delay, self.calls, self.gate = delay, [], gate

    def points(self, reqs):
        if self.gate is not None:
            self.gate.wait()
        time.sleep(self.delay)
        self.calls.append(len(reqs))
        return [B.PointAnswer(1.0, 'microSv/hr', r.quantity, 'faa') for r in reqs]


def prof(i, year=2019):
    return fl.Profile(f'L{i}', year, 3, 1 + i % 27, 0, [fl.Waypoint(40, -70 + i * 0.01, 35000, 0), fl.Waypoint(45, -40, 35000, 60)])


def make(tmp_path, faa, full_seconds=0.0, asynchronous=True):
    be = B.DualBackend(B.OursBackend(DATA), faa, B.DiscrepancyStore(tmp_path / 's.sqlite'), asynchronous=asynchronous,
                       redo_full_seconds=full_seconds, state_path=tmp_path / 'q.json')
    be.batch_seconds = 0.05
    return be


def test_redo_sampled_by_hash_and_repeatable(tmp_path):
    be = make(tmp_path, FakeFaa(0), asynchronous=False)
    for i in range(200):
        be.flight(prof(i), redo=True)
    first = be.redo_queued
    assert be.redo_seen == 200 and 8 <= first <= 35          # about 1 in 10
    for i in range(200):                                      # the same requests again: the same choice
        be.flight(prof(i), redo=True)
    assert be.redo_queued == 2 * first
    for i in range(20):                                       # live requests: every one compared
        be.flight(prof(1000 + i))
    assert be.store.stats()[0]['compared'] == 2 * first + 20


def test_redo_all_in_first_hour_of_a_version(tmp_path):
    be = make(tmp_path, FakeFaa(0), full_seconds=3600, asynchronous=False)
    assert be.redo_full()
    for i in range(30):
        be.flight(prof(i), redo=True)
    assert be.redo_queued == 30
    be2 = make(tmp_path, FakeFaa(0), full_seconds=3600, asynchronous=False)   # a restart within the hour keeps the start
    assert abs(be2.version_since - be.version_since) < 1e-6 and be2.redo_full()


def test_live_before_redo_and_pending_counts_down(tmp_path):
    gate = threading.Event()
    faa = FakeFaa(0.02, gate)
    be = make(tmp_path, faa, full_seconds=3600)              # all redo compared, to have a known count
    for i in range(5):
        be.flight(prof(i), redo=True)
    for i in range(5):
        be.flight(prof(100 + i))
    time.sleep(0.2)
    assert be.pending() == 10 and be.pending_redo() == 5 and be.oldest_age_s() >= 0.1
    gate.set()
    seen = []
    t0 = time.time()
    while be.pending() and time.time() - t0 < 10:
        seen.append(be.pending()); time.sleep(0.005)
    assert be.pending() == 0 and be.oldest_age_s() == 0
    assert len(set(seen)) >= 5                                # it went down item by item, not all at once
    rows = be.store.list(table='comparisons', limit=100)
    names = [r['conditions']['flight'] for r in sorted(rows, key=lambda r: r['id'])]
    live = {f'L{100 + i}' for i in range(5)}
    assert names[0] == 'L0'                                   # the redo flight already taken when the gate opened
    assert set(names[1:6]) == live                            # then every live one
    assert set(names[6:]) == {'L1', 'L2', 'L3', 'L4'}         # the rest of the redo last


def test_stop_reports_what_it_dropped(tmp_path):
    gate = threading.Event()
    be = make(tmp_path, FakeFaa(0, gate), full_seconds=3600)
    for i in range(7):
        be.flight(prof(i))
    time.sleep(0.1)
    be._save_state()                                          # what the SIGTERM handler does
    st = json.loads((tmp_path / 'q.json').read_text())
    assert st['waiting'] == 7
    be2 = make(tmp_path, FakeFaa(0), full_seconds=3600, asynchronous=False)
    assert be2.dropped_last_restart == 7
    gate.set()
