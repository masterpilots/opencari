"""One interface for a host application, two backends, and a dual mode that checks one against the other.

    backend = make_backend()                      # from OPENCARI_MODE: ours | faa | dual (default dual)
    ans = backend.point(PointRequest(lat=45, lon=-70, alt_ft=37000, year=2026, month=3))
    ans.value, ans.unit, ans.source                # microSv/h, 'ours'

Modes
  ours   our engine only (opencari.Engine)
  faa    the FAA executable only (opencari.faabin), slow (seconds per call), for checks
  dual   our engine answers; the FAA executable is run as well (synchronously, or in a
         background thread that batches points) and every answer is compared; a comparison
         whose relative difference exceeds the tolerance is recorded as the tuple
         (ours, faa, conditions) in the discrepancy store for later study.

The store is a SQLite file (OPENCARI_STORE, default ./opencari-discrepancies.sqlite) with the
tables `discrepancies` (one row per out-of-tolerance comparison) and `stats` (counts per day).
`DualBackend.sample` keeps only one in N comparisons when the FAA side would be too slow.
"""
from __future__ import annotations

import collections
import dataclasses
import datetime as dt
import hashlib
import itertools
import json
import os
import pathlib
import queue
import sqlite3
import threading
import time
from typing import Optional

from . import __version__
from .engine import Engine, Overrides, Result
from . import faabin
from . import flight as fl

DEFAULT_TOLERANCE = 0.02        # 2 % relative; the engine's own validation is within 0.2 % at cruise
FAA_FIRST_MONTH = (1958, 1)     # the program has no solar modulation before this: no reference for earlier dates


@dataclasses.dataclass
class PointRequest:
    lat: float
    lon: float
    year: int
    month: int
    day: int = 0
    hour: int = 0                      # CARI hour code (0 average, 1..24 = UT hour + 1)
    alt_ft: Optional[float] = None
    alt_km: Optional[float] = None
    depth: Optional[float] = None      # g/cm2
    quantity: str = 'E103'
    particle: int = 0
    kp: Optional[float] = None
    rv: Optional[float] = None
    forbush: Optional[float] = None
    faa_maps: bool = False             # the program's cutoff grids only (held at 2010); see METHODS section 2a
    mode: str = 'current'              # 'current' or 'faa' (full compatibility with the program: Engine(compat='faa'))
    storm_form: str = 'program'        # see engine.Overrides
    map_1980: str = 'program'
    kp_record: str = 'program'

    def overrides(self) -> Overrides:
        return Overrides(kp=self.kp, rv=self.rv, forbush=self.forbush, faa_maps=self.faa_maps,
                         storm_form=self.storm_form, map_1980=self.map_1980, kp_record=self.kp_record)

    def conditions(self) -> dict:
        return {k: v for k, v in dataclasses.asdict(self).items() if v is not None}

    def has_reference(self) -> bool:
        """Whether the FAA program can answer this request (dates from 1958/01)."""
        return (self.year, max(self.month, 1)) >= FAA_FIRST_MONTH

    def faa_point(self) -> faabin.FaaPoint:
        if self.alt_ft is not None:
            unit, alt = 'F', self.alt_ft
        elif self.alt_km is not None:
            unit, alt = 'K', self.alt_km
        elif self.depth is not None:
            unit, alt = 'G', self.depth
        else:
            raise ValueError('one of alt_ft, alt_km, depth is required')
        return faabin.FaaPoint(self.lat, self.lon, alt, unit, self.year, self.month, self.day, self.hour,
                               self.quantity, self.particle)


@dataclasses.dataclass
class PointAnswer:
    value: float
    unit: str
    quantity: str
    source: str                        # 'ours' | 'faa'
    detail: Optional[Result] = None    # our engine's full result when source == 'ours'
    faa_sigma: Optional[float] = None


@dataclasses.dataclass
class FlightAnswer:
    dose: float
    unit: str
    quantity: str
    source: str
    result: Optional[fl.FlightResult] = None


# ---------------------------------------------------------------------------------------- backends
class OursBackend:
    name = 'ours'

    def __init__(self, data_dir, **engine_kw):
        self.engine = Engine(data_dir, **engine_kw)
        self._data_dir, self._engine_kw, self._faa = data_dir, engine_kw, None
        self.version = __version__

    def engine_for(self, mode: str = 'current') -> Engine:
        """The engine for a mode: 'faa' = full compatibility with the program (built on first use)."""
        if mode == 'faa':
            if self._faa is None:
                kw = {k: v for k, v in self._engine_kw.items() if k not in ('open_cutoffs', 'compat')}
                self._faa = Engine(self._data_dir, compat='faa', **kw)
            return self._faa
        if mode not in (None, 'current'):
            raise ValueError("mode must be 'current' or 'faa'")
        return self.engine

    def points(self, reqs: list[PointRequest]) -> list[PointAnswer]:
        out = []
        for r in reqs:
            kw = dict(year=r.year, month=r.month, day=r.day, hour=r.hour, quantity=r.quantity, particle=r.particle,
                      overrides=r.overrides())
            eng = self.engine_for(r.mode)
            if r.alt_ft is not None:
                res = eng.dose_rate(r.lat, r.lon, alt_ft=r.alt_ft, **kw)
            elif r.alt_km is not None:
                res = eng.dose_rate(r.lat, r.lon, alt_km=r.alt_km, **kw)
            else:
                res = eng.dose_rate(r.lat, r.lon, depth=r.depth, **kw)
            out.append(PointAnswer(float(res.value), res.unit, res.quantity, "ours", detail=res))
        return out

    def point(self, r: PointRequest) -> PointAnswer:
        return self.points([r])[0]

    def flight(self, prof: fl.Profile, quantity='E103', particle=0, overrides: Overrides | None = None,
               mode: str = 'current') -> FlightAnswer:
        res = fl.integrate_profile(self.engine_for(mode), prof, quantity=quantity, particle=particle, overrides=overrides)
        return FlightAnswer(float(res.dose), res.unit, res.quantity, 'ours', result=res)


class FaaBackend:
    name = 'faa'

    def __init__(self, run_dir=None):
        self.bin = faabin.FaaBinary(run_dir)
        self.version = 'CARI-7A ' + self.bin.version

    def points(self, reqs: list[PointRequest]) -> list[PointAnswer]:
        # the program's FROMUSER overrides apply to the whole run: group by overrides
        groups: dict[tuple, list[int]] = {}
        for i, r in enumerate(reqs):
            groups.setdefault((r.kp, r.rv, r.forbush), []).append(i)
        out: list[Optional[PointAnswer]] = [None] * len(reqs)
        for (kp, rv, forbush), idx in groups.items():
            res = self.bin.run_points([reqs[i].faa_point() for i in idx], kp=kp, rv=rv, forbush=forbush)
            for i, x in zip(idx, res):
                out[i] = (PointAnswer(x.value, x.unit, x.quantity, 'faa', faa_sigma=x.sigma) if x
                          else PointAnswer(float('nan'), '', reqs[i].quantity, 'faa'))
        return out  # type: ignore[return-value]

    def point(self, r: PointRequest) -> PointAnswer:
        return self.points([r])[0]

    def flight(self, prof: fl.Profile, quantity='E103', particle=0, overrides: Overrides | None = None,
               stride: int = 1) -> FlightAnswer:
        """DEG-style total from the program: one LOC point per `stride` minutes, mid-minute, summed."""
        reqs = flight_point_requests(prof, quantity, particle, overrides, stride)
        ans = self.points(reqs)
        dose = sum(a.value for a in ans) * stride / 60.0
        return FlightAnswer(dose, ans[0].unit if ans else '', quantity, 'faa')


def flight_point_requests(prof: fl.Profile, quantity, particle, overrides, stride) -> list[PointRequest]:
    """The sample points of a profile as point requests (same geometry as integrate_profile)."""
    o = overrides or Overrides()
    reqs = []
    for t, lat, lon, alt_ft, (y, m, d, h) in fl.sample_profile(prof, stride):
        reqs.append(PointRequest(lat, lon, y, m, d, h, alt_ft=alt_ft, quantity=quantity, particle=particle,
                                 kp=o.kp, rv=o.rv, forbush=o.forbush, faa_maps=o.faa_maps))
    return reqs


# ------------------------------------------------------------------------------------------- store
COMPARISON_DAYS = int(os.environ.get('OPENCARI_COMPARISON_DAYS', '30'))   # every comparison is kept this long (table comparisons); discrepancies and stats forever
VACUUM_DAYS = 7


def compact_conditions(cond: dict) -> dict:
    """The few fields of a comparison worth keeping for 30 days: place, altitude, date, hour, quantity (points);
    flight name, date, hour, minutes, stride (flights). The full conditions stay with the discrepancies."""
    if 'waypoints' in cond:                                   # flight
        wps = cond.get('waypoints') or []
        return {k: cond[k] for k in ('flight', 'origin', 'destination', 'date', 'quantity', 'stride_min') if cond.get(k) not in (None, '')} | \
               {'ut_hour': (cond['hour'] - 1) if cond.get('hour') else None, 'minutes': round(wps[-1]['t_min']) if wps else None}
    out = {k: cond[k] for k in ('lat', 'lon', 'alt_ft', 'alt_km', 'depth', 'quantity', 'particle') if cond.get(k) is not None}
    out['date'] = f"{cond.get('year', 0):04d}/{cond.get('month', 0):02d}/{cond.get('day', 0):02d}"
    out['ut_hour'] = (cond['hour'] - 1) if cond.get('hour') else None
    return out


class DiscrepancyStore:
    """SQLite store of the dual mode: `comparisons` (every comparison, 30 days), `discrepancies` (those above
    tolerance, kept), `stats` (per-day counts, kept). Writes happen only in the comparison thread; a failed write
    is counted (`failures`), never raised to a request."""

    def __init__(self, path=None):
        self.path = pathlib.Path(path or os.environ.get('OPENCARI_STORE', 'opencari-discrepancies.sqlite'))
        self.lock = threading.Lock()
        self.failures = 0
        self.last_failure = ''
        self.last_maintenance = 0.0
        with self._conn() as c:
            c.execute('''CREATE TABLE IF NOT EXISTS discrepancies (
                id INTEGER PRIMARY KEY, ts TEXT, kind TEXT, ours REAL, faa REAL, rel REAL, tolerance REAL,
                conditions TEXT, ours_version TEXT, faa_version TEXT)''')
            c.execute('''CREATE TABLE IF NOT EXISTS stats (
                day TEXT PRIMARY KEY, compared INTEGER, above INTEGER, sum_abs_rel REAL, max_abs_rel REAL)''')
            cols = [r[1] for r in c.execute('PRAGMA table_info(stats)')]
            if 'no_reference' not in cols:          # requests the program cannot answer (before 1958): counted, never a discrepancy
                c.execute('ALTER TABLE stats ADD COLUMN no_reference INTEGER NOT NULL DEFAULT 0')
            c.execute('''CREATE TABLE IF NOT EXISTS comparisons (
                id INTEGER PRIMARY KEY, ts TEXT, kind TEXT, quantity TEXT, ours REAL, faa REAL, rel REAL,
                conditions TEXT, ours_version TEXT, faa_version TEXT)''')
            c.execute('CREATE INDEX IF NOT EXISTS comparisons_ts ON comparisons (ts)')
            c.execute('CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT)')
            # how much the current-field cutoff grids change each sampled answer against the program's grids (METHODS 2a)
            c.execute('''CREATE TABLE IF NOT EXISTS map_effect (
                id INTEGER PRIMARY KEY, ts TEXT, kind TEXT, quantity TEXT, current REAL, faa_maps REAL, rel REAL,
                cutoff_source TEXT, conditions TEXT, ours_version TEXT)''')
            c.execute('CREATE INDEX IF NOT EXISTS map_effect_ts ON map_effect (ts)')

    def _conn(self):
        return sqlite3.connect(self.path, timeout=5.0)

    def record(self, kind: str, ours: float, faa: float, tolerance: float, conditions: dict,
               ours_version: str, faa_version: str) -> bool | None:
        """Store one comparison; True/False = above tolerance or not, None = the write failed (counted)."""
        rel = (ours / faa - 1.0) if faa else float('inf')
        above = not (abs(rel) <= tolerance)
        now = dt.datetime.now(dt.timezone.utc)
        try:
            with self.lock, self._conn() as c:
                day = now.strftime('%Y-%m-%d')
                row = c.execute('SELECT compared, above, sum_abs_rel, max_abs_rel FROM stats WHERE day=?', (day,)).fetchone()
                if row:
                    c.execute('UPDATE stats SET compared=?, above=?, sum_abs_rel=?, max_abs_rel=? WHERE day=?',
                              (row[0] + 1, row[1] + int(above), row[2] + abs(rel), max(row[3], abs(rel)), day))
                else:
                    c.execute('INSERT INTO stats (day, compared, above, sum_abs_rel, max_abs_rel) VALUES (?,?,?,?,?)', (day, 1, int(above), abs(rel), abs(rel)))
                ts = now.isoformat(timespec='seconds')
                c.execute('INSERT INTO comparisons (ts, kind, quantity, ours, faa, rel, conditions, ours_version, faa_version) '
                          'VALUES (?,?,?,?,?,?,?,?,?)',
                          (ts, kind, conditions.get('quantity', 'E103'), ours, faa, rel,
                           json.dumps(compact_conditions(conditions), sort_keys=True, separators=(',', ':')), ours_version, faa_version))
                if above:
                    c.execute('INSERT INTO discrepancies (ts, kind, ours, faa, rel, tolerance, conditions, ours_version, faa_version) '
                              'VALUES (?,?,?,?,?,?,?,?,?)',
                              (ts, kind, ours, faa, rel, tolerance, json.dumps(conditions, sort_keys=True), ours_version, faa_version))
        except Exception as e:                       # disk full, locked, read-only: count it and go on
            self.failures += 1
            self.last_failure = f'{now.isoformat(timespec="seconds")}: {type(e).__name__}: {e}'
            return None
        return above

    def maintain(self, now: dt.datetime | None = None, force: bool = False) -> dict | None:
        """Once a day (called from the comparison thread): delete comparisons older than COMPARISON_DAYS; VACUUM once
        in VACUUM_DAYS. Returns what it did, or None when it was not due."""
        now = now or dt.datetime.now(dt.timezone.utc)
        if not force and time.time() - self.last_maintenance < 86400:
            return None
        self.last_maintenance = time.time()
        done = {'deleted': 0, 'vacuum': False}
        try:
            cutoff = (now - dt.timedelta(days=COMPARISON_DAYS)).isoformat(timespec='seconds')
            with self.lock, self._conn() as c:
                done['deleted'] = c.execute('DELETE FROM comparisons WHERE ts < ?', (cutoff,)).rowcount
                last = c.execute("SELECT value FROM meta WHERE key='last_vacuum'").fetchone()
                due = not last or (now - dt.datetime.fromisoformat(last[0])).days >= VACUUM_DAYS
                if due:
                    c.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('last_vacuum', ?)", (now.isoformat(timespec='seconds'),))
            if due:
                with self.lock:
                    conn = self._conn()
                    try:
                        conn.execute('VACUUM')
                    finally:
                        conn.close()
                done['vacuum'] = True
        except Exception as e:
            self.failures += 1
            self.last_failure = f'{now.isoformat(timespec="seconds")}: maintenance {type(e).__name__}: {e}'
        return done

    def note_no_reference(self, n: int = 1):
        """Count n requests that had no FAA reference (dates before 1958) in today's stats row; not a failure."""
        if n <= 0:
            return
        now = dt.datetime.now(dt.timezone.utc)
        try:
            with self.lock, self._conn() as c:
                day = now.strftime('%Y-%m-%d')
                if c.execute('SELECT 1 FROM stats WHERE day=?', (day,)).fetchone():
                    c.execute('UPDATE stats SET no_reference=no_reference+? WHERE day=?', (n, day))
                else:
                    c.execute('INSERT INTO stats (day, compared, above, sum_abs_rel, max_abs_rel, no_reference) VALUES (?,0,0,0,0,?)', (day, n))
        except Exception as e:
            self.failures += 1
            self.last_failure = f'{now.isoformat(timespec="seconds")}: {type(e).__name__}: {e}'

    def record_map_effect(self, kind: str, current: float, faa_maps: float, cutoff_source: str, conditions: dict,
                          ours_version: str):
        """Store the change the current-field grids make to one answer (current / program's grids - 1); failures counted."""
        rel = (current / faa_maps - 1.0) if faa_maps else float('inf')
        now = dt.datetime.now(dt.timezone.utc)
        try:
            with self.lock, self._conn() as c:
                c.execute('INSERT INTO map_effect (ts, kind, quantity, current, faa_maps, rel, cutoff_source, conditions, ours_version) '
                          'VALUES (?,?,?,?,?,?,?,?,?)',
                          (now.isoformat(timespec='seconds'), kind, conditions.get('quantity', 'E103'), current, faa_maps, rel,
                           cutoff_source, json.dumps(compact_conditions(conditions), sort_keys=True, separators=(',', ':')),
                           ours_version))
        except Exception as e:
            self.failures += 1
            self.last_failure = f'{now.isoformat(timespec="seconds")}: {type(e).__name__}: {e}'
        return rel

    def map_effect_summary(self, since: str | None = None) -> dict:
        """Count, median, 95th percentile and maximum of |rel| in percent, by kind."""
        with self._conn() as c:
            q = 'SELECT kind, rel FROM map_effect' + (' WHERE ts >= ?' if since else '')
            rows = c.execute(q, ((since,) if since else ())).fetchall()
        out = {}
        for kind in sorted({k for k, _ in rows}):
            v = sorted(abs(r) * 100 for k, r in rows if k == kind)
            n = len(v)
            out[kind] = {'n': n, 'median_abs_pct': round(v[n // 2], 3), 'p95_abs_pct': round(v[min(n - 1, int(0.95 * n))], 3),
                         'max_abs_pct': round(v[-1], 3)}
        return out

    def list(self, since: str | None = None, limit: int = 1000, table: str = 'discrepancies') -> list[dict]:
        if table not in ('discrepancies', 'comparisons', 'map_effect'):
            raise ValueError('table must be discrepancies, comparisons or map_effect')
        with self._conn() as c:
            c.row_factory = sqlite3.Row
            q = f'SELECT * FROM {table}' + (' WHERE ts >= ?' if since else '') + ' ORDER BY id DESC LIMIT ?'
            rows = c.execute(q, ((since, limit) if since else (limit,))).fetchall()
        out = []
        for r in rows:
            d = dict(r)
            d['conditions'] = json.loads(d['conditions'])
            out.append(d)
        return out

    def stats(self) -> list[dict]:
        with self._conn() as c:
            c.row_factory = sqlite3.Row
            return [dict(r) for r in c.execute('SELECT * FROM stats ORDER BY day DESC LIMIT 400')]

    def counts(self) -> dict:
        """Row counts and the file size (for /health)."""
        with self._conn() as c:
            n = {t: c.execute(f'SELECT COUNT(*) FROM {t}').fetchone()[0] for t in ('comparisons', 'discrepancies', 'stats', 'map_effect')}
        n['bytes'] = self.path.stat().st_size if self.path.exists() else 0
        return n


# -------------------------------------------------------------------------------------------- dual
class DualBackend:
    """Our engine answers; the FAA program is run too and the two are compared."""
    name = 'dual'

    def __init__(self, ours: OursBackend, faa: FaaBackend, store: DiscrepancyStore, tolerance: float = DEFAULT_TOLERANCE,
                 asynchronous: bool = True, sample: int = 1, batch_seconds: float = 2.0, flight_stride: int = 5,
                 redo_sample: int = 10, redo_full_seconds: float = 3600.0, state_path=None):
        self.ours, self.faa, self.store = ours, faa, store
        self.tolerance = tolerance
        self.sample = max(1, int(sample))
        self.flight_stride = max(1, int(flight_stride))
        self.asynchronous = asynchronous
        self.version = ours.version
        self._n = 0
        # two queues in one: live requests (priority 0) are always served before redo requests (priority 1);
        # within each, first in first out (11 Dec 2026)
        self._q: queue.PriorityQueue = queue.PriorityQueue()
        self._seq = itertools.count()
        self._lock = threading.Lock()
        self._waiting: collections.OrderedDict = collections.OrderedDict()   # seq -> (enqueued at, priority), oldest first
        self.batch_seconds = batch_seconds
        self.errors = 0
        self.last_error = ''
        self.no_reference = 0          # requests skipped because the program has no data for the date (before 1958)
        # redo requests (the site's recompute of stored legs, marked "redo": true): 1 in redo_sample compared, chosen by
        # a hash of the request so a retry makes the same choice; all of them in the first redo_full_seconds after the
        # engine version changes
        self.redo_sample = max(1, int(redo_sample))
        self.redo_full_seconds = float(redo_full_seconds)
        self.redo_seen = 0
        self.redo_queued = 0
        self.state_path = pathlib.Path(state_path or os.environ.get('OPENCARI_QUEUE_STATE', 'opencari-queue-state.json'))
        self.started_at = time.time()
        st = self._read_state()
        if st.get('version') == self.version and st.get('version_since'):
            self.version_since = float(st['version_since'])
        else:
            self.version_since = self.started_at        # a new engine version (or no state yet): compare every redo for an hour
        self.dropped_last_restart = int(st.get('waiting', 0) or 0)   # queued items the last stop threw away (as of its last save)
        self.last_stop_saved_at = st.get('saved_at')
        self._save_state()
        if asynchronous:
            self._thread = threading.Thread(target=self._worker, name='opencari-dual', daemon=True)
            self._thread.start()
            threading.Thread(target=self._saver, name='opencari-queue-state', daemon=True).start()

    # queue bookkeeping
    def _read_state(self) -> dict:
        try:
            return json.loads(self.state_path.read_text())
        except Exception:
            return {}

    def _save_state(self):
        try:
            tmp = self.state_path.with_suffix('.tmp')
            tmp.write_text(json.dumps({'version': self.version, 'version_since': self.version_since, 'waiting': self.pending(),
                                       'waiting_redo': self.pending_redo(), 'saved_at': time.time()}))
            tmp.replace(self.state_path)
        except Exception:
            pass

    def _saver(self):
        while True:
            time.sleep(10)
            self._save_state()

    def _enqueue(self, kind, item, redo=False):
        prio = 1 if redo else 0
        with self._lock:
            seq = next(self._seq)
            self._waiting[seq] = (time.time(), prio)
        self._q.put((prio, seq, kind, item))

    def _done(self, seq):
        with self._lock:
            self._waiting.pop(seq, None)

    def redo_full(self) -> bool:
        return time.time() - self.version_since < self.redo_full_seconds

    def _redo_take(self, key: str) -> bool:
        """For a redo request: compare it? All of them in the first hour of a new engine version, else 1 in redo_sample
        chosen by the request's SHA-256 (a retry of the same request makes the same choice)."""
        self.redo_seen += 1
        take = self.redo_full() or int(hashlib.sha256(key.encode()).hexdigest()[:8], 16) % self.redo_sample == 0
        if take:
            self.redo_queued += 1
        return take

    def pending_redo(self) -> int:
        with self._lock:
            return sum(1 for _, p in self._waiting.values() if p == 1)

    def oldest_age_s(self, live_only: bool = False):
        now = time.time()
        with self._lock:
            for t0, p in self._waiting.values():
                if not live_only or p == 0:
                    return round(now - t0, 1)
        return 0

    def _past_table(self, year: int, month: int) -> bool:
        """A month after the program's own potential table: ours is an open estimate there and the program only
        repeats its last month, so there is nothing to compare (METHODS section 1c); counted as no reference."""
        hp = getattr(getattr(getattr(self.ours, 'engine', None), 'spec', None), 'hp', None)
        if hp is None or not hasattr(hp, 'latest_table'):
            return False
        return (year, max(month, 1)) > hp.latest_table()

    # points
    def points(self, reqs: list[PointRequest], redo: bool = False) -> list[PointAnswer]:
        ans = self.ours.points(reqs)
        chosen = []
        skipped = 0
        for r, a in zip(reqs, ans):
            self._n += 1
            if self._n % self.sample == 0:
                if r.has_reference() and not self._past_table(r.year, r.month):
                    v = a.value
                    src = getattr(a.detail, 'cutoff_source', 'faa-grid')
                    if not r.faa_maps and src in ('open-computed', 'open-forecast'):
                        # the program holds its 2010 grid: compare it with ours on the same grids (METHODS section 2a)
                        v = self.ours.points([dataclasses.replace(r, faa_maps=True)])[0].value
                        self.store.record_map_effect('point', a.value, v, src, r.conditions(), self.ours.version)
                    if not redo or self._redo_take('point:' + json.dumps(r.conditions(), sort_keys=True, default=str)):
                        chosen.append((r, v))
                else:
                    skipped += 1
        if skipped:
            self.no_reference += skipped
            self.store.note_no_reference(skipped)
        if chosen:
            if self.asynchronous:
                for item in chosen:
                    self._enqueue('point', item, redo)
            else:
                self._compare_points(chosen)
        return ans

    def point(self, r: PointRequest, redo: bool = False) -> PointAnswer:
        return self.points([r], redo)[0]

    def flight(self, prof: fl.Profile, quantity='E103', particle=0, overrides: Overrides | None = None,
               redo: bool = False, mode: str = 'current') -> FlightAnswer:
        a = self.ours.flight(prof, quantity, particle, overrides, mode=mode)
        # same-stride totals on both sides so the comparison is of the physics, not the sampling
        reqs = flight_point_requests(prof, quantity, particle, overrides, self.flight_stride)
        if not all(r.has_reference() and not self._past_table(r.year, r.month) for r in reqs):
            # a flight touching dates before 1958, or after the program's table (open estimates): no reference
            self.no_reference += 1
            self.store.note_no_reference(1)
            return a
        src = getattr(a.result, 'cutoff_source', 'faa-grid') if getattr(a, 'result', None) is not None else 'faa-grid'
        open_reqs = reqs
        reqs = [dataclasses.replace(q, faa_maps=True) for q in reqs]      # the program's grids (METHODS section 2a)
        ours_stride = sum(x.value for x in self.ours.points(reqs)) * self.flight_stride / 60.0
        if src in ('open-computed', 'open-forecast') and not (overrides and overrides.faa_maps):
            cur = sum(x.value for x in self.ours.points(open_reqs)) * self.flight_stride / 60.0
            self.store.record_map_effect('flight', cur, ours_stride, src,
                                         {'flight': prof.name, 'origin': prof.origin, 'destination': prof.destination,
                                          'date': f'{prof.year:04d}/{prof.month:02d}/{prof.day:02d}', 'quantity': quantity},
                                         self.ours.version)
        cond = {'flight': prof.name, 'origin': prof.origin, 'destination': prof.destination,
                'date': f'{prof.year:04d}/{prof.month:02d}/{prof.day:02d}', 'hour': prof.hour,
                'quantity': quantity, 'particle': particle, 'stride_min': self.flight_stride,
                'waypoints': [dataclasses.asdict(w) for w in prof.waypoints], 'ours_full': a.dose}
        item = (reqs, ours_stride, cond)
        if redo and not self._redo_take('flight:' + json.dumps({'p': dataclasses.asdict(prof), 'q': quantity, 'pa': particle,
                                                                 'o': dataclasses.asdict(overrides) if overrides else None},
                                                                sort_keys=True, default=str)):
            return a
        if self.asynchronous:
            self._enqueue('flight', item, redo)
        else:
            self._compare_flight(item)
        return a

    # comparison
    def _compare_points(self, items):
        reqs = [r for r, _ in items]
        try:
            faa = self.faa.points(reqs)
        except Exception as e:                       # the reference side must never break the answer
            self.errors += 1
            self.last_error = repr(e)
            return
        for (r, ours), f in zip(items, faa):
            if f is None or f.value != f.value:
                continue
            self.store.record('point', ours, f.value, self.tolerance, r.conditions(), self.ours.version, self.faa.version)

    def _compare_flight(self, item):
        reqs, ours_stride, cond = item
        try:
            faa = self.faa.points(reqs)
        except Exception as e:
            self.errors += 1
            self.last_error = repr(e)
            return
        vals = [f.value for f in faa if f is not None and f.value == f.value]
        if len(vals) != len(reqs):
            return
        faa_total = sum(vals) * self.flight_stride / 60.0
        self.store.record('flight', ours_stride, faa_total, self.tolerance, cond, self.ours.version, self.faa.version)

    def _worker(self):
        """One flight at a time, so a live request never waits behind a long run of redo flights; points that arrive
        together are compared in one run of the program (batch_seconds apart at most). An item leaves "pending" as
        soon as it is done."""
        held = None
        while True:
            entry = held or self._q.get()
            held = None
            prio, seq, kind, item = entry
            try:
                if kind == 'point':
                    batch = [(seq, item)]
                    t0 = time.time()
                    while time.time() - t0 < self.batch_seconds:
                        try:
                            nxt = self._q.get(timeout=self.batch_seconds)
                        except queue.Empty:
                            break
                        if nxt[2] == 'point' and nxt[0] == prio:
                            batch.append((nxt[1], nxt[3]))
                        else:
                            held = nxt
                            break
                    try:
                        self._compare_points([it for _, it in batch])
                    finally:
                        for s, _ in batch:
                            self._done(s)
                else:
                    try:
                        self._compare_flight(item)
                    finally:
                        self._done(seq)
                self.store.maintain()                   # no-op until a day has passed since the last one
            except Exception as e:                      # the worker must never die
                self.errors += 1
                self.last_error = repr(e)

    def pending(self) -> int:
        """Comparisons waiting or in progress, live and redo; each leaves the count as soon as it is done."""
        with self._lock:
            return len(self._waiting)

    def flush(self, timeout: float = 600.0):
        """Wait until the background comparisons are done (tests, shutdown)."""
        t0 = time.time()
        time.sleep(self.batch_seconds + 0.1)
        while self.pending() and time.time() - t0 < timeout:
            time.sleep(0.05)


# ----------------------------------------------------------------------------------------- factory
def make_backend(mode: str | None = None, data_dir=None, faa_run_dir=None, store_path=None, tolerance=None,
                 asynchronous: bool = True, sample: int | None = None):
    """Build the backend named by `mode` or OPENCARI_MODE (ours | faa | dual)."""
    mode = (mode or os.environ.get('OPENCARI_MODE', 'dual')).lower()
    data_dir = data_dir or os.environ.get('OPENCARI_DATA')
    if tolerance is None:
        tolerance = float(os.environ.get('OPENCARI_TOLERANCE', DEFAULT_TOLERANCE))
    if sample is None:
        sample = int(os.environ.get('OPENCARI_SAMPLE', '1'))
    if mode == 'ours':
        return OursBackend(data_dir)
    if mode == 'faa':
        return FaaBackend(faa_run_dir)
    if mode == 'dual':
        store = DiscrepancyStore(store_path)
        state = os.environ.get('OPENCARI_QUEUE_STATE') or store.path.with_name(store.path.stem + '-queue.json')
        return DualBackend(OursBackend(data_dir), FaaBackend(faa_run_dir), store,
                           tolerance=tolerance, asynchronous=asynchronous, sample=sample,
                           redo_sample=int(os.environ.get('OPENCARI_REDO_SAMPLE', '10')), state_path=state)
    raise ValueError(f'unknown mode {mode!r}')
