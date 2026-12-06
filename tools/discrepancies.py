"""Summarize the dual-mode store: python3 tools/discrepancies.py [store.sqlite] [--since ISO] [--days 7,30]

Prints the per-day counts (table stats), the distribution of every comparison of the last 7 and 30 days (table
comparisons: n, median, p95, p99, max |rel| and the share above 2 %) by kind, quantity and altitude band, and the
recorded discrepancies (table discrepancies, kept forever)."""
import argparse, collections, datetime as dt, json, sqlite3, statistics, sys

ap = argparse.ArgumentParser()
ap.add_argument('store', nargs='?', default='opencari-discrepancies.sqlite')
ap.add_argument('--since', help='ISO date: discrepancies from this date (default: all)')
ap.add_argument('--days', default='7,30', help='windows for the comparison distribution (default 7,30)')
ap.add_argument('--tolerance', type=float, default=0.02)
a = ap.parse_args()
c = sqlite3.connect(a.store); c.row_factory = sqlite3.Row
tables = {r[0] for r in c.execute("SELECT name FROM sqlite_master WHERE type='table'")}

print('per day (compared, above tolerance, mean |rel|, max |rel|, no reference = dates before 1958, not failures):')
for r in c.execute('SELECT * FROM stats ORDER BY day DESC LIMIT 30'):
    print(f"  {r['day']}  {r['compared']:6d} {r['above']:5d}  {r['sum_abs_rel']/max(r['compared'],1):.4f}  {r['max_abs_rel']:.4f}  {r['no_reference'] if 'no_reference' in r.keys() else 0:5d}")


def band(kind, cond):
    if kind == 'flight':
        return 'flight'
    alt = cond.get('alt_ft')
    if alt is None:
        return 'other unit'
    for lo, hi, n in [(0, 10000, '< 10,000 ft'), (10000, 25000, '10–25 kft'), (25000, 45000, '25–45 kft'), (45000, 60001, '45–60 kft')]:
        if lo <= alt < hi:
            return n
    return '> 60 kft'


def dist(vals, tol):
    v = sorted(abs(x) for x in vals)
    q = lambda p: v[min(len(v) - 1, int(p * (len(v) - 1)))]
    return f"n={len(v):7d}  median {100*statistics.median(v):6.3f} %  p95 {100*q(0.95):6.3f} %  p99 {100*q(0.99):6.3f} %  max {100*v[-1]:7.3f} %  above {100*tol:.0f} %: {100*sum(x > tol for x in v)/len(v):5.2f} %"


if 'comparisons' in tables:
    now = dt.datetime.now(dt.timezone.utc)
    for days in [int(x) for x in a.days.split(',') if x.strip()]:
        since = (now - dt.timedelta(days=days)).isoformat(timespec='seconds')
        rows = [dict(x) for x in c.execute('SELECT kind, quantity, rel, conditions FROM comparisons WHERE ts >= ?', (since,))]
        print(f'\nevery comparison of the last {days} days: {len(rows)} rows')
        if not rows:
            continue
        print('  all           ' + dist([r['rel'] for r in rows], a.tolerance))
        groups = collections.defaultdict(list)
        for r in rows:
            cond = json.loads(r['conditions'])
            groups[('kind', r['kind'])].append(r['rel'])
            groups[('quantity', r['quantity'] or cond.get('quantity', 'E103'))].append(r['rel'])
            groups[('band', band(r['kind'], cond))].append(r['rel'])
        for g in ('kind', 'quantity', 'band'):
            for k in sorted(k for k in groups if k[0] == g):
                print(f'  {g:8s} {k[1]:13s} ' + dist(groups[k], a.tolerance))
else:
    print('\n(no comparisons table: a store from before 0.2.1)')

q = 'SELECT * FROM discrepancies' + (' WHERE ts >= ?' if a.since else '')
rows = [dict(x) for x in c.execute(q, ((a.since,) if a.since else ()))]
print(f'\n{len(rows)} recorded discrepancies (above tolerance, kept)' + (f' since {a.since}' if a.since else ''))
by = collections.defaultdict(list)
for r in rows:
    cond = json.loads(r['conditions'])
    by[(r['kind'], band(r['kind'], cond), cond.get('quantity', 'E103'))].append(r['rel'])
for k in sorted(by):
    v = by[k]; print(f"  {k}: n={len(v)} median rel {statistics.median(v):+.4f} max |rel| {max(abs(x) for x in v):.4f}")
