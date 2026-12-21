#!/usr/bin/env python3
"""Keep the Kp and Forbush feeds current (METHODS §1b). Run daily from any scheduler.

Writes to the feed folder only (OPENCARI_FEED_DIR, default <package>/data/feed): kp_feed.txt, forbush_feed.txt,
feed_status.json and the raw caches kp_gfz.json / oulu_hourly.json. The program's own files are never touched; the
engine reads them first and the feed only for later dates.

Kp: GFZ Helmholtz Centre for Geosciences, Potsdam, JSON web service (CC BY 4.0; Matzka et al. 2021,
    doi:10.1029/2020SW002641). One request for the last 40 days (nowcast + definitive), status per interval.
Forbush: Oulu neutron monitor (Sodankyla Geophysical Observatory, University of Oulu), hourly pressure-corrected count
    rate from the online query form, one request for the last 40 days; ratio = count / the calendar month's mean
    (full months: F; the running month: its mean so far, P = provisional, recomputed on every run). Hours with a count
    at or below half the month's median are gaps. Oulu's data terms allow research and public non-commercial use and
    ask commercial users to contact the station. The Forbush part is off by default and runs only with
    OPENCARI_FEED_FORBUSH=1. Whoever sets it accepts Oulu's terms for their own use: research, education and public
    non-commercial services without more; commercial use only with the station's agreement. A commercial service
    leaves it off (the engine then reports no Forbush correction past the FAA file's last date, with a warning).
    The script prints the terms every time it runs with the switch on (docs/PROVENANCE.md).

Polite by design: one request per source per run, a User-Agent naming the project, 60 s timeouts, no retries
inside a run (the next day's run catches up: the window is 40 days).
"""
import datetime as dt
import json
import os
import pathlib
import sys
import urllib.error
import urllib.parse
import urllib.request

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from opencari import spaceweather as sw          # noqa: E402

UA = 'opencari feed/0.2 (+https://github.com/masterpilots/opencari)'
WINDOW_DAYS = int(os.environ.get('OPENCARI_FEED_WINDOW', '40'))
FULL_MONTH_HOURS = 600                 # a month with fewer hours of data is kept provisional (P)
GFZ_URL = 'https://kp.gfz.de/app/json/'
OULU_URL = 'https://cosmicrays.oulu.fi/webform/onlinequery.cgi'


def get(url: str, params: dict | None = None, timeout: float = 60.0) -> str:
    if params:
        url = url + '?' + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={'User-Agent': UA, 'Accept': '*/*'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode('utf-8', errors='replace')


def load_json(path: pathlib.Path, default):
    return json.loads(path.read_text()) if path.exists() else default


# ------------------------------------------------------------------------------------------------ Kp (GFZ)
def update_kp(feed: pathlib.Path, now: dt.datetime, status: dict, since: dt.datetime | None = None):
    cache_path = feed / 'kp_gfz.json'
    cache = load_json(cache_path, {})              # 'YYYYMMDD' -> {'kp': [8 floats], 'status': [8 'D'|'N']}
    start = (since or now - dt.timedelta(days=WINDOW_DAYS)).strftime('%Y-%m-%dT00:00:00Z')
    end = now.strftime('%Y-%m-%dT23:59:59Z')
    text = get(GFZ_URL, {'start': start, 'end': end, 'index': 'Kp', 'status': 'all'})
    j = json.loads(text)
    kps, times, sts = j.get('Kp', []), j.get('datetime', []), j.get('status', [])
    n = 0
    for k, t, s in zip(kps, times, sts if sts else ['def'] * len(kps)):
        day = t[:10].replace('-', '')
        slot = int(t[11:13]) // 3
        rec = cache.setdefault(day, {'kp': [-1.0] * 8, 'status': ['N'] * 8})
        if k is None or k < 0:
            continue
        rec['kp'][slot] = float(k)
        rec['status'][slot] = 'D' if str(s).lower().startswith('def') else 'N'
        n += 1
    cache_path.write_text(json.dumps(cache, sort_keys=True))
    lines = ['# Kp per 3-hour UT slot, decimal with thirds (3.333 = 3+), -1 missing; S = D definitive, N nowcast.',
             '# Source: GFZ Helmholtz Centre for Geosciences, Potsdam, https://kp.gfz.de (CC BY 4.0); Matzka et al. (2021),',
             '#   doi:10.1029/2020SW002641. Written by tools/spaceweather_update.py; the program\'s KP_INDEX.TXT is read first.',
             '# YYYYMMDD k0 k1 k2 k3 k4 k5 k6 k7 S']
    for day in sorted(cache):
        rec = cache[day]
        flag = 'D' if all(s == 'D' for s, k in zip(rec['status'], rec['kp']) if k >= 0) and any(k >= 0 for k in rec['kp']) else 'N'
        lines.append(f'{day} ' + ' '.join(f'{k:.3f}' for k in rec['kp']) + f' {flag}')
    (feed / 'kp_feed.txt').write_text('\n'.join(lines) + '\n')
    last_def = max((d for d, r in cache.items() if any(k >= 0 for k in r['kp'])
                    and all(s == 'D' for s, k in zip(r['status'], r['kp']) if k >= 0)), default=None)
    status['kp'] = {'fetched_at': now.isoformat(timespec='seconds'), 'intervals': n, 'days_in_feed': len(cache),
                    'last_day': max(cache) if cache else None, 'last_definitive_day': last_def, 'source': 'GFZ kp.gfz.de (CC BY 4.0)'}


# ------------------------------------------------------------------------------------------------ Forbush (Oulu)
OULU_TERMS = ("Forbush feed ON: this fetches Sodankyla Geophysical Observatory (University of Oulu) neutron-monitor data "
              "from https://cosmicrays.oulu.fi. Oulu's terms: research, education and public non-commercial services; "
              "for commercial use contact the station manager first. Acknowledge the observatory and the web site in "
              "any use. By enabling OPENCARI_FEED_FORBUSH=1 you accept these terms for your own use.")


def update_forbush(feed: pathlib.Path, now: dt.datetime, status: dict, since: dt.datetime | None = None):
    cache_path = feed / 'oulu_hourly.json'
    cache = load_json(cache_path, {})              # 'YYYYMMDDHH' -> corrected count rate (cts/min)
    start = since or now - dt.timedelta(days=WINDOW_DAYS)
    text = get(OULU_URL, {'station': 'OULU', 'startday': f'{start.day:02d}', 'startmonth': f'{start.month:02d}',
                          'startyear': f'{start.year}', 'starttime': '00:00', 'endday': f'{now.day:02d}',
                          'endmonth': f'{now.month:02d}', 'endyear': f'{now.year}', 'endtime': '23:00',
                          'resolution': '60', 'outputmode': 'csv', 'senddata': 'on'}, timeout=120.0)
    n = 0
    for line in text.splitlines():
        if not line[:2].isdigit():
            continue
        p = line.split(',')
        if len(p) < 4:
            continue
        ts, cor = p[0], p[3]
        key = ts[:4] + ts[5:7] + ts[8:10] + ts[11:13]
        try:
            cache[key] = float(cor) if cor else 0.0
        except ValueError:
            cache[key] = 0.0
        n += 1
    cache_path.write_text(json.dumps(cache, sort_keys=True))
    # ratios: per calendar month, mean of the hours above half the month's median; the running month is provisional
    months = {}
    for k, v in cache.items():
        months.setdefault(k[:6], {})[k] = v
    this_month = now.strftime('%Y%m')
    lines = ['# Hourly Forbush factor: Oulu neutron monitor pressure-corrected count rate (cts/min) / the calendar month\'s mean;',
             '# F = full month, P = provisional (the running month\'s mean so far). count 0 = gap (factor 1 in the engine).',
             '# Source: Oulu NM, Sodankyla Geophysical Observatory, University of Oulu, https://cosmicrays.oulu.fi (acknowledge the',
             '#   observatory; commercial use with the station\'s permission). Written by tools/spaceweather_update.py; FORBUSH.DAT is read first.',
             '# YYYY MM DD HH count month_mean ratio F|P']
    for m in sorted(months):
        vals = sorted(v for v in months[m].values() if v > 0)
        if not vals:
            continue
        med = vals[len(vals) // 2]
        good = [v for v in vals if v > 0.5 * med]
        mean = sum(good) / len(good)
        flag = 'P' if m >= this_month or len(good) < FULL_MONTH_HOURS else 'F'
        for k in sorted(months[m]):
            v = months[m][k]
            ok = v > 0.5 * med
            lines.append(f'{k[:4]} {k[4:6]} {k[6:8]} {k[8:10]} {v if ok else 0:.0f} {mean:.1f} {v / mean if ok else 0:.4f} {flag}')
    (feed / 'forbush_feed.txt').write_text('\n'.join(lines) + '\n')
    status['forbush'] = {'fetched_at': now.isoformat(timespec='seconds'), 'hours': n, 'hours_in_feed': len(cache),
                         'last_hour': max(cache) if cache else None, 'source': 'Oulu NM cosmicrays.oulu.fi (permission pending)'}


GFZ_DEFINITIVE_URL = 'https://kp.gfz.de/app/files/Kp_ap_since_1932.txt'
DEFINITIVE_EVERY_DAYS = 7               # the definitive index is published about monthly; a weekly read is enough


def write_kp_definitive(text: str, feed: pathlib.Path) -> int:
    """kp_definitive.txt: one line per day, YYYYMMDD and eight Kp values (thirds), -1 where the slot is not yet
    definitive (last column D = 0 in GFZ's file). Used only with kp_record='definitive'. Returns the days written."""
    days: dict[str, list[float]] = {}
    for line in text.splitlines():
        if not line or line[0] == '#':
            continue
        p = line.split()
        if len(p) < 10 or not (p[0].isdigit() and p[1].isdigit() and p[2].isdigit()):
            continue
        try:
            ymd, slot, kp = p[0] + p[1] + p[2], int(float(p[3]) // 3), float(p[7])
        except ValueError:
            continue
        if 0 <= slot < 8:
            days.setdefault(ymd, [-1.0] * 8)[slot] = kp if p[9] == '1' else -1.0
    hdr = ['# GFZ definitive Kp, one line per day: YYYYMMDD and 8 three-hour values (-1: not yet definitive).',
           '# Source: GFZ Helmholtz Centre for Geosciences, Potsdam, https://kp.gfz.de (CC BY 4.0); Matzka et al. (2021),',
           '# Space Weather, doi:10.1029/2020SW002641. Used by the engine only with kp_record=\'definitive\'.']
    rows = [f'{d} ' + ' '.join(f'{v:.3f}' for v in vals) for d, vals in sorted(days.items()) if any(v >= 0 for v in vals)]
    tmp = feed / 'kp_definitive.txt.tmp'
    tmp.write_text('\n'.join(hdr + rows) + '\n')
    tmp.replace(feed / 'kp_definitive.txt')
    return len(rows)


def update_kp_definitive(feed: pathlib.Path, now: dt.datetime, status: dict, force: bool = False):
    last = status.get('kp_definitive', {}).get('fetched')
    if not force and last and (now - dt.datetime.fromisoformat(last)).days < DEFINITIVE_EVERY_DAYS \
            and (feed / 'kp_definitive.txt').exists():
        return
    n = write_kp_definitive(get(GFZ_DEFINITIVE_URL, timeout=120), feed)
    if n == 0:
        raise ValueError('no definitive Kp read from ' + GFZ_DEFINITIVE_URL)
    status['kp_definitive'] = {'fetched': now.isoformat(timespec='seconds'), 'days': n}


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description='update the Kp and Forbush feeds')
    ap.add_argument('--since', help='YYYY-MM-DD: fetch from this date instead of the last %d days (one-time backfill, '
                    'e.g. the day after the program\'s files end)' % WINDOW_DAYS)
    a = ap.parse_args(argv)
    since = dt.datetime.strptime(a.since, '%Y-%m-%d').replace(tzinfo=dt.timezone.utc) if a.since else None
    feed = sw.feed_dir()
    feed.mkdir(parents=True, exist_ok=True)
    now = dt.datetime.now(dt.timezone.utc)
    status = load_json(feed / 'feed_status.json', {})
    rc = 0
    try:
        update_kp(feed, now, status, since)
    except Exception as e:                      # one source failing must not stop the other
        status['kp_error'] = f'{now.isoformat(timespec="seconds")}: {type(e).__name__}: {e}'
        rc = 1
    else:
        status.pop('kp_error', None)
    try:
        update_kp_definitive(feed, now, status)
    except Exception as e:
        status['kp_definitive_error'] = f'{now.isoformat(timespec="seconds")}: {type(e).__name__}: {e}'
        rc = 1
    else:
        status.pop('kp_definitive_error', None)
    if os.environ.get('OPENCARI_FEED_FORBUSH', '0') == '1':
        print(OULU_TERMS, file=sys.stderr)
        try:
            update_forbush(feed, now, status, since)
        except Exception as e:
            status['forbush_error'] = f'{now.isoformat(timespec="seconds")}: {type(e).__name__}: {e}'
            rc = 1
        else:
            status.pop('forbush_error', None)
    else:
        status['forbush'] = {'disabled': 'OPENCARI_FEED_FORBUSH is not 1 (off by default: Oulu data terms are research, '
                                         'education and public non-commercial use; commercial use needs the station\'s agreement)'}
    (feed / 'feed_status.json').write_text(json.dumps(status, indent=1, sort_keys=True))
    print(json.dumps(status, indent=1, sort_keys=True))
    return rc


if __name__ == '__main__':
    sys.exit(main())
