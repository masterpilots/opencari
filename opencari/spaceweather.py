"""Kp index (KP_INDEX/KP_INDEX.TXT, legacy NGDC format) and Forbush factors (FORBUSH/FORBUSH.DAT,
hourly neutron-monitor count rate relative to the monthly mean, Lantos 2005; AM-21/4 Eq. 1),
plus the feed files that continue them past the end of the program's data (data/feed/, written by
tools/spaceweather_update.py; METHODS §1b). The program's files are read first and never written;
a feed value is used only for a time after the last one in the program's file.

Conventions established against the FAA binary (findings F-HOUR, F-KP, F-FORBUSH):
* CARI hour code H1..H24 is UT hour 0..23 (H1 = 00 UT); H0 = daily average;
* Kp for a specific hour is the 3-hour slot floor(hour/3); the printed Kp is the integer digit
  (the +/- thirds are ignored; a decimal Kp rounds: 2.667 = 3-, 2.333 = 2+); the storm
  correction applies when Kp >= 5;
* Forbush factor for a specific hour is the hourly ratio; for a day with H0 it is the mean of
  the 24 hourly ratios; monthly (day 00) runs use 1; missing data (99999) use 1.

Feed files (plain text, '#' comments):
  kp_feed.txt       YYYYMMDD k0 k1 k2 k3 k4 k5 k6 k7 S     k = Kp with thirds (3.333), -1 missing; S = D definitive, N nowcast
  forbush_feed.txt  YYYY MM DD HH count month_mean ratio F  F = F (full month's mean) or P (provisional: the current month's
                    mean so far); count 0 or ratio 0 = missing
"""
from __future__ import annotations

import hashlib
import os
import pathlib

import numpy as np

SRC_FILE = 'faa-file'
SRC_FEED = 'feed'
SRC_FEED_NOWCAST = 'feed-nowcast'
SRC_DEFINITIVE = 'gfz-definitive'               # kp_record='definitive': GFZ's definitive Kp in place of the program's file


def faa_kp_quality(year: int, month: int) -> str:
    """Which series the program's Kp file (CARI-7A 4.2.0) carries for a month (paper Table S20): GFZ definitive to
    April 2018, NOAA SWPC's estimated Kp from May 2018 to August 2024, definitive again in September and October 2024,
    GFZ's nowcast from November 2024."""
    ym = year * 100 + month
    if ym < 201805:
        return 'definitive'
    if ym <= 202408:
        return 'estimated'
    if ym <= 202410:
        return 'definitive'
    return 'nowcast'
SRC_FEED_PROVISIONAL = 'feed-provisional'
SRC_NONE = 'none'
SRC_FEED_OPEN = 'feed-open'                    # Apatity (NMDB) or Mawson, after the FAA file and the (opt-in) Oulu feed (METHODS section 1c)
SRC_FEED_OPEN_PROVISIONAL = 'feed-open-provisional'


def feed_dir(data_dir=None) -> pathlib.Path:
    """OPENCARI_FEED_DIR, else <package>/data/feed."""
    env = os.environ.get('OPENCARI_FEED_DIR')
    if env:
        return pathlib.Path(env).expanduser()
    return pathlib.Path(__file__).resolve().parent.parent / 'data' / 'feed'


def kp_digit(kp: float) -> int:
    """The program's integer Kp from a decimal one: 2.333 (2+) -> 2, 2.667 (3-) -> 3, 9.0 -> 9."""
    return int(round(kp))


class KpIndex:
    def __init__(self, data_dir, feed=None):
        path = pathlib.Path(data_dir) / 'KP_INDEX' / 'KP_INDEX.TXT'
        self.kp: dict[int, list[int]] = {}
        for line in path.read_text(encoding='latin-1').splitlines():
            if len(line) < 26 or not line[:8].isdigit():
                continue
            ymd = int(line[:8])
            field = line[9:25]            # 8 x 2 characters: digit then ' ', '+' or '-'
            vals = []
            for k in range(8):
                ch = field[2 * k: 2 * k + 1]
                vals.append(int(ch) if ch.isdigit() else -1)
            self.kp[ymd] = vals
        self.last_file_day = max(self.kp) if self.kp else 0
        self.feed: dict[int, tuple[list[int], str]] = {}       # ymd -> (digits, 'D' | 'N')
        self._feed_dir = pathlib.Path(feed) if feed else feed_dir(data_dir)
        self.definitive = None                                 # loaded on first use (kp_record='definitive')
        fp = self._feed_dir / 'kp_feed.txt'
        if fp.exists():
            for line in fp.read_text().splitlines():
                p = line.split()
                if len(p) < 10 or not p[0].isdigit():
                    continue
                ymd = int(p[0])
                if ymd <= self.last_file_day:
                    continue                                   # the program's file wins where it has the day
                digits = [kp_digit(float(x)) if float(x) >= 0 else -1 for x in p[1:9]]
                self.feed[ymd] = (digits, p[9][:1].upper())

    def _load_definitive(self):
        """GFZ's definitive Kp (kp_definitive.txt in the feed folder, written by tools/spaceweather_update.py from
        Kp_ap_since_1932.txt; CC BY 4.0, Matzka et al. 2021): ymd -> 8 integer digits (-1 where not definitive)."""
        self.definitive: dict[int, list[int]] = {}
        fp = self._feed_dir / 'kp_definitive.txt'
        if fp.exists():
            for line in fp.read_text().splitlines():
                p = line.split()
                if len(p) < 9 or not p[0].isdigit():
                    continue
                self.definitive[int(p[0])] = [kp_digit(float(x)) if float(x) >= 0 else -1 for x in p[1:9]]

    def lookup(self, year: int, month: int, day: int, ut_hour: int, record: str = 'program') -> tuple[int | None, str]:
        """(integer Kp or None, source). record='definitive' takes GFZ's definitive Kp wherever it exists, in place
        of the program's file (whose 2018-2024 span is SWPC's estimated Kp and later span GFZ's nowcast)."""
        ymd = year * 10000 + month * 100 + day
        slot = max(0, min(7, ut_hour // 3))
        if record == 'definitive':
            if self.definitive is None:
                self._load_definitive()
            dv = self.definitive.get(ymd)
            if dv is not None and dv[slot] >= 0:
                return dv[slot], SRC_DEFINITIVE
        v = self.kp.get(ymd)
        if v is not None and v[slot] >= 0:
            return v[slot], SRC_FILE
        f = self.feed.get(ymd)
        if f is not None and f[0][slot] >= 0:
            return f[0][slot], (SRC_FEED if f[1] == 'D' else SRC_FEED_NOWCAST)
        return None, SRC_NONE

    def value(self, year: int, month: int, day: int, ut_hour: int) -> int | None:
        return self.lookup(year, month, day, ut_hour)[0]


FORBUSH_MAX = 1.3


def _gle(r: float) -> float:
    """The program uses no hourly ratio above 1.3 (ground-level enhancement spikes): such an hour counts as 1,
    in the hourly factor and in the daily mean alike (finding F-FORBUSH-GLE; 48 hours of the file)."""
    return 1.0 if r > FORBUSH_MAX else r


class Forbush:
    def __init__(self, data_dir, cache_dir=None, feed=None):
        path = pathlib.Path(data_dir) / 'FORBUSH' / 'FORBUSH.DAT'
        cache_dir = pathlib.Path(cache_dir) if cache_dir else pathlib.Path(data_dir) / '.opencari-cache'
        cache_dir.mkdir(parents=True, exist_ok=True)
        h = hashlib.sha256(path.read_bytes()).hexdigest()[:16]
        cache = cache_dir / f'forbush-{h}.npz'
        if cache.exists():
            z = np.load(cache)
            self.key, self.ratio = z['key'], z['ratio']
        else:
            keys, ratios = [], []
            with open(path, 'r', encoding='latin-1') as f:
                for line in f:
                    p = line.split()
                    if len(p) < 8:
                        continue
                    try:
                        y, mo, d, hr = int(p[0]), int(p[1]), int(p[2]), int(p[3])
                        cnt = float(p[6]); r = float(p[7])
                    except ValueError:
                        continue
                    keys.append(((y * 100 + mo) * 100 + d) * 100 + hr)
                    ratios.append(1.0 if cnt >= 99999 or r <= 0 else r)
            self.key = np.array(keys, dtype=np.int64); self.ratio = np.array(ratios)
            order = np.argsort(self.key); self.key, self.ratio = self.key[order], self.ratio[order]
            np.savez_compressed(cache, key=self.key, ratio=self.ratio)
        # hours the program's file lists but has no data for (99999) are "in the file" but missing: remember them
        self.missing = set()
        with open(path, 'r', encoding='latin-1') as f:
            for line in f:
                p = line.split()
                if len(p) >= 8 and p[6] == '99999':
                    try:
                        self.missing.add(((int(p[0]) * 100 + int(p[1])) * 100 + int(p[2])) * 100 + int(p[3]))
                    except ValueError:
                        pass
        self.last_file_hour = int(self.key[-1]) if len(self.key) else 0
        self.feed: dict[int, tuple[float, str]] = {}           # key -> (ratio, 'F' | 'P')
        fp = (pathlib.Path(feed) if feed else feed_dir(data_dir)) / 'forbush_feed.txt'
        if fp.exists():
            for line in fp.read_text().splitlines():
                p = line.split()
                if len(p) < 8 or not p[0].isdigit():
                    continue
                try:
                    k = ((int(p[0]) * 100 + int(p[1])) * 100 + int(p[2])) * 100 + int(p[3])
                    cnt, r = float(p[4]), float(p[6])
                except ValueError:
                    continue
                if k <= self.last_file_hour or cnt <= 0 or r <= 0:
                    continue
                self.feed[k] = (r, p[7][:1].upper())
        self.open_feed: dict[int, tuple[float, str]] = {}      # Apatity- or Mawson-based hours (forbush_open_feed.txt)
        fo = (pathlib.Path(feed) if feed else feed_dir(data_dir)) / 'forbush_open_feed.txt'
        if fo.exists():
            for line in fo.read_text().splitlines():
                p = line.split()
                if len(p) < 8 or not p[0].isdigit():
                    continue
                try:
                    k = ((int(p[0]) * 100 + int(p[1])) * 100 + int(p[2])) * 100 + int(p[3])
                    cnt, r = float(p[4]), float(p[6])
                except ValueError:
                    continue
                if k <= self.last_file_hour or cnt <= 0 or r <= 0:
                    continue
                self.open_feed[k] = (r, p[7][:1].upper())

    def has_month(self, year: int, month: int) -> bool:
        """Whether the program's file or the feed holds any hour of that month."""
        base = (year * 100 + month) * 10000
        i = np.searchsorted(self.key, base)
        if i < len(self.key) and self.key[i] < base + 10000:
            return True
        return any(base <= k < base + 10000 for k in list(self.feed) + list(self.open_feed))

    def lookup_hour(self, year: int, month: int, day: int, ut_hour: int) -> tuple[float, str]:
        """(factor, source) for one UT hour; (1.0, 'none') when nothing is known."""
        k = ((year * 100 + month) * 100 + day) * 100 + ut_hour
        i = np.searchsorted(self.key, k)
        if i < len(self.key) and self.key[i] == k and k not in self.missing:
            return _gle(float(self.ratio[i])), SRC_FILE
        f = self.feed.get(k)
        if f is not None:
            return _gle(f[0]), (SRC_FEED if f[1] == 'F' else SRC_FEED_PROVISIONAL)
        f = self.open_feed.get(k)
        if f is not None:
            return _gle(f[0]), (SRC_FEED_OPEN if f[1] == 'F' else SRC_FEED_OPEN_PROVISIONAL)
        return 1.0, SRC_NONE

    def lookup(self, year: int, month: int, day: int, ut_hour: int | None) -> tuple[float, str, int]:
        """Hourly factor (ut_hour 0..23) or the daily mean (ut_hour None): (factor, source, hours_with_data).
        Daily: the mean over the hours that have data (the program averages its 24 file hours, missing ones as 1);
        source is the 'worst' of the hours used; hours_with_data says how many of the 24 were known."""
        if day == 0:
            return 1.0, SRC_FILE, 0
        if ut_hour is not None:
            f, s = self.lookup_hour(year, month, day, ut_hour)
            return f, s, (0 if s == SRC_NONE else 1)
        vals, srcs = [], []
        for h in range(24):
            f, s = self.lookup_hour(year, month, day, h)
            if s != SRC_NONE:
                vals.append(f); srcs.append(s)
        if not vals:
            return 1.0, SRC_NONE, 0
        order = [SRC_FILE, SRC_FEED, SRC_FEED_OPEN, SRC_FEED_PROVISIONAL, SRC_FEED_OPEN_PROVISIONAL]
        worst = max(srcs, key=lambda s: order.index(s) if s in order else 99)
        # the program's daily value is the mean of its 24 hourly ratios with missing hours counted as 1
        if worst == SRC_FILE:
            vals = vals + [1.0] * (24 - len(vals))
        return float(np.mean(vals)), worst, len(srcs)

    def factor(self, year: int, month: int, day: int, ut_hour: int | None) -> float:
        """Hourly factor (ut_hour 0..23) or the daily mean (ut_hour None). 1 when not available."""
        return self.lookup(year, month, day, ut_hour)[0]
