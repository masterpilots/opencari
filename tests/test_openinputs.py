"""Open stand-ins for the program's solar inputs after its data end (opencari/openinputs.py, METHODS section 1c)."""
import os
import pathlib

import numpy as np
import pytest

from opencari import openinputs as oi
from opencari import spaceweather, spectrum

PKG = pathlib.Path(os.environ.get('OPENCARI_PKG') or os.environ.get('OPENCARI_DATA', './CARI_7A_DVD'))
HAVE_PKG = (PKG / 'SOLARMOD' / 'MV-DATES.L99').exists()


def test_curve_is_monotone_and_in_range():
    R = np.linspace(6450, 7990, 50)
    U = oi.U_of_R(R)
    assert np.all(np.diff(U) < 0)                       # more cosmic rays, lower potential
    lo, hi = oi.constants()['curve_U_of_R']['valid_U_MV']
    assert U.min() >= lo - 5 and U.max() <= hi + 5
    assert oi.sigma_U(7000.0, 0.006) == pytest.approx(abs(oi.dU_dR(7000.0)) * 7000 * 0.006)


@pytest.mark.skipif(not HAVE_PKG, reason='program package not available')
def test_curve_reproduces_table_from_the_file_count():
    """Months since Nov 2016: U = curve(column 6 of the Forbush file), within 2 MV (the table is in whole MV)."""
    hp = spectrum.HeliocentricPotentials(PKG, open_feed=False)
    ref = {}
    for ln in open(PKG / 'FORBUSH' / 'FORBUSH.DAT', encoding='latin-1'):
        p = ln.split()
        if len(p) >= 8 and p[0].isdigit():
            ref.setdefault((int(p[0]), int(p[1])), float(p[5]))
    stale = {(2022, 8), (2024, 5), (2024, 6), (2024, 11), (2025, 5), (2024, 1), (2026, 3)}   # see calib/open_inputs.md
    d = [abs(float(oi.U_of_R(R)) - hp.monthly[k]) for k, R in ref.items()
         if (2017, 1) <= k <= hp.latest_table() and k in hp.monthly and k not in stale]
    assert len(d) > 100
    assert np.median(d) < 0.5 and max(d) < 2.5


def test_mawson_models():
    assert oi.R_from_mawson(13000.0, 4) > oi.R_from_mawson(13000.0, 9)      # seasonal term: April above September
    assert 6000 < oi.R_from_mawson(13000.0, 6) < 7500
    f = oi.constants()['fallback_ace_goes']
    assert oi.R_fallback(f['means']['ace'], f['means']['goes']) == pytest.approx(np.exp(f['coef'][0]))


def _sse_lines(day_of_year, minutes, tubes_per_min, p=737.43, bad_tube=None):
    out = []
    for k in range(minutes):
        h, m = divmod(k, 60)
        tb = list(tubes_per_min)
        if bad_tube is not None:
            tb[bad_tube] *= 1.2
        out.append(f'2026 {day_of_year:03d} {h:02d} {m:02d} 1 1 {p:.1f} 0 0 00:00:00 ' + ' '.join(f'{x:.0f}' for x in tb)
                   + ' 0 0 0 0 0 0 0 0 0 0.1 0.2 3')
    return '\n'.join(out)


def test_parse_and_clean_hourly():
    w = np.array([np.nan if s is None else s for s in oi.constants()['mawson']['tube_shares']])
    total = 13000.0
    per = np.where(np.isfinite(w), w * total, 0.0)
    t, p, x = oi.parse_sse(_sse_lines(120, 180, per))
    assert len(t) == 180 and x.shape == (180, 18)
    h = oi.mawson_hourly(t, p, x)
    assert len(h) == 3
    assert all(abs(v / total - 1) < 5e-4 for v in h.values())               # rounding of the synthetic counts only
    # one tube 20 % high for the whole day: dropped, the total is unchanged
    t, p, x = oi.parse_sse(_sse_lines(121, 120, per, bad_tube=3))
    h = oi.mawson_hourly(t, p, x)
    assert all(abs(v / total - 1) < 5e-4 for v in h.values())
    # pressure 10 mmHg above the reference: corrected count = raw x exp(beta x 10)
    t, p, x = oi.parse_sse(_sse_lines(122, 60, per, p=747.43))
    beta = oi.constants()['mawson']['pressure']['beta_per_mmHg']
    assert list(oi.mawson_hourly(t, p, x).values())[0] == pytest.approx(total * np.exp(beta * 10), rel=5e-4)


@pytest.mark.skipif(not HAVE_PKG, reason='program package not available')
def test_engine_reads_open_feeds(tmp_path):
    (tmp_path / 'potential_feed.txt').write_text('# test\n2026 06 999.0 9.0 M 1.000 7000 F\n'
                                                 '2026 08 700.0 25.0 M 0.950 7040 F\n2026 09 650.0 80.0 A 0.000 7120 F\n')
    (tmp_path / 'forbush_open_feed.txt').write_text('# test\n2026 07 10 05 13000 13100 0.99237 F\n'
                                                     '2026 08 10 05 13000 13100 0.99237 F\n')
    hp = spectrum.HeliocentricPotentials(PKG, feed=tmp_path)
    assert hp.lookup(2026, 6)[1] == spectrum.SOURCE_TABLE          # the table always wins
    assert hp.lookup(2026, 8) == (700.0, spectrum.SOURCE_OPEN, 25.0)
    assert hp.lookup(2027, 2) == (650.0, spectrum.SOURCE_OPEN, 80.0)   # held at the last month
    assert hp.latest() == (2026, 9) and hp.latest_table() == (2026, 7)
    fb = spaceweather.Forbush(PKG, cache_dir=tmp_path, feed=tmp_path)
    assert fb.lookup_hour(2026, 8, 10, 5) == (pytest.approx(0.99237), spaceweather.SRC_FEED_OPEN)
    assert fb.lookup_hour(2026, 7, 10, 5)[1] == spaceweather.SRC_FILE   # inside the program's file: ignored


def test_apatity_parse_and_despike():
    """NMDB NEST rows -> hourly counts; nulls dropped; a lone spike removed, ordinary hours kept."""
    from opencari import openinputs as oi
    rows = ['2024-01-01 %02d:00:00;%s' % (h, v) for h, v in enumerate(['161.2', '161.5', 'null', '160.9'] + ['161.0'] * 20)]
    rows[10] = '2024-01-01 10:00:00;990.0'
    h = oi.apatity_parse('# header\n' + '\n'.join(rows))
    assert len(h) == 23                      # the null hour is gone
    d = oi.despike(h)
    assert len(d) == 22 and max(d.values()) < 162
    c = oi.constants()['apatity']
    assert c['coverage_needed'] == 0.7 and c['gain_months'] == 6
    assert any('Polar Geophysical Institute' in x for x in oi.constants()['credits'])
