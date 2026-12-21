"""Options that depart from the program (paper Sections 3.4-3.6), each switched off by compat='faa'."""
import os
import pathlib

import pytest

import opencari
from opencari import geomag, spaceweather, uncertainty

DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', './CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')
O = opencari.Overrides


@pytest.fixture(scope='module')
def eng():
    return opencari.Engine(DATA)


@pytest.fixture(scope='module')
def faa():
    return opencari.Engine(DATA, compat='faa')


def test_storm_source_form_values():
    assert abs(geomag.storm_adjust(16.589, 9) - 8.794) < 0.002              # program, paper Table S32
    assert abs(geomag.storm_adjust_source(16.589, 9) - 16.574) < 0.002      # CREME form
    assert abs(geomag.storm_adjust_source(1.0, 9) / 1.0 - 0.809) < 0.001
    assert geomag.storm_adjust_source(5.0, 4) == 5.0                          # below Kp 5: no change


def test_storm_source_form_removes_low_latitude_rise(eng):
    kw = dict(alt_ft=35000, year=2003, month=10, day=29, hour=20)
    prog = eng.dose_rate(20, 100, **kw).value
    src = eng.dose_rate(20, 100, overrides=O(storm_form='source'), **kw).value
    month = eng.dose_rate(20, 100, alt_ft=35000, year=2003, month=10).value
    assert prog > month * 1.15 and src < month


def test_map_1980_interpolated_changes_only_1965_1990(eng):
    a = eng.dose_rate(-5, -10, alt_ft=35000, year=1980, month=1)
    b = eng.dose_rate(-5, -10, alt_ft=35000, year=1980, month=1, overrides=O(map_1980='interpolated'))
    assert a.rv_quiet != b.rv_quiet
    c = eng.dose_rate(-5, -10, alt_ft=35000, year=2000, month=1)
    d = eng.dose_rate(-5, -10, alt_ft=35000, year=2000, month=1, overrides=O(map_1980='interpolated'))
    assert c.value == d.value


def test_kp_quality_eras():
    assert spaceweather.faa_kp_quality(2017, 12) == 'definitive'
    assert spaceweather.faa_kp_quality(2018, 5) == 'estimated'
    assert spaceweather.faa_kp_quality(2024, 9) == 'definitive'
    assert spaceweather.faa_kp_quality(2025, 1) == 'nowcast'


def test_kp_quality_and_warning(eng):
    r = eng.dose_rate(45, 0, alt_ft=35000, year=2021, month=11, day=4, hour=10)
    assert r.kp_quality == 'estimated' and any('estimated Kp' in w for w in r.warnings)


def test_kp_record_definitive(tmp_path, monkeypatch):
    (tmp_path / 'kp_definitive.txt').write_text('20211104 1 1 1 8.000 1 1 1 1\n')
    monkeypatch.setenv('OPENCARI_FEED_DIR', str(tmp_path))
    e = opencari.Engine(DATA)
    r = e.dose_rate(20, 100, alt_ft=35000, year=2021, month=11, day=4, hour=10, overrides=O(kp_record='definitive'))
    assert r.kp == 8 and r.kp_source == spaceweather.SRC_DEFINITIVE and r.kp_quality == 'definitive'
    assert r.options == {'kp_record': 'definitive'}


def test_measured_range(eng):
    r = eng.dose_rate(45, 0, alt_ft=35000, year=2015, month=6, quantity='H10')
    lo, hi, basis = r.measured_range
    assert abs(lo / r.value - uncertainty.MEASURED_RATIO_LOW) < 1e-9 and abs(hi / r.value - uncertainty.MEASURED_RATIO_HIGH) < 1e-9
    assert 'TEPC' in basis
    assert eng.dose_rate(45, 0, alt_ft=35000, year=2015, month=6, quantity='FLUX').measured_range is None


def test_faa_mode_switches_every_option_off(faa):
    kw = dict(alt_ft=35000, year=2003, month=10, day=29, hour=20)
    plain = faa.dose_rate(20, 100, **kw)
    forced = faa.dose_rate(20, 100, overrides=O(storm_form='source', map_1980='interpolated', kp_record='definitive'), **kw)
    assert plain.value == forced.value and forced.measured_range is None and forced.options is None


def test_bad_option_values(eng):
    for ov in (O(storm_form='x'), O(map_1980='x'), O(kp_record='x')):
        with pytest.raises(ValueError):
            eng.dose_rate(0, 0, alt_ft=35000, year=2015, month=6, overrides=ov)
