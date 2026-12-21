"""Regression against stored outputs of the FAA CARI-7A 4.2.0 binary (tests/reference/*.json).

Acceptance (see docs/VALIDATION.md): totals at 10,000-60,000 ft, all kinds: median |d| < 0.5 %, 95th
percentile < 2 %, max < 5 % (the NM-64 kind is the worst); per-particle outputs (kinds with an EXT_FINAL particle table) 95th
percentile < 5 %; below 10,000 ft (documented limitation) max < 12 %; BIG flights < 2 % (F-BIG), DEG
flights < 1 %.
"""
import json
import os
import pathlib

import numpy as np
import pytest

import opencari
from opencari import flight
from opencari.io import KIND_CODES

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', HERE.parents[1] / 'cari' / 'extract' / 'CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')


@pytest.fixture(scope='module')
def eng():
    return opencari.Engine(DATA, compat='faa')                # compared with the FAA program: full compatibility mode


def test_points(eng):
    ref = json.load(open(HERE / 'reference' / 'points.json'))['points']
    tot, low, part = [], [], []
    for p in ref:
        y, m, d = [int(x) for x in p['date'].split('/')]
        kind = KIND_CODES[p['D']]
        r = eng.dose_rate(p['lat'], p['lon'], alt_ft=p['alt_ft'], year=y, month=m, day=d, hour=p['hour'],
                          quantity=kind, particle=p['P'])
        rel = r.value / p['binary'] - 1
        if p['P'] == 0:
            (tot if p['alt_ft'] >= 10000 else low).append(rel)
        else:
            part.append(rel)
    tot, low, part = np.abs(tot), np.abs(low), np.abs(part)
    # the program's numerics (faanum): every point agrees with its printed 5 digits to within rounding
    for v in (tot, low, part):
        assert np.median(v) < 2e-5 and np.percentile(v, 95) < 6e-5 and v.max() < 1e-4


def test_flights(eng):
    ref = json.load(open(HERE / 'reference' / 'flights.json'))
    airports = flight.Airports(DATA)
    for prof in flight.parse_big(ref['big_text'], airports):
        res = flight.integrate_profile(eng, prof)
        assert res.dose == pytest.approx(ref['big_binary'][prof.name], rel=0.02), prof.name   # F-BIG: the binary's BIG mode
    prof = flight.parse_deg(ref['deg_text'])
    res = flight.integrate_profile(eng, prof)
    assert res.dose == pytest.approx(ref['deg_binary_total'], rel=5e-5)
    for (t, lat, lon, depth, rate, cum), (blat, blon, bdepth, brate) in zip(res.steps, ref['deg_steps']):
        assert lat == pytest.approx(blat, abs=1e-4) and lon % 360 == pytest.approx(blon, abs=1e-4)
        assert depth == pytest.approx(bdepth, abs=1e-3)
        assert rate == pytest.approx(brate, rel=1e-4)


def test_model3():
    eng3 = opencari.Engine(DATA, gcr_model=3, open_cutoffs=False)
    ref = json.load(open(HERE / 'reference' / 'points_model3.json'))['points']
    rel = []
    for p in ref:
        y, m, d = [int(x) for x in p['date'].split('/')]
        if (y, m) > eng3.spec.latest():   # past the last complete month of the phi series (F-BON14)
            continue
        r = eng3.dose_rate(p['lat'], p['lon'], alt_ft=p['alt_ft'], year=y, month=m, quantity=KIND_CODES[p['D']])
        rel.append(abs(r.value / p['binary'] - 1))
    rel = np.array(rel)
    assert len(rel) >= 35 and np.median(rel) < 0.003 and rel.max() < 0.01


def test_big_compat(eng):
    ref = json.load(open(HERE / 'reference' / 'flights.json'))
    airports = flight.Airports(DATA)
    for prof in flight.parse_big(ref['big_text'], airports):
        res = flight.integrate_big_compat(eng, prof)
        assert res.dose == pytest.approx(ref['big_binary'][prof.name], rel=5e-5), prof.name   # to the program's printed digits


def test_warnings_and_validation(eng):
    assert eng.dose_rate(45, -70, alt_ft=37000, year=2010, month=6).warnings == ()
    assert 'held' in eng.dose_rate(45, -70, alt_ft=37000, year=2099, month=1).warnings[0]
    assert 'altitude' in eng.dose_rate(45, -70, alt_km=100, year=2010, month=6).warnings[0]
    with pytest.raises(ValueError):
        eng.dose_rate(95, 0, alt_ft=37000, year=2010, month=6)
    assert eng.dose_rate(45, -70, alt_ft=37000, year=2010, month=6).sigma > 0
