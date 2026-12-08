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
    return opencari.Engine(DATA, open_cutoffs=False)          # compared with the FAA program: its grids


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
        elif eng.ext.has(kind, p['P']):
            part.append(rel)
    tot, low, part = np.abs(tot), np.abs(low), np.abs(part)
    assert np.median(tot) < 0.002
    assert np.percentile(tot, 95) < 0.006
    assert tot.max() < 0.01
    assert np.percentile(part, 95) < 0.02
    assert low.max() < 0.01


def test_flights(eng):
    ref = json.load(open(HERE / 'reference' / 'flights.json'))
    airports = flight.Airports(DATA)
    for prof in flight.parse_big(ref['big_text'], airports):
        res = flight.integrate_profile(eng, prof)
        assert res.dose == pytest.approx(ref['big_binary'][prof.name], rel=0.02), prof.name   # F-BIG: the binary's BIG mode
    prof = flight.parse_deg(ref['deg_text'])
    res = flight.integrate_profile(eng, prof)
    assert res.dose == pytest.approx(ref['deg_binary_total'], rel=0.01)
    for (t, lat, lon, depth, rate, cum), (blat, blon, bdepth, brate) in zip(res.steps, ref['deg_steps']):
        assert lat == pytest.approx(blat, abs=1e-4) and lon % 360 == pytest.approx(blon, abs=1e-4)
        assert depth == pytest.approx(bdepth, abs=5e-3)
        assert rate == pytest.approx(brate, rel=0.012)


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
        assert res.dose == pytest.approx(ref['big_binary'][prof.name], rel=0.01), prof.name


def test_warnings_and_validation(eng):
    assert eng.dose_rate(45, -70, alt_ft=37000, year=2010, month=6).warnings == ()
    assert 'held' in eng.dose_rate(45, -70, alt_ft=37000, year=2099, month=1).warnings[0]
    assert 'altitude' in eng.dose_rate(45, -70, alt_km=100, year=2010, month=6).warnings[0]
    with pytest.raises(ValueError):
        eng.dose_rate(95, 0, alt_ft=37000, year=2010, month=6)
    assert eng.dose_rate(45, -70, alt_ft=37000, year=2010, month=6).sigma > 0
