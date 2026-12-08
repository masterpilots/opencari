"""Published CARI-7A outputs as an outside check: the ten GCR-only flight scenarios of the National
Academies report Assessing Radiation Exposure, Health Outcomes, and Mitigation Strategies for Flight
Crewmembers (2026), Appendix F (inputs) and Table 4-6 (expected totals, whole microsieverts).

The report's numbers are modeled ICRP 103 effective doses from the FAA program, rounded to whole uSv,
not measurements, so the tolerance is loose: the engine's total, rounded, must be within 1 uSv of the
table (the program's own value for DFW-MIA SC24 MAX, 5.58 uSv, rounds to 6 where the table prints 5, an
11.6 % gap on a 5 uSv flight; the test allows up to 12 %). The tight check is against the binary's own
outputs for the same profiles, stored next to the table values (tests/reference/nas2026.json): the
engine's BIG-compatible integration must be within 0.5 % of the binary and the per-minute integration
within 1 %."""
import json
import os
import pathlib

import pytest

import opencari
from opencari import flight

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', HERE.parents[1] / 'cari' / 'extract' / 'CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')
REF = json.load(open(HERE / 'reference' / 'nas2026.json'))


def big_text(c):
    cruise = c['total_min'] - c['climb_min'] - c['descent_min']
    d, hm = c['depart_utc'].split(' ')
    return '\n'.join([c['id'], f"{d.replace('-', '/')}, {hm.replace(':', '')}", c['origin'], c['dest'], ' 1 ',
                      f" {c['climb_min']} ", f" {c['flight_level'] * 100}         {cruise} ", f" {c['descent_min']} ", '  ---------']) + '\n'


@pytest.fixture(scope='module')
def eng():
    return opencari.Engine(DATA, open_cutoffs=False)          # compared with the FAA program: its grids


@pytest.mark.parametrize('c', REF['cases'], ids=[c['id'] for c in REF['cases']])
def test_nas_scenario(eng, c):
    ap = flight.Airports(DATA)
    prof = flight.parse_big(big_text(c), ap)[0]
    compat = flight.integrate_big_compat(eng, prof).dose
    per_min = flight.integrate_profile(eng, prof).dose
    assert abs(compat / c['binary_uSv'] - 1) < 0.005, (compat, c['binary_uSv'])
    assert abs(per_min / c['binary_uSv'] - 1) < 0.01, (per_min, c['binary_uSv'])
    nas = c['nas_table_4_6_uSv']
    assert abs(round(compat) - nas) <= 1 and abs(compat - nas) / nas <= 0.12, (compat, nas)
