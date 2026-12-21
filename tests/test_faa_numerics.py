"""The program's own numerics (opencari/faanum.py): point doses against the FAA program, with EXT_FINAL=NO and with the
default EXT_FINAL=YES (the hff_ term above the last energy bin), where the response, spectrum, integration and that
term are reproduced exactly (calib/exact/NOTES.md). Same 400 random points in both references."""
import json, os, pathlib
import numpy as np
import pytest
import opencari
from opencari.io import KIND_CODES

DATA = os.environ.get('OPENCARI_DATA')
HERE = pathlib.Path(__file__).parent
pytestmark = pytest.mark.skipif(not DATA, reason='needs OPENCARI_DATA')


@pytest.mark.parametrize('ext, ref_file', [(False, 'points_ext_no.json'), (True, 'points_ext_yes.json')])
def test_points_match_program_digits(ext, ref_file):
    eng = opencari.Engine(DATA, compat='faa', ext_final=ext)
    ref = json.load(open(HERE / 'reference' / ref_file))['points']
    rel, same = [], 0
    for p in ref:
        y, m = [int(x) for x in p['date'].split('/')]
        r = eng.dose_rate(p['lat'], p['lon'], alt_ft=p['alt_ft'], year=y, month=m, quantity=KIND_CODES[p['D']], particle=p['P'])
        rel.append(abs(r.value / p['binary'] - 1))
        same += float('%.4E' % r.value) == p['binary']
    rel = np.array(rel)
    assert np.median(rel) < 2e-5 and rel.max() < 1.5e-4, (np.median(rel), rel.max())
    assert same >= 0.75 * len(ref)                       # all printed digits identical for most points


def test_engine_numerics_still_available():
    a = opencari.Engine(DATA, compat='faa', numerics='engine').dose_rate(60, 10, alt_ft=37000, year=2002, month=1).value
    b = opencari.Engine(DATA, compat='faa').dose_rate(60, 10, alt_ft=37000, year=2002, month=1).value
    assert abs(a / b - 1) < 0.01
