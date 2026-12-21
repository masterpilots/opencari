"""The precomputed forms of the program's numerics give the same bits as the step-by-step forms they replace."""
import os
import numpy as np
import pytest
import opencari
from opencari import faanum as F

DATA = os.environ.get('OPENCARI_DATA')
pytestmark = pytest.mark.skipif(not DATA, reason='needs OPENCARI_DATA')


def test_bin_weights_bit_identical():
    rng = np.random.default_rng(11)
    for r in list(rng.uniform(0, 20, 3000)) + [0.0, 1e-9, 1.0, 16.100058474907605]:
        assert np.array_equal(F.bin_weights(r), F.bin_weights_reference(r))


@pytest.mark.parametrize('q', ['E103', 'H10', 'DSI5', 'N64', 'FLUX'])
def test_depth_spline_bit_identical(q):
    eng = opencari.Engine(DATA)
    resp = eng.response_faa(q, 0)
    rng = np.random.default_rng(12)
    for d in list(rng.uniform(0, 1100, 300)) + list(F.XD) + [0.0, 1e-6]:
        assert np.array_equal(resp._kc_depth(float(d)), F.kcspline(F.XD, resp.CEd, float(d)))


def test_ext_multipliers_bit_identical():
    eng = opencari.Engine(DATA)
    resp = eng.response_faa('E103', 0)
    rng = np.random.default_rng(13)
    for U in (200.0, 450.0, 800.0, 1300.0):
        fl = F.flux_model4(U, str(eng.data_dir))
        for d in rng.uniform(50, 1050, 40):
            assert np.array_equal(F.ext_multipliers(resp, float(d), fl), F.ext_multipliers_reference(resp, float(d), fl))
