"""GCR model 1 (ISO 15390:2004 with sunspot modulation) against spectrum values the FAA program dumped
(GCR_MODELS/ISO_GCR.OUT, CARI-7A 4.2.0) in quiet and active months (1968, 1990, 2014), at mid and high energies."""
import json
import os
import pathlib

import pytest

from opencari import iso15390, spectrum

PKG = pathlib.Path(os.environ.get('OPENCARI_PKG') or os.environ.get('OPENCARI_DATA', './CARI_7A_DVD'))
POINTS = json.load(open(pathlib.Path(__file__).parent / 'reference' / 'iso15390_program_points.json'))


@pytest.mark.skipif(not (PKG / 'SUNSPOTS' / 'SN_m_tot_V20.csv').exists(), reason='program package not available')
def test_model1_matches_program_spectrum():
    ss = iso15390.SunspotSeries(PKG / 'SUNSPOTS' / 'SN_m_tot_V20.csv', PKG / 'GCR_MODELS')
    worst, errs = 0.0, []
    for p in POINTS:
        t = spectrum.Iso15390Spectrum._t(p['year'], p['month'])
        f = float(iso15390.program_flux(ss, t, p['Z'], [p['E_total_GeV']])[0])
        errs.append(abs(f / p['flux'] - 1)); worst = max(worst, errs[-1])
    # The program's 4-digit output; a point whose lagged time falls within a day or so of a month boundary can
    # take the neighboring month (about 0.6 % of energies, calib/model1_fit.py), hence the looser maximum.
    assert sorted(errs)[len(errs) // 2] < 0.001 and worst < 0.01, worst


def test_table1_values():
    # ISO 15390:2004 Table 1, hydrogen and iron
    assert iso15390.TABLE1[1] == (1.0, 1.85e4, 2.74, 2.85)
    assert iso15390.TABLE1[26] == (55.8, 9.32, 2.63, 3.01)
