"""Unit tests for the parsers and formulas (no FAA binary needed; the shipped data files are)."""
import math
import os
import pathlib

import numpy as np
import pytest

import opencari
from opencari import atmosphere, flight, geodesic, geomag, response, spectrum, tables

DATA = pathlib.Path(os.environ.get('OPENCARI_DATA', pathlib.Path(__file__).resolve().parents[2] / 'cari' / 'extract' / 'CARI_7A_DVD'))
pytestmark = pytest.mark.skipif(not (DATA / 'SHOWERS').is_dir(), reason='CARI-7A data folder not available')


@pytest.fixture(scope='module')
def eng():
    return opencari.Engine(DATA)


def test_energy_grid_is_total_energy():
    assert spectrum.E_TOTAL_GEV[1, 0] == pytest.approx(0.04)          # He: A = 4
    assert spectrum.E_TOTAL_GEV[25, 99] == pytest.approx(5.6e5)        # Fe: A = 56
    assert spectrum.MASS_NUMBER[17] == 40 and spectrum.MASS_NUMBER[18] == 39   # Ar, K as the program uses them


def test_bin_widths_central_difference():
    r = 10 ** (6 / 99)
    assert spectrum.DE_GEV[0, 50] == pytest.approx(spectrum.E_TOTAL_GEV[0, 50] * (r - 1 / r) / 2)


def test_apparent_cutoff_zones():
    assert geomag.apparent_cutoff(17.0079589) == pytest.approx(17.98663, abs=2e-5)   # binary: APCUT = 17.9866291
    assert geomag.apparent_cutoff(10.0) == pytest.approx(10.378934, abs=1e-5)
    assert geomag.apparent_cutoff(5.0) == pytest.approx(5.0075583, abs=1e-6)
    assert geomag.apparent_cutoff(0.0001) == pytest.approx(1.000055689e-4, rel=1e-7)


def test_storm_adjustment():
    assert geomag.storm_adjust(2.19, 5) == pytest.approx(1.468, abs=2e-3)       # binary: 2.19 -> 1.47 at Kp 5
    assert geomag.storm_adjust(2.19, 4) == 2.19


def test_decimal_year_and_epoch_interpolation(eng):
    dy = geomag.decimal_year(2002, 1, 0)
    assert dy == pytest.approx(2002 + 15 / 365)
    assert eng.cut.rv_quiet(15.0, 75.0, dy) == pytest.approx(17.0079589, abs=1e-6)     # binary VC= 17.0079589041096
    assert eng.cut.rv_quiet(85.0, 5.0, geomag.decimal_year(1998, 1, 0)) == pytest.approx(0.0039178, abs=1e-6)


def test_sky_weight(eng):
    assert atmosphere.Atmosphere.sky_weight(0.983) == pytest.approx(0.508780, abs=1e-5)   # binary Skyweight at 918.35 g/cm2
    assert atmosphere.Atmosphere.sky_weight(-1.0) == pytest.approx(0.5)
    assert float(eng.atm.km_from_depth(918.35)) == pytest.approx(0.983, abs=1e-3)


def test_vincenty_matches_binary_route():
    lat1, lon1 = 4 + 58.76 / 60, -(97 + 0.27 / 60)
    lat2, lon2 = 3 + 30.29 / 60, -(85 + 32.60 / 60)
    s, a1, _ = geodesic.inverse(lat1, lon1, lat2, lon2)
    la, lo = geodesic.direct(lat1, lon1, a1, s * 0.5 / 6)
    assert (round(la, 4), round(lo % 360, 4)) == (4.8633, 263.9523)        # EXAMPLE.DAT step 1


def test_airports(eng):
    ap = flight.Airports(DATA)
    jfk = ap['KJFK']
    assert jfk.lat == pytest.approx(40.6397, abs=1e-3) and jfk.lon == pytest.approx(-73.7789, abs=1e-3) and jfk.elev_ft == 13
    apat = ap['APAT']
    assert apat.lon == pytest.approx(33.65, abs=1e-3)       # east longitude via the '}' overpunch


def test_parse_dates():
    assert flight.parse_date('03/1995') == (1995, 3, 0, 0)
    assert flight.parse_date('1995/03/12, 1200') == (1995, 3, 12, 13)
    assert flight.parse_date('1995/03/12, 0000') == (1995, 3, 12, 0)     # the binary treats 0000 as the daily average
    assert flight.parse_date('1995/03/12, 0030') == (1995, 3, 12, 1)


def test_spectrum_force_field(eng):
    F, U = eng.spec.flux(1998, 1)
    assert U == 389.0
    # proton flux at 1 GeV total in Jan 1998 as written by the binary: 1.0120E+03 at bin 13? use bin 34 (1 GeV): 1.2550E+03? no:
    # the binary's ISO_GCR2.OUT (Jan 1998) gives 6.5631e-7 response x ... compare the flux at bin 34 (E = 1 GeV): 1255 nuclei/(m2 s sr GeV)
    assert F[0, 33] == pytest.approx(1255.0, rel=3e-3)


def test_cutoff_mask_partial_bin():
    M = response.cutoff_mask(geomag.apparent_cutoff(1.2))
    assert M[0, 28] == 0 and M[0, 30] == 1
    assert M[0, 29] == pytest.approx(0.3707, abs=2e-3)     # binary partial-bin fraction 0.36909 (F-MASK)


def test_point_against_binary_values(eng):
    r = eng.dose_rate(85, 5, alt_ft=35000, year=1998, month=1)
    assert r.value == pytest.approx(5.6342, rel=0.01)       # binary 5.6342
    r = eng.dose_rate(15, 75, alt_ft=35000, year=2002, month=1)
    assert r.value == pytest.approx(1.4440, rel=0.01)       # binary 1.4440
    r = eng.dose_rate(85, 5, depth=918.35, year=1998, month=1, overrides=opencari.Overrides(rv=0.0001))
    assert r.value == pytest.approx(0.061808, rel=0.01)     # binary 0.061808 (EXT_FINAL YES)
