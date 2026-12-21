"""GCR models 5-7 (spectrum files) against the FAA program run with EXT_FINAL=NO (validation/spe)."""
import csv, os, pathlib, pytest
from opencari.engine import Engine
from opencari import flight, spectrum

DATA = os.environ.get('OPENCARI_DATA', '')
HERE = pathlib.Path(__file__).resolve().parent.parent / 'validation' / 'spe'
pytestmark = [pytest.mark.skipif(not DATA or not pathlib.Path(DATA).is_dir(), reason='OPENCARI_DATA not set'),
              pytest.mark.skipif(not (HERE / 'program_reference.csv').exists(), reason='validation/spe not in this tree')]


def _file(name):
    return pathlib.Path(DATA) / 'GCR_MODELS' / name


def test_files_match_program():
    rows = list(csv.DictReader(l for l in open(HERE / 'program_reference.csv') if not l.startswith('#')))
    deg = {'EXAMPLE.DEG': pathlib.Path(DATA) / 'EXAMPLE.DEG', 'POLAR.DEG': HERE / 'POLAR.DEG'}
    for r in rows:
        if r['file'] == 'ISO_MODEL4':
            eng = Engine(DATA, compat='faa', ext_final=False)
        else:
            eng = Engine(DATA, gcr_model=7, compat='faa', ext_final=False, spectrum_file=_file(r['file']))
        res = flight.integrate_profile(eng, flight.parse_deg(deg[r['flight']].read_text()))
        ref = float(r['program_total'])
        assert abs(res.dose / ref - 1) < 0.01, (r, res.dose)


def test_models_5_6_find_files_any_case():
    for m in (5, 6):
        e = Engine(DATA, gcr_model=m, compat='faa', ext_final=False)
        assert 'SPE' in e.spec.label
        r = e.dose_rate(76.0, 0.0, alt_ft=37000, year=2002, month=1)
        assert r.value > 0 and any('experimental' in w for w in r.warnings)


def test_event_dose_scaling():
    e = Engine(DATA, gcr_model=5, compat='faa', ext_final=False)
    d, r = e.event_dose(76.0, 0.0, alt_ft=37000, year=2002, month=1)
    assert abs(d / (r.value * 1e4 / 3600) - 1) < 1e-12
    with pytest.raises(ValueError):
        Engine(DATA, compat='faa').event_dose(76.0, 0.0, alt_ft=37000, year=2002, month=1)
