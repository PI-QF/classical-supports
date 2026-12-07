"""Check the physical model and its independently replayed anchor inequality."""

from fractions import Fraction as F
from itertools import product
import json

from classical_supports import Case, evaluate_inequality
from examples.bell_hardy import HERE, born_law, run


def test_positive_gap_on_full_support_quantum_distribution():
    assert run() == (F(1, 576), (4 - 425*F(1, 128) - 2*F(1, 128)**2)/2304)
    assert min(born_law(F(1, 128))) == F(1, 2048)


def test_noise_interval_and_setting_law():
    case = Case.from_json((HERE / "bell-hardy.json").read_text())
    cert = json.loads((HERE / "receipts/bell-hardy-anchor.json").read_text())
    for e in (F(0), F(1, 128), F(94, 10_000), F(95, 10_000), F(1)):
        p = born_law(e)
        for x, y in product(range(2), repeat=2):
            i = 8*x+4*y
            assert sum(p[i:i+4]) == F(1, 4)
        assert evaluate_inequality(case, cert["inequality"], p)[2] == (4 - 425*e - 2*e**2)/2304
    assert evaluate_inequality(case, cert["inequality"], born_law(F(94, 10_000)))[2] > 0
    assert evaluate_inequality(case, cert["inequality"], born_law(F(95, 10_000)))[2] < 0
