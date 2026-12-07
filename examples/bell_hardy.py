"""Replay a quantum violation on the recorded Bell graph, using exact fractions.

    python -m examples.bell_hardy
    python -m examples.bell_hardy --discover
"""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from classical_supports import (Case, discover_anchor_cover, discover_orbit_cover,
                                evaluate_inequality, verify_anchor_cover, verify_orbit_cover)


HERE = Path(__file__).resolve().parent
SETTINGS = (((1, 1), (1, -1)), ((1, 0), (0, 1)))  # Unnormalized outcome rays at X, Z.
STATE = ((1, -1), (-1, 0))                           # Squared norm three.


def born_law(epsilon=Fraction(0)):
    """Fair independent settings and a two-qubit state depolarized by epsilon."""
    if type(epsilon) not in (int, Fraction) or not 0 <= epsilon <= 1:
        raise ValueError("epsilon must be an exact number in [0,1]")
    masses = []
    for x, y, a, b in product(range(2), repeat=4):
        u, v = SETTINGS[x][a], SETTINGS[y][b]
        amplitude = sum(u[i]*STATE[i][j]*v[j] for i, j in product(range(2), repeat=2))
        norm = sum(t*t for t in u) * sum(t*t for t in v)
        pure = Fraction(amplitude**2, 4 * 3 * norm)
        masses.append((1-epsilon)*pure + Fraction(epsilon, 16))
    return masses


def run(discover=False):
    case = Case.from_json((HERE / "bell-hardy.json").read_text())
    pure = born_law()
    atoms = tuple(product(range(2), repeat=4))
    if sum(pure) != 1 or set(case.events) != {e for e, p in zip(atoms, pure) if p}:
        raise ValueError("case differs from the Born support")
    if discover:
        anchor = discover_anchor_cover(case, max_anchors=2)
        orbit = discover_orbit_cover(case, order=2, target=pure)
    else:
        anchor = json.loads((HERE / "receipts/bell-hardy-anchor.json").read_text())
        orbit = json.loads((HERE / "receipts/bell-hardy-orbit.json").read_text())
    if not verify_anchor_cover(case, anchor) or not verify_orbit_cover(case, orbit):
        raise ValueError("cover proof failed replay")

    noisy = born_law(Fraction(1, 32))
    ideal_gap = evaluate_inequality(case, anchor["inequality"], pure)[2]
    orbit_gap = evaluate_inequality(case, orbit["inequality"], pure)[2]
    noisy_gap = evaluate_inequality(case, orbit["inequality"], noisy)[2]
    if min(noisy) <= 0 or min(ideal_gap, orbit_gap, noisy_gap) <= 0:
        raise ValueError("expected strictly positive quantum violations")
    return ideal_gap, orbit_gap, noisy_gap


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--discover", action="store_true", help="run the generic searches again")
    gaps = run(parser.parse_args().discover)
    print(f"Anchor gap {gaps[0]}; orbit gap {gaps[1]}; full-support noisy orbit gap {gaps[2]}")
