"""Second proof (Section 4.1): Efron's identity kappa = 3/4 - (F^x + F^o)/8.

Uses the totals computed by proof2_facets_through_C.py and proof2_facets_not_through_C.py.
"""
import os
import pickle
import sys

import sympy as sp

from proof1_kappa import KAPPA
from proof2_facets_not_through_C import F_O
from proof2_facets_through_C import F_X
from tetra.geometry import nine_cells, thirty_regions
from tetra.pipeline import RESULTS


def total(name, regions):
    path = os.path.join(RESULTS, f"{name}.pkl")
    if not os.path.exists(path):
        sys.exit(f"run {name}.py first")
    values = pickle.load(open(path, "rb"))
    return sp.expand(sum(values[r.name] for r in regions))


fx = total("proof2_facets_through_C", nine_cells())
fo = total("proof2_facets_not_through_C", thirty_regions())
kappa = sp.expand(sp.Rational(3, 4) - (fx + fo) / 8)
print("F^x + F^o            =", sp.expand(fx + fo))
print("3/4 - (F^x + F^o)/8  =", kappa)
print("Theorem 1            =", KAPPA)
diff = sp.simplify(kappa - KAPPA)
print("difference           =", diff)
sys.exit(0 if diff == 0 else 1)
