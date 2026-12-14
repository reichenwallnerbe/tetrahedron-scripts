"""High-precision numerical check of the first proof (Table 4 of the paper).

The exact b-integration of tetra.integration is reused, but the t-integrals are evaluated
numerically with mpmath (tanh-sinh quadrature), detouring through the complex plane around the
removable singularities t = -1, 1/2, 2. Agreement with Theorem 1 to roughly DPS - 10 digits.

Usage (from the repository root):  python3 checks/highprecision_kappa.py [DPS]     (default 60; the paper used 220)
"""
import os
import sys

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from proof1_kappa import KAPPA, integrand  # noqa: E402
from tetra.geometry import nine_cells  # noqa: E402
from tetra.integration import integrate_b, t  # noqa: E402

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 60
mp.mp.dps = DPS
REMOVABLE = [sp.Integer(2), sp.Integer(-1), sp.Rational(1, 2)]
RHO = mp.mpf(1) / 5

total = mp.mpf(0)
for region in nine_cells():
    parts = integrate_b(integrand(region), region.b_range)      # {1, LA(t - e), log(c)} -> rational coefficient
    lo, hi = region.t_range
    G = 0
    for key, coef in parts.items():
        if key == 1 or isinstance(key, sp.log):
            G += coef * key
        else:                                                    # LA(t - e) = log|t - e|
            ts = (hi - 1) if lo == -sp.oo else ((lo + 1) if hi == sp.oo else (lo + hi) / 2)
            x = key.args[0]
            G += coef * sp.log(sp.sign(x.subs(t, ts)) * x)
    g = sp.lambdify(t, G, "mpmath")
    inside = [r for r in REMOVABLE if (lo == -sp.oo or r > lo) and (hi == sp.oo or r < hi)]
    pts = ([] if lo == -sp.oo else [mp.mpf(lo)])
    for r in inside:
        rr = mp.mpf(r)
        pts += [rr - RHO, rr + 1j * RHO, rr + RHO]
    pts += ([] if hi == sp.oo else [mp.mpf(hi)])
    v = mp.mpf(0)
    if lo == -sp.oo:
        a = pts[0]
        v += mp.quad(lambda u: g(a - (1 - u) / u) / u ** 2, [0, 1])
    for x, y in zip(pts[:-1], pts[1:]):
        v += mp.quad(g, [x, y])
    if hi == sp.oo:
        a = pts[-1]
        v += mp.quad(lambda u: g(a + (1 - u) / u) / u ** 2, [0, 1])
    total += 1296 * mp.re(v)
    print(f"  {region.name}: {mp.nstr(1296 * mp.re(v), 20)}", flush=True)

exact = mp.mpf(sp.N(KAPPA, DPS + 10))
print("numerical kappa =", mp.nstr(total, DPS - 5))
print("Theorem 1       =", mp.nstr(exact, DPS - 5))
print("difference      =", mp.nstr(total - exact, 5))
