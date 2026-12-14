"""Run an exact computation over a list of regions, with caching and a result report."""
from __future__ import annotations

import os
import pickle
import time

import sympy as sp

from .integration import integrate_region, normal_form

RESULTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")

LOG2 = sp.log(2)
PI2 = sp.pi ** 2


def run(name, regions, integrand, factor, expected, title):
    """Integrate `integrand(region)` over all regions, multiply by `factor`, compare to `expected`.

    Writes results/<name>.txt (human readable) and results/<name>.pkl (per-region exact values).
    """
    os.makedirs(RESULTS, exist_ok=True)
    cache = os.path.join(RESULTS, f"{name}.pkl")
    values = pickle.load(open(cache, "rb")) if os.path.exists(cache) else {}
    t_start = time.time()
    for region in regions:
        if region.name in values:
            continue
        t0 = time.time()
        f = integrand(region)
        values[region.name] = normal_form(factor * integrate_region(f, region))
        pickle.dump(values, open(cache, "wb"))
        print(f"  {region.name:>4}  t in {region.t_range}, b in {region.b_range}: "
              f"{sp.N(values[region.name], 15)}   ({time.time() - t0:.1f}s)", flush=True)
    total = normal_form(sum(values[r.name] for r in regions))
    ok = sp.simplify(total - expected) == 0
    lines = [title, "=" * len(title), ""]
    for r in regions:
        lines.append(f"{r.name:>4}  t in {str(r.t_range):<14} b in {str(r.b_range):<26} {values[r.name]}")
    lines += ["", f"total     = {total}", f"          = {sp.N(total, 30)}",
              f"expected  = {expected}", f"agreement : {'EXACT' if ok else 'MISMATCH'}"]
    open(os.path.join(RESULTS, f"{name}.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[-5:]))
    print(f"({time.time() - t_start:.0f}s)")
    if not ok:
        raise SystemExit(1)
    return total
