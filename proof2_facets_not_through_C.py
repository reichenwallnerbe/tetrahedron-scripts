"""Second proof (Section 4.3): expected number F^o of facets of conv(C, X1, ..., X4) not containing C.

F^o = 5184 * sum over the 30 regions of iint Psi b db dt,  Psi = int W^C A'^4 m d sigma,
where the plane is {<n, x - C> = sigma}, W^C is the volume fraction on the side of C, A' the area of
the projected section and m Deltheil's normalised expected triangle area (Lemma 4(c)).
On each interval between consecutive values of {a_0, ..., a_3, 0} the integrand is a polynomial in
sigma (Lemma 8), so Psi is obtained by integrating polynomials.
"""
import sympy as sp

from tetra.geometry import (B, FIELD_BT, SIG, area4_times_m, neg_volume_fraction, projected_section,
                            sigma, split_signs, thirty_regions, value_at, vertex_values)
from tetra.pipeline import LOG2, PI2, run

F_O = (sp.Rational(1535495, 629856) - 1952 * PI2 / 177147 + 776 * LOG2 / 59049
       - 1952 * LOG2 ** 2 / 177147)


def integrand(region):
    a = vertex_values(region.half, ring="bts")            # a_i = <n, v_i - C>, in the field with sigma
    vals = [value_at(x, region.sample) for x in a] + [0]
    order = sorted(range(5), key=lambda k: vals[k])
    levels = [a[k] if k < 4 else 0 * a[0] for k in order]
    psi = FIELD_BT(0)                                     # exact, automatically cancelled
    for k in range(4):
        lo, hi = levels[k], levels[k + 1]
        mid = (vals[order[k]] + vals[order[k + 1]]) / 2
        sample = dict(region.sample)
        sample[sigma] = mid
        s = [x - SIG for x in a]                           # vertex values of {<n, x - C> = sigma}
        neg, pos = split_signs(s, sample)
        if not neg or not pos:
            continue
        w = neg_volume_fraction(s, neg)
        w_c = w if mid > 0 else 1 - w                      # l(C) = -sigma
        f = w_c * area4_times_m(projected_section(s, neg, pos), sample)
        num, den = f.numer.as_expr(), f.denom.as_expr()
        if den.has(sigma):
            raise ValueError("integrand is not polynomial in sigma (Lemma 8)")
        anti = sp.Poly(num, sigma).integrate().as_expr()
        piece = (anti.subs(sigma, hi.as_expr()) - anti.subs(sigma, lo.as_expr())) / den
        psi += FIELD_BT.from_expr(sp.together(piece))
    return (B * psi).as_expr()


if __name__ == "__main__":
    run("proof2_facets_not_through_C", thirty_regions(), integrand, 5184, F_O,
        "Second proof: F^o = expected number of facets of conv(C, X1..X4) not containing C")
