"""Second proof (Section 4.2): expected number F^x of facets of conv(C, X1, ..., X4) containing C.

F^x = 648 * sum over the nine cells Z of iint_Z (w^2 + (1-w)^2) N b db dt, where w is the volume
fraction of T on one side of the plane through C and N = iint |det(xi - C_bar, eta - C_bar)| over
the projected section.
"""
from tetra.geometry import (B, C_BAR, fan_abs_det_integral, neg_volume_fraction, nine_cells,
                            projected_section, split_signs, vertex_values)
from tetra.pipeline import LOG2, PI2, run
import sympy as sp

F_X = (sp.Rational(67835, 19683) + 1856 * PI2 / 177147 - 1184 * LOG2 / 59049
       + 1856 * LOG2 ** 2 / 177147)


def integrand(region):
    s = vertex_values(region.half)
    neg, pos = split_signs(s, region.sample)
    poly = projected_section(s, neg, pos)
    w = neg_volume_fraction(s, neg)
    n = fan_abs_det_integral(poly, C_BAR, region.sample)
    return (B * (w ** 2 + (1 - w) ** 2) * n).as_expr()


if __name__ == "__main__":
    run("proof2_facets_through_C", nine_cells(), integrand, 648, F_X,
        "Second proof: F^x = expected number of facets of conv(C, X1..X4) containing C")
