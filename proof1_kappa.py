"""First proof (Section 3): kappa via the linear Blaschke-Petkantschin formula for planes through C.

kappa = 1296 * sum over the nine cells Z of iint_Z F_Z db dt,  F_Z = b * (int_T |l|) * det(I_bar),
where I_bar is the second-moment matrix of the projected section about C_bar = (1/3, 1/3).
"""
from tetra.geometry import (B, C_BAR, abs_integral, det_second_moment, nine_cells,
                            projected_section, split_signs, vertex_values)
from tetra.pipeline import LOG2, PI2, run
import sympy as sp

KAPPA = sp.Rational(24307, 1679616) + 4 * PI2 / 59049 + 17 * LOG2 / 19683 + 4 * LOG2 ** 2 / 59049


def integrand(region):
    s = vertex_values(region.half)
    neg, pos = split_signs(s, region.sample)
    det_i = det_second_moment(projected_section(s, neg, pos), C_BAR, region.sample)
    return (B * abs_integral(s, neg) * det_i).as_expr()


if __name__ == "__main__":
    run("proof1_kappa", nine_cells(), integrand, 1296, KAPPA,
        "First proof: kappa = E vol conv(C, X1, X2, X3) / vol T")
