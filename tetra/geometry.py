"""Geometry of the tetrahedron T = conv{0, e1, e2, e3} and of its sections by planes.

Notation follows the paper (Section 2):
  * C = (1/3, 1/3, 0) is the centroid of the facet F_3 = conv{v0, v1, v2}, vol T = 1/6.
  * A plane is the zero set of an affine function l; s_i = l(v_i) are its vertex values.
  * For planes through C (chart n = (p, q, 1)), the vertex values are parametrised by (b, t):
        half 'm' (s_0 < 0):  (s_0, s_1, s_2, s_3) = (-b,  b(1-t),  b t, 1 - b)
        half 'p' (s_0 > 0):  (s_0, s_1, s_2, s_3) = ( b, -b(1-t), -b t, 1 + b)
    with b > 0, t real, and dp dq = 3 b db dt.

All functions work with elements of a rational function field over QQ (sympy.field), so
that every result is an exact rational function. Absolute values are resolved by evaluating
signs at a sample point of the region, where the sign is constant by construction.
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field as dc_field

import sympy as sp
from sympy import QQ, Rational as Q

# ---------------------------------------------------------------------------
# Basic data
# ---------------------------------------------------------------------------
VERTICES = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
VOL_T = Q(1, 6)
C_BAR = (Q(1, 3), Q(1, 3))          # projection of C to the xy-plane

# Rational function field in (b, t) and in (b, t, sigma).
FIELD_BT, B, T = sp.field("b,t", QQ)
FIELD_BTS, B3, T3, SIG = sp.field("b,t,sigma", QQ)
b, t, sigma = sp.symbols("b t sigma")


def vertex_values(half: str, ring=None):
    """Vertex values (s_0, ..., s_3) of the plane through C in the (b, t) chart."""
    if ring is None or ring == "bt":
        bb, tt = B, T
    else:
        bb, tt = B3, T3
    if half == "m":
        return [-bb, bb * (1 - tt), bb * tt, 1 - bb]
    if half == "p":
        return [bb, -bb * (1 - tt), -bb * tt, 1 + bb]
    raise ValueError(half)


def value_at(f, sample: dict):
    """Exact value of a field element (or plain number) at a sample point {symbol: value}."""
    if hasattr(f, "as_expr"):
        return f.as_expr().subs(sample)
    return sp.nsimplify(f)


def sign_at(f, sample: dict) -> int:
    v = value_at(f, sample)
    if v == 0:
        raise ValueError("sign evaluated on a boundary of the region")
    return 1 if v > 0 else -1


def abs_at(f, sample: dict):
    """|f| on a region where f has the sign it has at `sample`."""
    return f * sign_at(f, sample)


def split_signs(s, sample):
    vals = [value_at(x, sample) for x in s]
    neg = [i for i, v in enumerate(vals) if v < 0]
    pos = [i for i, v in enumerate(vals) if v > 0]
    if len(neg) + len(pos) != 4:
        raise ValueError("a vertex value vanishes at the sample point")
    return neg, pos


# ---------------------------------------------------------------------------
# Lemma 3: absolute value of an affine function, volume of a cut-off part
# ---------------------------------------------------------------------------
def neg_volume_fraction(s, neg):
    """vol(T cap {l < 0}) / vol T  =  - sum_{s_i<0} s_i^3 / prod_{j != i} (s_j - s_i)."""
    total = 0
    for i in neg:
        den = 1
        for j in range(4):
            if j != i:
                den = den * (s[j] - s[i])
        total = total - s[i] ** 3 / den
    return total


def abs_integral(s, neg):
    """int_T |l| dx  =  V ( (s_0 + s_1 + s_2 + s_3)/4 + 1/2 sum_{s_i<0} s_i^4 / prod_{j != i}(s_j - s_i) )."""
    total = 0
    for i in neg:
        den = 1
        for j in range(4):
            if j != i:
                den = den * (s[j] - s[i])
        total = total + s[i] ** 4 / den
    return VOL_T * ((s[0] + s[1] + s[2] + s[3]) / 4 + total / 2)


# ---------------------------------------------------------------------------
# Sections and their projections to the xy-plane
# ---------------------------------------------------------------------------
def cut_point(s, i, j):
    """Intersection of the plane with the edge v_i v_j:  (s_i v_j - s_j v_i)/(s_i - s_j)."""
    den = s[i] - s[j]
    return tuple((s[i] * VERTICES[j][k] - s[j] * VERTICES[i][k]) / den for k in range(3))


def projected_section(s, neg, pos):
    """Vertices of pi(T cap {l = 0}) in cyclic order (triangle or quadrilateral)."""
    if len(neg) == 1 or len(pos) == 1:
        a = neg[0] if len(neg) == 1 else pos[0]
        others = pos if len(neg) == 1 else neg
        pts = [cut_point(s, a, j) for j in others]
    else:
        a, b_ = neg
        c, d = pos
        pts = [cut_point(s, a, c), cut_point(s, a, d), cut_point(s, b_, d), cut_point(s, b_, c)]
    return [(p[0], p[1]) for p in pts]


def cross2(u, v):
    return u[0] * v[1] - u[1] * v[0]


def sub2(u, v):
    return (u[0] - v[0], u[1] - v[1])


def triangle_second_moment(a, b_, c, area):
    """Lemma 4(a): int_Delta xi xi^T = area/12 (aa^T + bb^T + cc^T + (a+b+c)(a+b+c)^T)."""
    s = (a[0] + b_[0] + c[0], a[1] + b_[1] + c[1])
    m = [[0, 0], [0, 0]]
    for i in range(2):
        for j in range(2):
            m[i][j] = area / 12 * (a[i] * a[j] + b_[i] * b_[j] + c[i] * c[j] + s[i] * s[j])
    return m


def det_second_moment(poly, origin, sample):
    """det of the 2x2 second-moment matrix of the polygon about `origin` (fan triangulation)."""
    pts = [sub2(p, origin) for p in poly]
    m = [[0, 0], [0, 0]]
    for k in range(1, len(pts) - 1):
        a, b_, c = pts[0], pts[k], pts[k + 1]
        area = abs_at(cross2(sub2(b_, a), sub2(c, a)) / 2, sample)
        mk = triangle_second_moment(a, b_, c, area)
        for i in range(2):
            for j in range(2):
                m[i][j] = m[i][j] + mk[i][j]
    return m[0][0] * m[1][1] - m[0][1] * m[1][0]


def fan_abs_det_integral(poly, apex, sample):
    """N = iint_{P^2} |det(xi - apex, eta - apex)| for a polygon P with `apex` on its boundary.

    Fan triangulation from the apex (triangles Delta_k, areas A_k, centroids g_k, angular order):
    N = 8/27 sum A_k^3 + 2 sum_{k<l} A_k A_l |det(g_k - apex, g_l - apex)|   (Lemma 4(b)).
    """
    ang = []
    for p in poly:
        v = sub2(p, apex)
        ang.append(math.atan2(float(value_at(v[1], sample)), float(value_at(v[0], sample))))
    order = sorted(range(len(poly)), key=lambda k: ang[k])
    a_sorted = [ang[k] for k in order]
    gaps = [(a_sorted[(i + 1) % len(order)] - a_sorted[i]) % (2 * math.pi) for i in range(len(order))]
    g = max(range(len(gaps)), key=lambda i: gaps[i])      # the boundary edge through the apex
    order = order[g + 1:] + order[:g + 1]
    q = [poly[k] for k in order]
    tris = [(q[k], q[k + 1]) for k in range(len(q) - 1)]
    areas = [abs_at(cross2(sub2(u, apex), sub2(v, apex)) / 2, sample) for u, v in tris]
    cents = [((apex[0] + u[0] + v[0]) / 3, (apex[1] + u[1] + v[1]) / 3) for u, v in tris]
    n = sum(Q(8, 27) * a ** 3 for a in areas)
    for k in range(len(tris)):
        for l in range(k + 1, len(tris)):
            d = abs_at(cross2(sub2(cents[k], apex), sub2(cents[l], apex)), sample)
            n = n + 2 * areas[k] * areas[l] * d
    return n


def area4_times_m(poly, sample):
    """A^4 * m for the section polygon, m = normalised expected area of a random triangle.

    Lemma 4(c) (Deltheil): m = 1/12 for a triangle; for a quadrilateral whose diagonals cut
    each other at fractions alpha, beta: m = 1/12 - alpha(1-alpha)beta(1-beta)/9.
    """
    if len(poly) == 3:
        area = abs_at(cross2(sub2(poly[1], poly[0]), sub2(poly[2], poly[0])) / 2, sample)
        return area ** 4 / 12
    d1 = sub2(poly[2], poly[0])
    d2 = sub2(poly[3], poly[1])
    r = sub2(poly[1], poly[0])
    dd = cross2(d1, d2)
    alpha = cross2(r, d2) / dd
    beta = cross2(r, d1) / dd
    area = abs_at(dd, sample) / 2
    return area ** 4 * (Q(1, 12) - alpha * (1 - alpha) * beta * (1 - beta) / 9)


# ---------------------------------------------------------------------------
# Regions of integration
# ---------------------------------------------------------------------------
@dataclass
class Region:
    name: str
    half: str                      # 'm' (s_0 < 0) or 'p' (s_0 > 0)
    t_range: tuple                 # (t_lo, t_hi), may contain -oo / oo
    b_range: tuple                 # (b_lo(t), b_hi(t)): sympy expressions in t, or oo
    sample: dict = dc_field(default_factory=dict)   # {b: value, t: value} inside the region


def nine_cells():
    """The nine cells of Table 1 (planes through C): signs of s_0..s_3 are constant."""
    out = []
    for half in "mp":
        t_list = [(-sp.oo, 0, Q(-1)), (0, 1, Q(1, 2)), (1, sp.oo, Q(2))]
        b_list = [(0, 1, Q(1, 2)), (1, sp.oo, Q(2))] if half == "m" else [(0, sp.oo, Q(1))]
        for (tl, th, ts), (bl, bh, bs) in itertools.product(t_list, b_list):
            name = f"{half}{len(out)}"
            out.append(Region(name, half, (tl, th), (sp.Integer(bl), bh if bh == sp.oo else sp.Integer(bh)),
                              {b: bs, t: ts}))
    return out


def thirty_regions():
    """The 30 regions of Section 4.3: the order of a_0, ..., a_3 and 0 is constant."""
    out = []
    t_cuts = [-sp.oo, -1, 0, Q(1, 2), 1, 2, sp.oo]
    for half in "mp":
        for tl, th in zip(t_cuts[:-1], t_cuts[1:]):
            ts = th - 1 if tl == -sp.oo else (tl + 1 if th == sp.oo else (tl + th) / 2)
            cand = [sp.Integer(1), 1 / (2 - t), 1 / (1 + t)] if half == "m" else [1 / (t - 2), -1 / (1 + t)]
            cuts = sorted([c for c in cand if c.subs(t, ts) > 0], key=lambda c: c.subs(t, ts))
            edges = [sp.Integer(0)] + cuts + [sp.oo]
            for bl, bh in zip(edges[:-1], edges[1:]):
                bls = bl.subs(t, ts)
                bs = bls + 1 if bh == sp.oo else (bls + bh.subs(t, ts)) / 2
                out.append(Region(f"r{len(out)}", half, (tl, th), (bl, bh), {b: bs, t: ts}))
    return out
