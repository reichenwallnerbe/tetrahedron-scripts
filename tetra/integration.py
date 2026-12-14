"""Exact integration over the (b, t)-regions.

Step 1 (Lemma 6, b-integration): an integrand F(b, t), rational in b with denominators that are
powers of linear forms in b, is integrated over b in [b_lo(t), b_hi(t)] by partial fractions. The
result is G(t) = R_0(t) + sum_e R_e(t) log|t - e| with rational R's (plus rational multiples of
constant logarithms).

Step 2 (Lemma 7, finite parts): G is integrated over t in [t_lo, t_hi] exactly. G is expanded
into terms gamma (t-a)^n and gamma (t-a)^n log|t-e|, each term is integrated in closed form
(elementary functions and Re Li_2), and the definite integral is the difference of the finite
parts of the antiderivative at the end points. Removable singularities inside the interval need
no special treatment.
"""
from __future__ import annotations

import sys

import sympy as sp

sys.setrecursionlimit(100000)

b, t = sp.symbols("b t")
_e, _w = sp.symbols("e w")
LA = sp.Function("LA")          # LA(t - e) stands for log|t - e|


# ---------------------------------------------------------------------------
# Step 1: integration over b
# ---------------------------------------------------------------------------
ONE = sp.Integer(1)


def _add(acc, key, coef):
    acc[key] = sp.cancel(acc.get(key, 0) + coef)


def _add_log_abs(acc, expr, coef):
    """acc += coef * log|expr| for a rational function expr of t, split into log|t - e| and constants."""
    expr = sp.factor(sp.together(expr))
    c1, num = sp.factor_list(sp.numer(expr))
    c2, den = sp.factor_list(sp.denom(expr))
    const = sp.Rational(c1) / sp.Rational(c2)
    for factors, sgn in ((num, 1), (den, -1)):
        for f, m in factors:
            p = sp.Poly(f, t)
            if p.degree() != 1:
                raise ValueError(f"non-linear factor {f}: Lemma 6 does not apply")
            lc, c0 = p.all_coeffs()
            const *= lc ** (sgn * m)
            _add(acc, LA(t + c0 / lc), sgn * m * coef)        # log|t - e| with e = -c0/lc
    if abs(const) != 1:
        _add(acc, sp.log(abs(const)), coef)


def integrate_b(f, b_range):
    """int_{b_lo(t)}^{b_hi(t)} f(b, t) db for rational f.

    Returns a dict {key: rational function of t} with keys 1 (rational part), LA(t - e)
    (standing for log|t - e|) and log(c) (constant logarithms).
    """
    f = sp.together(f)
    rat, logs = 0, []                      # antiderivative = rat + sum c * log|L|
    for term in sp.Add.make_args(sp.apart(f, b, full=False)):
        num, den = sp.fraction(sp.factor(term))
        if sp.Poly(den, b).degree() == 0:
            rat += sp.integrate(sp.expand(num / den), b)
            continue
        _, factors = sp.factor_list(den, b)
        linear = [(L, m) for L, m in factors if sp.Poly(L, b).degree() == 1]
        if len(linear) != 1:
            raise ValueError("denominator is not a power of a single linear form in b")
        L, m = linear[0]
        c = sp.cancel(num / sp.cancel(den / L ** m))
        a1 = sp.Poly(L, b).LC()
        if m == 1:
            logs.append((sp.cancel(c / a1), L))
        else:
            rat += c / a1 * L ** (1 - m) / (1 - m)

    acc = {}
    lo, hi = b_range
    if hi == sp.oo:
        # integrability: the coefficients of log b cancel; the rational part has a finite limit
        if sp.cancel(sum(c for c, _ in logs)) != 0:
            raise ValueError("log b does not cancel at b = oo")
        _add(acc, ONE, sp.limit(rat.subs(b, 1 / _e), _e, 0, "+"))
        for c, L in logs:
            _add_log_abs(acc, sp.Poly(L, b).LC(), c)
    else:
        _add(acc, ONE, rat.subs(b, hi))
        for c, L in logs:
            _add_log_abs(acc, L.subs(b, hi), c)
    _add(acc, ONE, -rat.subs(b, lo))
    for c, L in logs:
        _add_log_abs(acc, L.subs(b, lo), -c)
    return {k: v for k, v in acc.items() if v != 0}


# ---------------------------------------------------------------------------
# Step 2: integration over t by finite parts
# ---------------------------------------------------------------------------
def re_li2(q):
    """Re Li_2(q) for rational q, expressed with Li_2 at arguments < 1."""
    q = sp.nsimplify(q)
    if q == 0:
        return sp.Integer(0)
    if q == 1:
        return sp.pi ** 2 / 6
    if q < 1:
        return sp.polylog(2, q)
    return sp.pi ** 2 / 3 - sp.log(q) ** 2 / 2 - sp.polylog(2, 1 / q)


# Antiderivative terms:
#   ('P', g, a, n)      g (t-a)^n
#   ('PL', g, a, n, e)  g (t-a)^n log|t-e|
#   ('L2', g, e)        g log^2|t-e|
#   ('D', g, a, e)      g Re Li_2((t-a)/(e-a))
def _decompose(term):
    """g (t-a)^n (possibly written as g (k t - k a)^n) -> list of (g, a, n)."""
    term = sp.factor(term)
    num, den = sp.fraction(term)
    if not den.has(t):
        p = sp.Poly(sp.expand(term), t)
        return [(cf, 0, m[0]) for m, cf in zip(p.monoms(), p.coeffs())]
    const, factors = sp.factor_list(den, t)
    if len(factors) != 1 or num.has(t):
        raise ValueError(f"unexpected partial fraction term {term}")
    L, m = factors[0]
    k, k0 = sp.Poly(L, t).all_coeffs()
    return [(num / const / k ** m, -k0 / k, -m)]


def _anti_rat(g, a, n):
    return [("P", g / (n + 1), a, n + 1)] if n != -1 else [("PL", g, a, 0, a)]


def _anti_log(g, a, n, e):
    if a == e:
        if n != -1:
            return [("PL", g / (n + 1), e, n + 1, e), ("P", -g / (n + 1) ** 2, e, n + 1)]
        return [("L2", g / 2, e)]
    if n >= 0:                                     # expand (t-a)^n about e
        out = []
        for j in range(n + 1):
            out += _anti_log(g * sp.binomial(n, j) * (e - a) ** (n - j), e, j, e)
        return out
    if n == -1:                                    # the dilogarithm
        return [("PL", g * sp.log(abs(e - a)), a, 0, a), ("D", -g, a, e)]
    out = [("PL", g / (n + 1), a, n + 1, e)]       # n <= -2: integrate by parts
    for term in sp.Add.make_args(sp.apart((t - a) ** (n + 1) / (t - e), t)):
        for gg, aa, nn in _decompose(term):
            out += _anti_rat(-g / (n + 1) * gg, aa, nn)
    return out


def _fp_point(term, x):
    """Finite part of an antiderivative term at a finite point x."""
    kind = term[0]
    if kind == "P":
        _, g, a, n = term
        return g * (x - a) ** n if x != a else (g if n == 0 else 0)
    if kind == "PL":
        _, g, a, n, e = term
        if x != a and x != e:
            return g * (x - a) ** n * sp.log(abs(x - e))
        if x == e:
            return 0
        d = a - e                                  # x == a != e: u^n (log|d| + log(1 + u/d))
        if n == 0:
            return g * sp.log(abs(d))
        if n > 0:
            return 0
        k = -n
        return g * sp.Integer(-1) ** (k + 1) / (k * d ** k)
    if kind == "L2":
        _, g, e = term
        return 0 if x == e else g * sp.log(abs(x - e)) ** 2
    _, g, a, e = term                              # 'D'
    return g * re_li2((x - a) / (e - a))


def _fp_infinity(term, sgn):
    """Finite part at t = sgn * oo."""
    kind = term[0]
    if kind == "P":
        _, g, a, n = term
        return g if n == 0 else 0
    if kind == "PL":
        _, g, a, n, e = term
        if n <= 0:
            return 0
        series = sum(-(e * sgn * _w) ** k / k for k in range(1, n + 1))
        return g * sp.expand(sgn ** n * (1 - a * sgn * _w) ** n * series).coeff(_w, n)
    if kind == "L2":
        return 0
    _, g, a, e = term                              # 'D'
    L = sp.log(abs(e - a))
    if sp.sign(sgn / (e - a)) < 0:
        return g * (-sp.pi ** 2 / 6 - L ** 2 / 2)
    return g * (sp.pi ** 2 / 3 - L ** 2 / 2)


def integrate_t(G, t_range):
    """int_{t_lo}^{t_hi} G(t) dt exactly, for G = integrate_b(...) (a dict, see there)."""
    clogs = sorted([k for k in G if isinstance(k, sp.log)], key=str)
    csyms = sp.symbols(f"c0:{len(clogs)}") if clogs else ()
    R0 = G.get(ONE, 0) + sum(G[k] * c for k, c in zip(clogs, csyms))   # constant logs as symbols
    parts = []
    for k, coef in G.items():
        if k == ONE or isinstance(k, sp.log):
            continue
        parts.append((coef, -k.args[0].subs(t, 0)))     # key LA(t - e): coef * log|t - e|
    R0 = sp.cancel(R0)

    terms = []
    for term in sp.Add.make_args(sp.apart(R0, t)):
        for g, a, n in _decompose(term):
            terms += _anti_rat(g, a, n)
    for coef, e in parts:
        for term in sp.Add.make_args(sp.apart(coef, t)):
            for g, a, n in _decompose(term):
                terms += _anti_log(g, a, n, e)

    lo, hi = t_range
    v_hi = sum(_fp_infinity(tm, 1) for tm in terms) if hi == sp.oo else sum(_fp_point(tm, hi) for tm in terms)
    v_lo = sum(_fp_infinity(tm, -1) for tm in terms) if lo == -sp.oo else sum(_fp_point(tm, lo) for tm in terms)
    return sp.expand((v_hi - v_lo).xreplace(dict(zip(csyms, clogs))))


def integrate_region(f, region):
    """iint_region f(b, t) db dt, exactly."""
    return integrate_t(integrate_b(f, region.b_range), region.t_range)


# ---------------------------------------------------------------------------
# Presentation of the constants
# ---------------------------------------------------------------------------
_L13 = sp.polylog(2, sp.Rational(1, 3))
_REDUCTIONS = {
    # Euler reflection
    sp.polylog(2, sp.Rational(2, 3)): sp.pi ** 2 / 6 - sp.log(sp.Rational(1, 3)) * sp.log(sp.Rational(2, 3)) - _L13,
    # from Li2(z)+Li2(-z) = Li2(z^2)/2 and Li2(1/3) - Li2(1/9)/6 = pi^2/18 - log^2(3)/6
    sp.polylog(2, sp.Rational(-1, 3)): 2 * _L13 - sp.pi ** 2 / 6 + sp.log(3) ** 2 / 2,
}


def normal_form(v):
    """Expand logs into log 2, log 3 and reduce Li_2(2/3), Li_2(-1/3) to Li_2(1/3)."""
    v = sp.expand(v).xreplace(_REDUCTIONS)
    return sp.expand(sp.expand_log(sp.expand(v), force=True))
