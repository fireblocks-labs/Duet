"""Shares: the table chi_sh, its moment bound, the spectral test and the constants U, p_good.

Paper: Definition 4.1 (Adm), Definition 4.2 (Good), lem:adm, lem:joiner (App. B), lem:precert (App. D).

The bounds U_A, U_B are certified in exact rational arithmetic (no floating point in the inequalities).
The spectrum, the Monte Carlo quantiles and the singular-value comparison use floating point.

    python3 shares.py
"""
import math
from fractions import Fraction as F

import numpy as np

import duet44 as P


# ---------------------------------------------------------------- the table
def masses():
    """Exact masses p(a) for a in [-6, 6]."""
    p = {0: F(P.TABLE[0], 2**64)}
    for a in range(1, len(P.TABLE)):
        p[a] = p[-a] = F(P.TABLE[a], 2**64)
    return p


def table_checks():
    """Normalization, variance, and the moment bound E[X^{2a}] <= v^a (2a-1)!! for a = 1..27,
    with v(2a+1) >= 55 v > 36 = 6^2 for the larger a (proof of lem:joiner)."""
    assert P.TABLE[0] + 2 * sum(P.TABLE[1:]) == 2**64
    p = masses()
    var = sum(a * a * w for a, w in p.items())
    dfact = 1
    for a in range(1, 28):
        dfact *= 2 * a - 1
        moment = sum(x**(2 * a) * w for x, w in p.items())
        assert moment <= P.V**a * dfact, a
    assert 55 * P.V > 36 and 2 * 27 + 1 == 55
    return dict(variance=var, pmax=p[0], p6=p[6])


def sample(rng, shape):
    p = np.array([float(x) for x in P.TABLE]) / 2.0**64
    vals = np.arange(-P.TCUT, P.TCUT + 1)
    probs = np.concatenate([p[:0:-1], p])
    return rng.choice(vals, size=shape, p=probs / probs.sum())


# ---------------------------------------------------------------- spectrum (Definition 4.1)
_ZETA = np.exp(1j * np.pi * np.arange(P.n) / P.n)


def spectrum(x):
    """x: integer array (..., polys, n). Returns d_j = sum_i |x_i(zeta_j)|^2 for j in [n/2]."""
    e = np.abs(P.n * np.fft.ifft(x * _ZETA, axis=-1))**2     # x(zeta^{2j+1}), j = 0..n-1
    return e.sum(axis=-2)[..., :P.n // 2]                     # j and n-1-j are conjugate


def topsum(dvec, nu=float(P.NU)):
    s = -np.sort(-dvec, axis=-1)
    f = int(nu)
    return s[..., :f].sum(axis=-1) + (nu - f) * s[..., f]


def certified_bound(x):
    """sqrt((2 tau^2/n) TopSum(d(x_b))) per block; x: (..., l+k, n)."""
    c = 2 * P.tau**2 / P.n
    return (np.sqrt(c * topsum(spectrum(x[..., :P.l, :]))),
            np.sqrt(c * topsum(spectrum(x[..., P.l:, :]))))


def sv_bound(x):
    """Bound sqrt(tau) * s_max of the largest singular value: sqrt(tau max_j d_j) per block."""
    return (np.sqrt(P.tau * spectrum(x[..., :P.l, :]).max(axis=-1)),
            np.sqrt(P.tau * spectrum(x[..., P.l:, :]).max(axis=-1)))


# ---------------------------------------------------------------- U (Section 5.3), exact
def exp_lower(x, terms=200):
    """A rational lower bound on exp(x) for rational x > 0 (Taylor polynomial)."""
    assert x > 0
    term = total = F(1)
    for i in range(1, terms):
        term *= x / i
        total += term
    return total


def U_exact(bounds_sq_lo, theta, v=P.V, jt=P.J_TAU, slack=P.SLACK):
    """Rational upper bound on U = C(n/2, j) sum_b e^{-theta A_b} (1 - 2 n theta v)^{-j l_b},
    A_b = (1 - slack) j B_b^2 / tau, from rational lower bounds on B_b^2."""
    h = 1 - 2 * P.n * theta * v
    assert 0 < h < 1
    tot = F(0)
    for b2, lb in zip(bounds_sq_lo, (P.l, P.k)):
        A = (1 - slack) * jt * b2 / P.tau
        tot += 1 / (exp_lower(theta * A) * h**(jt * lb))
    return math.comb(P.n // 2, jt) * tot


def U_float(bounds, theta, v=float(P.V), jt=P.J_TAU, slack=float(P.SLACK)):
    h = 1 - 2 * P.n * theta * v
    if not 0 < h < 1:
        return math.inf
    s = sum(math.exp(-theta * (1 - slack) * jt * b * b / P.tau - jt * lb * math.log(h))
            for b, lb in zip(bounds, (P.l, P.k)))
    return math.comb(P.n // 2, jt) * s


def best_theta(bounds, jt=P.J_TAU):
    """theta minimizing U_float (golden section on (0, 1/(2nv)))."""
    lo, hi = 1e-9, (1 - 1e-12) / (2 * P.n * float(P.V))
    g = (math.sqrt(5) - 1) / 2
    for _ in range(200):
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        if math.log(U_float(bounds, a, jt=jt)) < math.log(U_float(bounds, b, jt=jt)):
            hi = b
        else:
            lo = a
    return (lo + hi) / 2


def BA1_minus_Bv_sq_lo():
    """Rational lower bound on (B^A_1 - B_v)^2, using 8 sqrt(39) < 49.96."""
    assert F(4996, 100)**2 > P.W_A**2 * F(P.tau, P.l)          # B_v < 49.96
    return (P.BA[0] - F(4996, 100))**2


def U_A():
    return U_exact((BA1_minus_Bv_sq_lo(), F(P.BA[1])**2), P.THETA_A)


def U_B():
    return U_exact((F(P.BB[0])**2, F(P.BB[1])**2), P.THETA_B)


def p_good_lower(eps=P.EPS_A):
    """p_good^A >= 1 - U_A / eps_A (lem:adm(c))."""
    return 1 - U_A() / eps


def honest_enrollments(E=P.E, eps=P.EPS_A):
    """lem:joiner: (E+1) U_B / (1 - eps_A), and one check U_B / (1 - eps_A)."""
    one = U_B() / (1 - eps)
    return one, (E + 1) * one


def precert(N=P.N_SLOTS):
    """lem:precert: N U_A, 1/(1 - N U_A), N U_B / (1 - N U_A)."""
    ua, ub = U_A(), U_B()
    return N * ua, 1 / (1 - N * ua), N * ub / (1 - N * ua)


# ---------------------------------------------------------------- comparisons
def sv_bounds_matching():
    """E-04: least integer bounds for the largest-singular-value test (|J| = 1) that reach the
    failure bounds U_A and U_B of the spectral test, each with its own best theta."""
    target_A = U_float((P.BA[0] - P.B_V, P.BA[1]), float(P.THETA_A))
    target_B = U_float(P.BB, float(P.THETA_B))
    out = []
    for target in (target_A, target_B):
        B = 300
        while True:
            th = best_theta((B, B), jt=1)
            if U_float((B, B), th, jt=1) <= target:
                break
            B += 1
        out.append(B)
    return tuple(out), (target_A, target_B)


def base_share_quantile(qtl=0.95, trials=200000, seed=5, batch=5000):
    """T-08: quantile of max_b of the certified bound over base shares s <- chi_sh^{l+k}."""
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(trials // batch):
        s = sample(rng, (batch, P.l + P.k, P.n))
        b1, b2 = certified_bound(s)
        vals.append(np.maximum(b1, b2))
    vals = np.concatenate(vals)
    return float(np.quantile(vals, qtl)), vals


if __name__ == "__main__":
    t = table_checks()
    print(f"table: variance {float(t['variance']):.6f}, max mass {float(t['pmax']):.4f}, "
          f"p(6) = 2^{math.log2(t['p6']):.1f}; moment bound v = {float(P.V)} for a <= 27")
    print(f"theta* for A: {best_theta((P.BA[0] - P.B_V, P.BA[1])):.4e}, "
          f"for B: {best_theta(P.BB):.4e}")
    print(f"U_A < {float(U_A()):.5e} at theta_A = {float(P.THETA_A)}; "
          f"U_B < {float(U_B()):.5e} at theta = {float(P.THETA_B)}")
    for name, e in (("2^-14", P.EPS_A),):
        print(f"eps_A = {name}: p_good >= {float(p_good_lower(e)):.5f}")
    one, tot = honest_enrollments()
    print(f"one honest check fails w.p. <= 2^{math.log2(one):.2f}; E+1 = 1025 checks: 2^{math.log2(tot):.3f}")
    nu, c0, nub = precert()
    print(f"N = 1025: N U_A = {float(nu):.4e}, 1/(1 - N U_A) = {float(c0):.5f}, "
          f"N U_B/(1 - N U_A) = 2^{math.log2(nub):.3f}")
    (sa, sb), _ = sv_bounds_matching()
    print(f"singular-value test: bounds {sa} (A) and {sb} (B) in place of 504 and 568")
    b0, _ = base_share_quantile()
    print(f"0.95 quantile of the certified bound of a base share: {b0:.1f}")
