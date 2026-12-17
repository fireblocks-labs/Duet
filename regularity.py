"""Regularity of commitments (lem:regularity, App. A) for ML-DSA-44 with sigma = (22000, 7000).

Writes S = sum_{t=1}^n C(n,t) Upsilon_t = eps_reg.
  numeric()   evaluates log2 S with mpmath (diagnostic, prints the dominant term t = n);
  certify()   encloses S in exact rational arithmetic, with pi and e enclosed by rationals;
  crt_check() checks the slot isomorphism of R_q used in the proof (all n^2 pairings).

    python3 regularity.py
"""
from fractions import Fraction as F
from math import factorial, isqrt

from mpmath import mp, mpf, log, sqrt, pi, e, binomial, inf

import duet44 as P

mp.dps = 50
N, Q = P.n, P.q
WIDTHS = P.SIGMA


# ---------------------------------------------------------------- numeric evaluation
def _log2(x):
    return log(x, 2)


def _log2_theta_tail(lam, n):
    """log2 of C^n/(1 - C^n), the bound on Theta - 1 for lambda_1 >= lam (Ban93); inf if void."""
    c = lam / sqrt(n)
    if c <= 1 / sqrt(2 * pi):
        return inf
    lnC = log(c * sqrt(2 * pi * e)) - pi * c * c
    if lnC >= 0:
        return inf
    x = mp.exp(n * lnC)
    return (n * lnC - log(1 - x)) / log(2)


def _log2_one_plus(l2):
    return _log2(1 + mpf(2)**l2) if l2 != inf else inf


def numeric(k=P.k, l=P.l, sig=WIDTHS, n=N, q=mpf(Q)):
    """Returns (log2 S, t of the largest term, log2 of that term)."""
    s = [sqrt(2 * pi) * sig[0], sqrt(2 * pi) * sig[1]]
    lq = _log2(q)
    dual = [[None] + [-t * lq + _log2_one_plus(_log2_theta_tail(s[b] * q**(-mpf(t) / n), n))
                      for t in range(1, n + 1)] for b in range(2)]
    primal = [[None] + [-n * _log2(s[b]) + _log2_one_plus(_log2_theta_tail(q**(mpf(t) / n) / s[b], n))
                        for t in range(1, n + 1)] for b in range(2)]
    g = [[None] * (n + 1) for _ in range(2)]
    for b in range(2):
        best = mpf(0)
        for t in range(1, n + 1):
            best = min(best, dual[b][t])
            g[b][t] = min(best, primal[b][t])
    total, worst = mpf(0), (None, -inf)
    for t in range(1, n + 1):
        opt1 = l * g[0][t] + k * t * lq + k * g[1][t]
        tail2 = _log2_theta_tail(s[1] * q**(-mpf(t) / n), n)
        opt2 = _log2(k) + tail2 + (k - 1) * _log2_one_plus(tail2) if tail2 != inf else inf
        term = min(opt1, opt2) + _log2(binomial(n, t))
        total += mpf(2)**term
        if term > worst[1]:
            worst = (t, term)
    return float(_log2(total)), worst[0], float(worst[1])


# ---------------------------------------------------------------- exact certificate
def _pi_interval():
    def atan_sum(d, m):
        return sum(F((-1)**i, (2 * i + 1) * d**(2 * i + 1)) for i in range(m))
    lo, hi = F(314159265, 10**8), F(314159266, 10**8)        # Machin's formula
    assert lo < 16 * atan_sum(5, 8) - 4 * atan_sum(239, 3)
    assert hi > 16 * atan_sum(5, 9) - 4 * atan_sum(239, 2)
    return lo, hi


def certify(k=P.k, l=P.l, p=7015690, w=2):
    """Asserts 2^{-(p+w)/1000} < S < 2^{-p/1000} for S = sum_t C(n,t) Gamma_t, so that
    log2 eps_reg = log2 S. Returns the certified interval of log2 S."""
    n, q = N, Q
    lo, hi = _pi_interval()
    e_lo = F(2718, 1000)
    assert e_lo < sum(F(1, factorial(i)) for i in range(8))
    for lam, bits in [(7, 1), (8, 17), (64, 16000)]:
        # C(lambda)^n = (2 pi lambda^2/n)^(n/2) exp(n/2 - pi lambda^2) < 2^-bits
        exponent = int(lo * lam**2 - n // 2)
        assert exponent > 0
        assert (2 * hi * lam**2 / n)**(n // 2) * 2**bits < e_lo**exponent
    a, b = [(2 * lo * s * s)**(n // 2) for s in WIDTHS]       # sigma_hat_b^n, both ends of pi
    A, B = [(2 * hi * s * s)**(n // 2) for s in WIDTHS]
    assert b > 64**n * q**90
    assert a > 7**n * q**144 and b > 7**n * q**125
    assert q**189 > 7**n * B
    assert q**209 > 8**n * max(A, B)
    assert max(A, B) < q**n
    small = F(2**n, 2**15990)                                  # beta^k - 1 <= k C^n beta^k
    assert k * (1 + F(1, 2**16))**k < 2**10
    worst = max(k * t - l * min(t, 144) - k * min(t, 125) for t in range(91, 189))
    mid = 2**(n + k + l) * F(q)**worst
    high = 2**(n + k + l) * F(q)**(k * 208 - l * 144) / b**k
    last = (1 + F(1, 2**16))**(l + k) * (1 + q**k)**n / (a**l * b**k)
    lower = q**(k * n) / (A**l * B**k)
    upper = small + mid + high + last
    # compare with 2^{-p/1000} through integer 1000th powers of dyadic roundings
    bits = p // 1000 + 80
    low = (lower * 2**bits).__floor__()
    upp = -((-upper * 2**bits).__floor__())
    assert 2**(1000 * bits - p - w) < low**1000 <= upp**1000 < 2**(1000 * bits - p)
    return -(p + w) / 1000, -p / 1000


def crt_check():
    """q prime, q = 1 mod 2n, and the n slot maps invert (inverse pairing of all n^2 entries)."""
    n, q = N, Q
    assert all(q % dd for dd in range(2, isqrt(q) + 1)) and (q - 1) % (2 * n) == 0
    z = [pow(1753, 2 * j + 1, q) for j in range(n)]
    assert len(set(z)) == n and all(pow(r, n, q) == q - 1 for r in z)
    rows = [[pow(r, i, q) for i in range(n)] for r in z]
    for j, r in enumerate(z):
        inv = n - 1 - j
        assert r * z[inv] % q == 1
        coeff = rows[inv]
        shifted = [-coeff[-1]] + coeff[:-1]
        assert all((u - r * v) % q == 0 for u, v in zip(shifted, coeff))
        for i, row in enumerate(rows):
            assert sum(x * y for x, y in zip(row, coeff)) % q == n * (i == j)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that the assertions are checked.")
    crt_check()
    s, t, term = numeric()
    print(f"numeric: log2 S = {s:.2f} (largest term t = {t}: {term:.2f}), log2 eps_reg = {s:.2f}")
    a, b = certify()
    print(f"certified: {a:.3f} < log2 S < {b:.3f}, so {a:.3f} < log2 eps_reg < {b:.3f}")
