#!/usr/bin/env python3
"""Hardness of HintMLWE_m for ML-DSA-44 shares: posterior statistics and the
homogeneous-model estimates of Table 3 (Section 6.1).

Two independent pieces:

1. The exact posterior of one coefficient of s^B given m hints, computed from
   the share table chi_sh = chi_off of Table 2 (no Gaussian approximation).
   It gives the width sigma', the root-mean-square posterior standard
   deviation, the probability that the hints determine a coefficient, and the
   per-class decomposition that hybrid_estimate.py guesses from.

2. The homogeneous model: MLWE of dimension n = 1024 over Z_q with secret and
   error of width sigma', which is what the DDGR20 heuristic prescribes once
   the attacker re-centres on the posterior mean. Costs come from the lattice
   estimator (primal uSVP, BDD, BDD hybrid with and without MITM, dual, dual
   hybrid), in the MATZOV22 classical and ChaLoy21 quantum cost models.

Usage (Sage environment, with a lattice-estimator checkout):

    ESTIMATOR=/path/to/lattice-estimator sage -python lattice_estimate.py stats
    ESTIMATOR=/path/to/lattice-estimator sage -python lattice_estimate.py classical
    ESTIMATOR=/path/to/lattice-estimator sage -python lattice_estimate.py quantum

"stats" needs no estimator. The estimator modes take the hint counts to run as
further arguments (default 0 1 2 3 4) and always estimate an ML-DSA-44 key
first as the calibration point. Pass --rms to feed the estimator the
root-mean-square posterior standard deviation instead of sigma'.
"""
import os
import sys
from itertools import combinations_with_replacement
from math import factorial, log2, prod, sqrt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.environ.get("ESTIMATOR", "lattice-estimator"))

import duet44 as P                                               # noqa: E402
from posterior import sigma_prime                                # noqa: E402
from shares import masses                                        # noqa: E402

N, Q, K_MOD, L_MOD = P.n, P.q, P.k, P.l
COEFFS = P.N1 + P.N2               # 2048 coefficients of s^B
TAIL = P.TCUT                      # table support is [-TAIL, TAIL]


# ----------------------------------------------------------------- share table
def share_law():
    """chi_sh as a dict value -> probability, from the dyadic table of Table 2."""
    return {a: float(w) for a, w in masses().items()}


# ------------------------------------------------------------- exact posterior
def posterior_classes(m):
    """Exact posterior of a coefficient a of s^B given m hints h_j = a - o_j.

    a, o_1, ..., o_m are independent with law chi_sh, so

        Pr[a | h] is proportional to chi_sh(a) * prod_j chi_sh(a - h_j),

    a law on Z that depends on h only through the posterior it induces. Hint
    vectors are enumerated as multisets over [-2*TAIL, 2*TAIL] and grouped by
    that law up to translation. Returns a list of classes

        (weight, variance, probabilities sorted in decreasing order)

    with weights summing to 1. The attacker sees h, hence knows the class of
    every coefficient.
    """
    p = share_law()
    vals = sorted(p)
    classes = {}
    for hs in combinations_with_replacement(range(-2 * TAIL, 2 * TAIL + 1), m):
        counts = {h: hs.count(h) for h in set(hs)}
        mult = factorial(m) // prod(factorial(c) for c in counts.values())
        w = {}
        for a in vals:
            t = p[a]
            for h in hs:
                t *= p.get(a - h, 0.0)
                if t == 0.0:
                    break
            if t > 0.0:
                w[a] = t
        tot = sum(w.values())
        if tot == 0.0:
            continue
        mode = max(w, key=w.get)
        key = tuple(sorted((a - mode, round(v / tot, 12)) for a, v in w.items()))
        mean = sum(a * v for a, v in w.items()) / tot
        var = sum(a * a * v for a, v in w.items()) / tot - mean * mean
        probs = tuple(sorted((v / tot for v in w.values()), reverse=True))
        entry = classes.setdefault(key, [0.0, max(var, 0.0), probs])
        entry[0] += mult * tot
    out = [(w, v, pr) for w, v, pr in classes.values()]
    assert abs(sum(w for w, _, _ in out) - 1.0) < 1e-9
    return sorted(out, key=lambda c: -c[2][0])          # most concentrated first


def rms_posterior_sd(classes):
    return sqrt(sum(w * v for w, v, _ in classes))


def determined_probability(classes):
    """Probability that the hints leave a coefficient with a single value."""
    return sum(w for w, _, pr in classes if len(pr) == 1)


def nonzero_fraction(std):
    """Pr[x != 0] for the discrete Gaussian over Z of standard deviation std.

    The estimator approximates it by 1 - 1/(sqrt(2 pi) std). That formula is
    inaccurate below std about 0.5 and vanishes below 0.4, which would make the
    hybrid attacks treat the secret as zero, so we override it with this value.
    """
    import math
    lo, hi = 1e-3, std + 2
    for _ in range(100):
        s = (lo + hi) / 2
        w = [math.exp(-x * x / (2 * s * s)) for x in range(-30, 31)]
        v = sum(x * x * wi for x, wi in zip(range(-30, 31), w)) / sum(w)
        lo, hi = (s, hi) if v < std * std else (lo, s)
    return 1 - w[30] / sum(w)


# ---------------------------------------------------------------- the estimator
def gaussian_secret(std):
    """ND.DiscreteGaussian(std) with the nonzero fraction of width std."""
    from estimator import ND
    X = ND.DiscreteGaussian(float(std))
    X._density = nonzero_fraction(float(std))
    return X


def estimate(std, mode, n=N * L_MOD, samples=N * K_MOD, tag=""):
    """Cost of every estimator attack on MLWE_n of width std, in bits."""
    from estimator import LWE, RC
    from sage.all import log
    if std is None:
        from estimator import ND
        X = ND.Uniform(-2, 2)             # an ML-DSA-44 key, the calibration point
    else:
        X = gaussian_secret(std)
    P = LWE.Parameters(n=n, q=Q, Xs=X, Xe=X, m=samples, tag=tag)
    rc = RC.MATZOV if mode == "classical" else RC.ChaLoy21
    r = LWE.estimate(P, red_cost_model=rc, deny_list=("arora-gb", "bkw"),
                     quiet=True, jobs=int(os.environ.get("JOBS", "1")))
    return {k: float(log(v["rop"], 2)) for k, v in r.items()}


# ------------------------------------------------------------------------ main
def print_stats(ms):
    print(f"share table: variance {sum(a * a * v for a, v in share_law().items()):.6f}, "
          f"support [-{TAIL},{TAIL}]")
    print(f"{'m':>3} {'sigma_prime':>12} {'RMS post SD':>12} {'ratio':>8} "
          f"{'classes':>8} {'Pr[determined], 1 coeff':>24} {'over 2048':>12}")
    for m in ms:
        cl = posterior_classes(m)
        sp, rms = sigma_prime(m), rms_posterior_sd(cl)
        d = determined_probability(cl)
        dd = f"2^{log2(d):.1f}" if d > 0 else "0"
        dn = f"2^{log2(COEFFS * d):.1f}" if d > 0 else "0"
        print(f"{m:>3} {sp:>12.4f} {rms:>12.4f} {rms / sp:>8.4f} {len(cl):>8} "
              f"{dd:>24} {dn:>12}")
    for m in ms:
        if m == 0:
            continue
        cl = posterior_classes(m)
        print(f"\nm = {m}: cost of guessing the posterior mode, most concentrated "
              f"coefficients first")
        print(f"    {'bits per coefficient':>22} {'share':>8} {'cumulative':>11} "
              f"{'sd':>8}")
        acc, shown = 0.0, {}
        for w, v, pr in cl:
            shown.setdefault(round(-log2(pr[0]), 2), [0.0, v])[0] += w
        for cost, (w, v) in sorted(shown.items()):
            if w < 1e-4:
                continue
            acc += w
            print(f"    {cost:>22.3f} {w:>8.4f} {acc:>11.4f} {sqrt(v):>8.4f}")


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "stats"
    args = [a for a in sys.argv[2:] if not a.startswith("--")]
    ms = [int(a) for a in args] if args else [0, 1, 2, 3, 4]
    if mode == "stats":
        return print_stats(ms)
    use_rms = "--rms" in sys.argv
    out = estimate(None, mode, tag="ML-DSA-44 key")
    best = min(out, key=out.get)
    print(f"{mode} ML-DSA-44 key: {best} {out[best]:.1f} "
          f"{ {k: round(v, 1) for k, v in out.items()} }", flush=True)
    for m in ms:
        std = rms_posterior_sd(posterior_classes(m)) if use_rms else sigma_prime(m)
        out = estimate(std, mode, tag=f"m={m}")
        best = min(out, key=out.get)
        print(f"{mode} m={m} sigma={std:.4f} density={nonzero_fraction(std):.3f}: "
              f"{best} {out[best]:.1f} { {k: round(v, 1) for k, v in out.items()} }",
              flush=True)


if __name__ == "__main__":
    main()
