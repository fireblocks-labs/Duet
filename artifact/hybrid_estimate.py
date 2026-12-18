#!/usr/bin/env python3
"""Hybrid attack on HintMLWE_m with the exact posterior (Section 6.1, Table 3).

The homogeneous model of lattice_estimate.py gives every coefficient of s^B the
same posterior width sigma'. The true posterior is a mixture: the hints h leave
each coefficient in one of the classes that lattice_estimate.posterior_classes
computes, and the attacker knows which. A hybrid attack in the sense
of [HG07] guesses the coefficients of the most concentrated classes and runs a
lattice attack on the rest.

The attack we cost is

  1. order the n = 1024 coefficients of the secret block s_1 by the largest
     probability of their posterior, most concentrated first;
  2. guess zeta of them, enumerating, for a coefficient of class c, the j_c
     most likely values of its posterior. The guessing set has size
     prod_c j_c^(coefficients of class c guessed) and contains the secret with
     probability prod_c M_c(j_c)^(same), where M_c(j) is the mass of the j most
     likely values. We optimise (j_c) by a Lagrange multiplier mu;
  3. solve the remaining LWE instance in dimension n - zeta with the estimator's
     primal hybrid, with and without Babai lifting and the MITM speedup
     (lwe_primal.PrimalHybrid.cost with this guessing set), re-centred on the
     posterior mean and with the width of the unguessed coefficients.

Two conventions. The guess is taken in the secret block alone: a guessed error
coefficient gives one exact equation in the secret, which removes one unknown
and consumes one sample, so it is dominated by a guess in the secret block.
The width handed to the estimator is the root-mean-square posterior standard
deviation of all 2 n - zeta coefficients that were not guessed, which is the
DDGR20 heuristic of Section 6.1 applied to the reduced instance.

The cost of the whole attack, including the repetitions that the hit
probability forces, is minimised over zeta, mu and the estimator's own
parameters (block size beta, lattice dimension d). zeta = 0 is the plain BDD
attack in the homogeneous model, so the search never costs more than that.

Usage (Sage environment, with a lattice-estimator checkout):

    ESTIMATOR=/path/to/lattice-estimator sage -python hybrid_estimate.py classical 1 2 3
    ESTIMATOR=/path/to/lattice-estimator sage -python hybrid_estimate.py quantum 1 2 3
    ESTIMATOR=/path/to/lattice-estimator sage -python hybrid_estimate.py validate

"validate" reproduces two estimator docstring examples with this driver, which
checks that the guessing set, the beta search and the dimension search are
passed to the estimator the way its own primal_hybrid passes them.
"""
import os
import sys
from functools import partial
from math import log2, sqrt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.environ.get("ESTIMATOR", "lattice-estimator"))

from lattice_estimate import (N, Q, K_MOD, L_MOD, posterior_classes,   # noqa: E402
                              rms_posterior_sd, nonzero_fraction)
from posterior import sigma_prime                                     # noqa: E402

N_SEC = N * L_MOD                  # 1024 coefficients of the secret block s_1
N_SAMPLES = N * K_MOD              # 1024 coefficients of the error block s_2
MU_GRID = (1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.02)
MAX_LOG_SEARCH = 400.0             # a guessing set this large is never optimal


# ------------------------------------------------------------- the guessing set
def best_candidate_count(probs, mu):
    """j and M_c(j) maximising log M_c(j) - mu log j over the posterior probs."""
    best, acc = (1, probs[0]), 0.0
    score = None
    for j, p in enumerate(probs, start=1):
        acc += p
        s = log2(acc) - mu * log2(j)
        if score is None or s > score:
            score, best = s, (j, acc)
    return best


def guess_plan(classes, zeta, mu, n_sec=N_SEC, n_err=N_SAMPLES):
    """Cost of guessing the zeta most concentrated coefficients of the secret.

    Returns (log2 of the guessing set size, log2 of the hit probability, width
    of the coefficients that were not guessed).
    """
    total_var = sum(w * v for w, v, _ in classes)
    log_s = log_p = guessed_var = 0.0
    left = float(zeta)
    for w, v, pr in classes:
        if left <= 0:
            break
        cnt = min(n_sec * w, left)
        if cnt <= 0:
            continue
        j, mass = best_candidate_count(pr, mu)
        log_s += cnt * log2(j)
        log_p += cnt * log2(mass)
        guessed_var += cnt * v
        left -= cnt
    rest = n_sec + n_err - zeta
    res = sqrt(max((n_sec + n_err) * total_var - guessed_var, 0.0) / rest)
    return log_s, log_p, res


# ------------------------------------------------------------------- estimator
def _cost(params, zeta, log_s, log_p, babai, mitm, rc, rsm, samples, max_beta):
    """Minimise PrimalHybrid.cost over beta and d for a fixed guessing set."""
    from estimator.lwe_primal import PrimalHybrid
    from estimator.util import local_minimum
    from estimator.cost import Cost
    from sage.all import RR, oo

    f = partial(PrimalHybrid.cost, params=params, zeta=zeta, babai=babai, mitm=mitm,
                m=samples, red_shape_model=rsm, red_cost_model=rc,
                search_space=RR(2)**log_s, hit_probability=RR(2)**log_p)
    with local_minimum(40, max_beta, precision=2, suppress_bounds_warning=True) as it:
        for beta in it:
            it.update(f(beta=beta))
        for beta in it.neighborhood:
            it.update(f(beta=beta))
        cost = it.y
    if cost is None or cost["rop"] == oo:
        return Cost(rop=oo)
    lo = params.n - zeta
    if lo < cost["d"] + 1:
        with local_minimum(lo, cost["d"] + 1, suppress_bounds_warning=True) as it:
            for d in it:
                it.update(f(beta=cost["beta"], d=d))
            if it.y is not None and it.y["rop"] < cost["rop"]:
                cost = it.y
    return cost


def instance(sigma, n=N_SEC, samples=N_SAMPLES, tag=""):
    from estimator import LWE, ND
    X = ND.DiscreteGaussian(float(sigma))
    X._density = nonzero_fraction(float(sigma))
    return LWE.Parameters(n=n, q=Q, Xs=X, Xe=X, m=samples, tag=tag)


VARIANTS = (("bdd_hybrid", False, False),
            ("babai_hybrid", True, False),
            ("babai_mitm_hybrid", True, True))


def hybrid(m, mode, verbose=True):
    """Cheapest hybrid attack on HintMLWE_m, in bits, over zeta and mu."""
    from estimator import RC
    from estimator.lwe_primal import primal_usvp
    from estimator.conf import red_shape_model as rsm
    from sage.all import log, oo

    rc = RC.MATZOV if mode == "classical" else RC.ChaLoy21
    classes = posterior_classes(m)
    best = None
    done = set()

    def run(zeta):
        nonlocal best
        _, _, res = guess_plan(classes, zeta, MU_GRID[0])
        params = instance(res, tag=f"m={m},zeta={zeta}")
        samples = params.m + params.n
        max_beta = primal_usvp(params, red_shape_model=rsm, red_cost_model=rc,
                               optimize_d=False)["beta"]
        local, plans = None, set()
        for mu in MU_GRID:
            log_s, log_p, _ = guess_plan(classes, zeta, mu)
            if log_s > MAX_LOG_SEARCH or (round(log_s, 6), round(log_p, 6)) in plans:
                continue
            plans.add((round(log_s, 6), round(log_p, 6)))
            for name, babai, mitm in VARIANTS:
                if zeta == 0 and (babai or mitm):
                    continue
                c = _cost(params, zeta, log_s, log_p, babai, mitm, rc, rsm,
                          samples, max_beta)
                if c["rop"] == oo:
                    continue
                bits = float(log(c["rop"], 2))
                row = (bits, zeta, mu, name, float(res), log_s, log_p,
                       int(c["beta"]), int(c["d"]))
                if local is None or bits < local[0]:
                    local = row
                if best is None or bits < best[0]:
                    best = row
        if verbose and local:
            print(f"    zeta={local[1]:>5} width={local[4]:.4f} best {local[0]:7.1f} "
                  f"({local[3]}, mu={local[2]}, log2|S|={local[5]:.1f}, "
                  f"log2 p={local[6]:.1f}, beta={local[7]}, d={local[8]})", flush=True)
        return local

    def sweep(points):
        for zeta in points:
            if zeta not in done and 0 <= zeta < N_SEC:
                done.add(zeta)
                run(zeta)

    sweep([0] + list(range(64, N_SEC, 64)))
    sweep(range(best[1] - 56, best[1] + 57, 16))
    sweep(range(best[1] - 12, best[1] + 13, 4))
    return best


def guess_then_estimate(m, mode, grid=(0, 64, 128, 256), verbose=True):
    """Guess the mode of zeta coefficients, then run every attack on the rest.

    The reduced instance is solved from scratch for each guess, so its cost is
    multiplied by the repetitions that the hit probability forces. This covers
    the dual attacks, which the primal hybrid above does not. The guessing set
    is one vector, the posterior mode of each guessed coefficient, so the only
    charge beyond the reduced instance is those repetitions.
    """
    from lattice_estimate import estimate
    classes = posterior_classes(m)
    best = None
    for zeta in grid:
        log_s, log_p, res = guess_plan(classes, zeta, 1.0)
        assert log_s == 0.0
        out = estimate(res, mode, n=N_SEC - zeta, tag=f"m={m},zeta={zeta}")
        name = min(out, key=out.get)
        base = out[name]
        bits = base + (0.0 if log_p > -1e-9 else log2(4.605) - log_p)
        if best is None or bits < best[0]:
            best = (bits, zeta, 1.0, name, float(res), log_s, log_p)
        if verbose:
            print(f"    zeta={zeta:>5} width={res:.4f} reduced {name} {base:.1f} "
                  f"+ log2 repetitions {bits - base:.1f} = {bits:.1f}", flush=True)
    return best


# ------------------------------------------------------------------- validation
def validate():
    """Reproduce estimator docstring examples with this driver."""
    from estimator import LWE, ND, schemes, RC
    from estimator.conf import red_shape_model as rsm
    from estimator.lwe_primal import primal_usvp
    from estimator.prob import guessing_set_and_hit_probability
    from sage.all import log, oo

    params = schemes.Kyber512.updated(Xs=ND.SparseTernary(16)).normalize()
    for babai, mitm, want in ((False, False, 87.7), (True, False, 88.2), (True, True, 85.4)):
        ref = LWE.primal_hybrid(params, babai=babai, mitm=mitm, red_cost_model=RC.MATZOV)
        samples = params.m + params.n if params.Xs <= params.Xe else params.m
        max_beta = primal_usvp(params, red_shape_model=rsm, red_cost_model=RC.MATZOV,
                               optimize_d=False)["beta"]
        zeta = int(ref["zeta"])
        got = oo
        for hw in range(0, min(zeta, params.Xs.hamming_weight) + 1):
            S, p = guessing_set_and_hit_probability(zeta, params.Xs, hw)
            if S == 0 or p == 0:
                continue
            c = _cost(params, zeta, float(log(S, 2)) if S > 1 else 0.0,
                      float(log(p, 2)), babai, mitm, RC.MATZOV, rsm, samples, max_beta)
            if c["rop"] < got:
                got = c["rop"]
        print(f"babai={babai} mitm={mitm}: estimator {float(log(ref['rop'], 2)):.1f} "
              f"(doc {want}), this driver at its zeta={zeta}: {float(log(got, 2)):.1f}")


# ------------------------------------------------------------------------ main
def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "classical"
    if mode == "validate":
        return validate()
    ms = [int(a) for a in sys.argv[2:] if not a.startswith("--")] or [1, 2, 3]
    if "--reduced-only" in sys.argv:
        for mo in ("classical", "quantum") if mode == "both" else (mode,):
            for m in ms:
                print(f"  m={m} {mo} guess + full sweep:", flush=True)
                r = guess_then_estimate(m, mo)
                print(f"  m={m} {mo} best: {r[0]:.1f} bits at zeta={r[1]} ({r[3]})",
                      flush=True)
        return
    print(f"{mode}: hybrid attack with the exact posterior, ML-DSA-44 dimensions")
    for m in ms:
        classes = posterior_classes(m)
        print(f"  m={m}: sigma'={sigma_prime(m):.4f}, "
              f"RMS posterior sd={rms_posterior_sd(classes):.4f}, "
              f"{len(classes)} classes", flush=True)
        bits, zeta, mu, name, res, log_s, log_p, beta, d = hybrid(m, mode)
        print(f"  m={m} {mode} primal hybrid: {bits:.1f} bits at zeta={zeta} "
              f"({name}, mu={mu}, width={res:.4f}, log2|S|={log_s:.1f}, "
              f"log2 p={log_p:.1f}, beta={beta}, d={d})", flush=True)
        if "--no-reduced" in sys.argv:
            continue
        rbits, rzeta, rmu, rname, rres, rlog_s, rlog_p = guess_then_estimate(m, mode)
        print(f"  m={m} {mode} guess + full sweep: {rbits:.1f} bits at zeta={rzeta} "
              f"({rname}, mu={rmu}, width={rres:.4f}, log2 p={rlog_p:.1f})", flush=True)
        print(f"  m={m} {mode} HYBRID = {min(bits, rbits):.1f} bits", flush=True)


if __name__ == "__main__":
    main()
