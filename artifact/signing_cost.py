"""Signing cost of Duet for ML-DSA-44: rejection constants, success probability, K and bytes.

Paper: Section 6 (parameters, Sec. 6.3 cost), Remark C.6, Sec. 4.2 (admissible shares), Table 1 (Duet row).
The device opens the commitment of an instance only if it accepts it.

Model of the success probability of one instance: p = p_glob * alpha_A * alpha_B with
  p_glob = P1(sigma_1) * P2(sigma_2) for the ideal sum z = z^A + z^B of accepted responses,
  P1 = Pr[||z_1||_inf < gamma_1 - beta]   (exact for a Gaussian of variance 2 sigma_1^2),
  P2 = Pr[||delta||_inf <= gamma_2 and #hints <= omega], delta = z_2 - c t0 with t0 uniform in
       (-2^{d-1}, 2^{d-1}], c uniform in ChSet and the low part of w uniform in (-gamma_2, gamma_2]
       (Monte Carlo, at least 2e5 trials).
An attempt of K instances succeeds with probability p_att = 1 - (1 - p)^K.

Bytes per attempt (flow 0, the message, and the signature are not counted):
  flow 1: the batch hash (32)
  flow 2: K commitments of A (2944 each)
  flow 3: per instance, the commitment and the response (2944 + 2432) if the device accepts it,
          else the instance hash (32).
The response z_1 takes ceil(log2(2 (10 sigma_1 + B_1) + 1)) bits per coefficient.

    python3 signing_cost.py
"""
import json
import math
import os

import numpy as np
from scipy.stats import norm

import duet44 as P

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "results", "p2_cache.json")
TRIALS = 400000
S1_GRID = range(16000, 26001, 1000)
S2_GRID = range(4000, 12001, 1000)


# ---------------------------------------------------------------- global checks
def P1(s1):
    return (1 - 2 * norm.sf((P.gamma1 - P.beta) / (math.sqrt(2) * s1)))**P.N1


def _p2_counts(widths, trials, seed, bs=2000):
    """Monte Carlo of P2 with common random numbers for all widths."""
    rng = np.random.default_rng(seed)
    hit = np.zeros(len(widths), dtype=np.int64)
    half = 2**(P.d - 1)
    for start in range(0, trials, bs):
        m = min(bs, trials - start)
        c = np.zeros((m, P.n))
        idx = rng.random((m, P.n)).argpartition(P.tau - 1, axis=1)[:, :P.tau]
        np.put_along_axis(c, idx, rng.choice([-1.0, 1.0], (m, P.tau)), axis=1)
        t0 = rng.integers(-half + 1, half + 1, (m, P.k, P.n)).astype(float)
        a = np.fft.irfft(np.fft.rfft(c, n=2 * P.n)[:, None, :] * np.fft.rfft(t0, n=2 * P.n), n=2 * P.n)
        ct0 = np.rint(a[:, :, :P.n] - a[:, :, P.n:]).reshape(m, P.N2)
        w0 = rng.integers(-P.gamma2 + 1, P.gamma2 + 1, (m, P.N2))
        za = rng.standard_normal((m, P.N2))
        zb = rng.standard_normal((m, P.N2))
        for i, s2 in enumerate(widths):
            delta = np.rint(s2 * za) + np.rint(s2 * zb) - ct0
            hints = (np.abs(w0 - delta) > P.gamma2).sum(axis=1)
            hit[i] += ((np.abs(delta).max(axis=1) <= P.gamma2) & (hints <= P.omega)).sum()
    return hit


def P2_table(widths=tuple(S2_GRID), trials=TRIALS, seed=7):
    """P2 for each width, cached in results/p2_cache.json."""
    key = f"{trials}:{seed}"
    cache = {}
    if os.path.exists(CACHE):
        with open(CACHE) as f:
            cache = json.load(f)
    have = cache.get(key, {})
    todo = [w for w in widths if str(w) not in have]
    if todo:
        for w, h in zip(todo, _p2_counts(todo, trials, seed)):
            have[str(w)] = int(h)
        cache[key] = have
        os.makedirs(os.path.dirname(CACHE), exist_ok=True)
        with open(CACHE, "w") as f:
            json.dump(cache, f, indent=1, sort_keys=True)
    return {w: have[str(w)] / trials for w in widths}


def p_glob(s1, s2, p2=None):
    return P1(s1) * (p2 or P2_table())[s2]


# ---------------------------------------------------------------- rejection constants
def lnM(B, s, t=P.T_TAIL):
    return t * B / s + B * B / (2 * s * s)


def xi(B, s, t=P.T_TAIL, rmax=4000):
    """xi of Lemma C.2: min over integers r >= 1 of r^r/(r+1)^(r+1) exp(-r t B/s + r^2 B^2/(2 s^2))."""
    best = math.inf
    for r in range(1, rmax):
        le = (r * math.log(r) - (r + 1) * math.log(r + 1) - r * t * B / s + r * r * B * B / (2 * s * s))
        best = min(best, le)
    return math.exp(best)


def party(bounds, sigma=P.SIGMA, t=P.T_TAIL):
    """alpha_P, xi_P and R_rej^P of Definition 5.2 for the bounds (B^P_1, B^P_2)."""
    M = tuple(math.exp(lnM(b, s, t)) for b, s in zip(bounds, sigma))
    alpha = 1 / (M[0] * M[1])
    x = sum(xi(b, s, t) for b, s in zip(bounds, sigma))
    return dict(M=M, alpha=alpha, xi=x, lnRrej=math.log1p(alpha * x / (1 - alpha)))


# ---------------------------------------------------------------- communication
def resp_bytes(s1, B1):
    return P.N1 * math.ceil(math.log2(2 * (10 * s1 + B1) + 1)) // 8


def attempt_bytes(K, s1, alphaB, B1max, accounting="accepted"):
    """Expected bytes of one attempt.  accounting: 'accepted' (the paper), 'full' (a response
    for every instance; the paper counts only accepted instances)."""
    r = resp_bytes(s1, B1max)
    if accounting == "full":
        return P.HASH + K * P.COMMIT + K * (P.COMMIT + r)
    return P.HASH + K * P.COMMIT + K * (alphaB * (P.COMMIT + r) + (1 - alphaB) * P.HASH)


def device_bytes(K, s1, alphaB, B1max):
    r = resp_bytes(s1, B1max)
    return P.HASH + K * (alphaB * (P.COMMIT + r) + (1 - alphaB) * P.HASH)


def evaluate(A, B, s1, s2, K=None, t=P.T_TAIL, p2=None, accounting="accepted", target=0.5):
    """One parameter row. A, B: bounds of the two parties. K: given, or the least K with p_att >= target."""
    pa, pb = party(A, (s1, s2), t), party(B, (s1, s2), t)
    pg = p_glob(s1, s2, p2)
    p = pg * pa["alpha"] * pb["alpha"]
    if K is None:
        K = max(1, math.ceil(math.log(1 - target) / math.log(1 - p)))
    patt = 1 - (1 - p)**K
    att = attempt_bytes(K, s1, pb["alpha"], max(A[0], B[0]), accounting)
    return dict(K=K, s1=s1, s2=s2, pg=pg, p=p, patt=patt, A=pa, B=pb, att=att, sig=att / patt,
                dev=device_bytes(K, s1, pb["alpha"], max(A[0], B[0])), co=K * P.COMMIT)


def search(A, B, t=P.T_TAIL, accounting="accepted", p2=None):
    """Least K with p_att >= 1/2 over the grid of (sigma_1, sigma_2), then least bytes per signature."""
    p2 = p2 or P2_table()
    rows = [evaluate(A, B, s1, s2, t=t, p2=p2, accounting=accounting) for s1 in S1_GRID for s2 in S2_GRID]
    return min(rows, key=lambda r: (r["K"], r["sig"]))


# ---------------------------------------------------------------- configurations of the paper
def duet_bounds():
    return P.BA, P.BB


def bounds_no_offsets(b0):
    """Sec. 6.3, without offsets: each party redraws its share until its certified bound is at most b0."""
    return (b0 + P.B_V, b0), (b0, b0)


def bounds_sv(bA, bB):
    """Sec. 6.3: bounds certified by the largest singular value, A with the derivation margin."""
    return (bA + P.B_V, bA), (bB, bB)


def bounds_width(sigma_sh):
    """Sec. 6: bounds scaled with the moment bound 1.002 sigma^2 of a wider table."""
    f = math.sqrt(1.002 * sigma_sh**2 / float(P.V))
    return (P.BA[1] * f + P.B_V, P.BA[1] * f), (P.BB[0] * f, P.BB[1] * f)


def duet_row(p2=None):
    A, B = duet_bounds()
    return evaluate(A, B, *P.SIGMA, K=P.K, p2=p2)


def additive_charge_t(target_log2=-126.0, step=0.01, p2=None):
    """Remark C.6: least t (step 0.01) at the widths of Table 2 for which K Q_s max_P alpha_P xi_P is below
    2^target, with K the least number of instances with p_att >= 1/2 at that t."""
    A, B = duet_bounds()
    t = P.T_TAIL
    while True:
        r = evaluate(A, B, *P.SIGMA, t=t, p2=p2)
        add = r["K"] * P.QS * max(r["A"]["alpha"] * r["A"]["xi"], r["B"]["alpha"] * r["B"]["xi"])
        if math.log2(add) < target_log2:
            return t, r, add
        t = round(t + step, 10)


def fmt(label, r):
    return (f"{label}: s=({r['s1']},{r['s2']}) alpha A/B={r['A']['alpha']:.4f}/{r['B']['alpha']:.4f} "
            f"p_glob={r['pg']:.4f} K={r['K']} p_att={r['patt']:.4f} attempt={r['att']:.0f} B "
            f"sig={r['sig'] / 1000:.1f} kB")


if __name__ == "__main__":
    p2 = P2_table()
    print("P2:", {w: round(v, 5) for w, v in p2.items()}, f"({TRIALS} trials)")
    r = duet_row(p2)
    print(fmt("Table 2", r))
    print(fmt("Table 2, full responses", evaluate(*duet_bounds(), *P.SIGMA, K=P.K, p2=p2, accounting="full")))
    print(fmt("Table 2 grid optimum", search(*duet_bounds(), p2=p2)))
    for b0 in (283, 284):
        print(fmt(f"no offsets, bound {b0}", search(*bounds_no_offsets(b0), p2=p2)))
    print(fmt("singular-value test 640/773", search(*bounds_sv(640, 773), p2=p2)))
    print(fmt("width sqrt(2)", search(*bounds_width(math.sqrt(2)), p2=p2)))
    r1 = evaluate(*duet_bounds(), *P.SIGMA, K=1, p2=p2)
    print(fmt("Table 2, K = 1", r1), f"attempts {1 / r1['patt']:.2f}")
    t, re, add = additive_charge_t(p2=p2)
    print(fmt(f"additive charge below 2^-126 at t = {t:.2f}", re), f"term 2^{math.log2(add):.1f}")
