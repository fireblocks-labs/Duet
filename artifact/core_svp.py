"""Core-SVP estimate of the ML-DSA-44 key in the model of [DKL+18] (Section 6.1, Target).

Primal attack on MLWE with A in R_q^{k x l}: an LWE instance with n l secret coordinates and m <= n k
samples, secret and error of standard deviation sigma. BKZ-beta succeeds when
    sigma sqrt(beta) <= delta_beta^(2 beta - d - 1) q^(m/d),  d = n l + m + 1,
    delta_beta = ((pi beta)^(1/beta) beta / (2 pi e))^(1/(2(beta - 1))),
as in the security scripts of Dilithium. Cost 0.292 beta (classical) and 0.265 beta (quantum).
The ML-DSA-44 key has eta = 2, i.e. sigma = sqrt(2). [DKL+18] reports beta = 423, 123 and 112 bits.

    python3 core_svp.py [SIGMA ...]
"""
import sys

import numpy as np

import duet44 as P

BETA_MIN = 40


def _log_delta(beta):
    beta = np.asarray(beta, dtype=float)
    return (np.log(np.pi * beta) / beta + np.log(beta / (2 * np.pi * np.e))) / (2 * (beta - 1))


def core_svp(sigma, n_s=P.n * P.l, m_max=P.n * P.k, q=P.q):
    """Returns (beta, m, classical bits, quantum bits), minimized over the number of samples m."""
    best = None
    for m in range(1, m_max + 1):
        d = n_s + m + 1
        betas = np.arange(BETA_MIN, d + 1)
        lhs = np.log(sigma) + 0.5 * np.log(betas)
        rhs = (2 * betas - d - 1) * _log_delta(betas) + (m / d) * np.log(q)
        ok = np.nonzero(lhs <= rhs)[0]
        if len(ok) and (best is None or betas[ok[0]] < best[0]):
            best = (int(betas[ok[0]]), m)
    b, m = best
    return b, m, 0.292 * b, 0.265 * b


if __name__ == "__main__":
    for s in [float(x) for x in sys.argv[1:]] or [2**0.5, P.SIGMA_SH]:
        b, m, c, qb = core_svp(s)
        print(f"sigma={s:.4f}: beta={b} m={m} classical={c:.1f} quantum={qb:.1f}")
