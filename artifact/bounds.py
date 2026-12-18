"""Constants of the security bounds for ML-DSA-44: Theorem 5.3 / Corollary 6.1, App. B to D.

    python3 bounds.py
"""
import math
from fractions import Fraction as F

import duet44 as P
import regularity
import shares
import signing_cost as sc


# ---------------------------------------------------------------- the factor R (Theorem 5.3)
def ln_terms(eps=P.EPS_A, m=1, row=None):
    """Natural logarithms of the parts of R: R_rej^{K Q_s}, (1 - eps_A)^{-cnt_o}, 1/p_0.
    prec is the precision factor of the remark in Sec. 6.3, which is not part of R."""
    row = row or sc.duet_row()
    KQ = P.K * P.QS
    prec = KQ * ((P.N1 + P.N2) * math.log1p(P.DELTA_S) + 2 * math.log1p(P.DELTA_C))
    rej = KQ * max(row["A"]["lnRrej"], row["B"]["lnRrej"])
    per_offset = -math.log1p(-float(eps))
    base = -math.log(float(shares.p_good_lower(eps)))
    return dict(prec=prec, rej=rej,
                A=dict(offsets=(P.E + 1) * per_offset, base=base),
                B=dict(offsets=0.0, base=0.0),
                L=dict(offsets=m * per_offset, base=0.0))


def lnR(game, eps=P.EPS_A, m=1, row=None):
    t = ln_terms(eps, m, row)
    return t["rej"] + t[game]["offsets"] + t[game]["base"]


def lnR_precert(N=P.N_SLOTS, row=None):
    """App. D: R' = R_rej^{K Q_s} c_0 with c_0 = 1/(1 - N U_A) in (A) and (L)."""
    t = ln_terms(row=row)
    _, c0, _ = shares.precert(N)
    return t["rej"] + math.log(float(c0))


# ---------------------------------------------------------------- Lemma C.1
def log2_deltas():
    s2 = P.SIGMA[1]
    x = math.exp(-P.q**2 / (2 * s2**2))
    dw = P.N2 * (math.log2(1 + 3 * x) - math.log2(s2 * math.sqrt(2 * math.pi)))
    dsh = P.N2 * math.log2(P.TABLE[0] / 2**64)
    dhb = P.N2 * math.log2((2 * P.gamma2 + 1) / P.q)
    return dw, dsh, dhb


# ---------------------------------------------------------------- eps_stat (Theorem 5.3, Theorem C.10)
def log2_eps_stat(Q=P.Q, K=P.K, QS=P.QS):
    dw, dsh, dhb = log2_deltas()
    _, b = regularity.certify()
    log2_reg = b
    lam = P.lam
    terms = [1 + 2 * math.log2(Q) - 2 * lam,                 # 2 Q^2 / 2^{2 lambda}
             math.log2(3 * Q) - 256,                          # 3 Q / 2^256
             1 + math.log2(Q) + dsh,                          # 2 Q delta_sh
             2 * math.log2(Q) - 512,                          # Q^2 / 2^512
             math.log2(K * QS * Q) + max(dw, dhb) + 1,        # K Q_s Q (delta_w + delta_HB)
             math.log2(3 * K * QS) + log2_reg]                # 3 K Q_s eps_reg
    return math.log2(sum(2.0**x for x in terms)), terms


def log2_eps_stat_precert(Q=P.Q, E=P.E):
    s, _ = log2_eps_stat(Q)
    pre = (P.N1 + P.N2) * math.log2(2 * P.TCUT + 1) - P.N2 * math.log2(P.q)   # (2 tcut + 1)^{n(l+k)} / q^{nk}
    extra = math.log2(Q * Q + E) - 2 * P.lam
    return math.log2(2.0**s + 2.0**extra + 2.0**pre), pre


# ---------------------------------------------------------------- Lemmas B.2 and B.6, Table 2 caption
def tweak_numbers():
    w = P.W_A // P.l
    n_tweaks = (math.comb(P.n, w) * 2**w)**P.l
    t_max = max(t for t in range(P.n + 1) if P.q**t <= 4**P.n)         # q^{t/n} <= 4
    rank = P.k * (P.n - t_max)
    log2_cond = rank * math.log2((2**(P.d + 1) - 1) / P.q)
    log2_pairs = math.log2(math.comb(n_tweaks + 1, 2))               # unordered pairs, 0 included
    return dict(log2_tweaks=math.log2(n_tweaks), t_max=t_max, rank=rank, log2_cond=log2_cond,
                log2_all=math.log2(n_tweaks + 1), log2_pairs=log2_pairs,
                log2_fail=log2_pairs + log2_cond, Bv_sq=P.W_A**2 * P.tau // P.l)


def stmsis_bounds():
    z1 = P.gamma1 - P.beta - 1 + P.W_A // P.l
    z2 = 2 * P.gamma2 + 1 + 2**(P.d - 1) * P.tau
    return z1, z2


# ---------------------------------------------------------------- App. C: the count Q, lengths
def q_count(K=P.K, keygen=6, per_sign=None):
    """Constant and coefficient of Q_s in Q = Q_H + c + 4E + s Q_s (App. C). per_sign: oracle inputs
    of one signing participation, l + 4 + 3K."""
    s = per_sign if per_sign is not None else P.l + 4 + 3 * K
    c = keygen + (P.l + 5)
    return c, s


def lengths():
    point = 64 + P.N2 * math.ceil(math.log2((P.q - 1) // (2 * P.gamma2))) // 8
    return P.PK_BYTES, P.lam // 4, point


# ---------------------------------------------------------------- App. D: capacity and cost
def precert_cost(N=P.N_SLOTS):
    offset = (P.N1 + P.N2) * 4 // 8                       # four bits per coefficient in [-6, 6]
    return offset, N * offset, P.HASH * (N - 1)


def enrollment_bytes():
    """Protocol 3: m (B_i -> B_j), e (B_j -> A), (rho, t) (B_j -> B_i), (f, pi) (A -> B_i).
    grant and ok carry no payload."""
    data = P.SEED + P.COMMIT
    return 3 * P.RQ_LK + data + P.HASH


if __name__ == "__main__":
    for eps, name in ((P.EPS_A, "2^-14"),):
        t = ln_terms(eps)
        print(f"eps_A = {name}: ln R parts: rej {t['rej']:.4f}, prec {t['prec']:.4f}, "
              f"offsets (A) {t['A']['offsets']:.4f}, base share {t['A']['base']:.4f}")
        print(f"  R(A) = {math.exp(lnR('A', eps)):.4f}, R(B) = {math.exp(lnR('B', eps)):.4f}, "
              f"R(L) = {math.exp(lnR('L', eps)):.4f}")
    print(f"App. D: R' = {math.exp(lnR_precert()):.4f}")
    s, terms = log2_eps_stat()
    print(f"log2 eps_stat = {s:.3f}; terms {[round(x, 1) for x in terms]}")
    sp, pre = log2_eps_stat_precert()
    print(f"log2 eps'_stat = {sp:.3f}; 13^2048/q^1024 = 2^{pre:.1f}")
    print("log2 delta_w, delta_sh, delta_HB:", [round(x, 1) for x in log2_deltas()])
    print("tweaks:", tweak_numbers())
    print("STMSIS bounds:", stmsis_bounds())
    print("Q count:", q_count())
    print("lengths (pk, seed, programmed point):", lengths())
    print("App. D (offset, N offsets, certificates) bytes:", precert_cost())
    print("enrollment bytes:", enrollment_bytes())
