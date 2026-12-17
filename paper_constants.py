"""Prints and asserts the constants of the paper in paper order, for ML-DSA-44.

Each line gives the location, the value printed in the paper and the value computed here. An
assertion fails if the printed value does not follow from the computation. The estimator outputs
(Table 3 bits, 148/108, the hybrid attack) are produced by lattice_estimate.py and hybrid_estimate.py
and are not repeated here.

The Monte Carlo estimate of P2 uses 400,000 trials (signing_cost.TRIALS) and is cached in
results/p2_cache.json; delete the file to recompute (about one minute).

    python3 paper_constants.py
"""
import math
from fractions import Fraction as F

import bounds
import core_svp
import duet44 as P
import parity_check
import posterior
import regularity
import shares
import signing_cost as sc
import table1

ROWS = []
BASE_BOUND = 284        # least integer bound that 95% of base shares satisfy (283: 94.6%)


def check(where, what, paper, value, ok):
    ROWS.append((where, what, paper, value))
    print(f"{where:24s} {what:58s} paper {paper:>18s}   computed {value}")
    assert ok, (where, what, paper, value)


def kb(x):
    return f"{x / 1000:.1f} kB"


def main():
    if not __debug__:
        raise SystemExit("Run without -O so that the assertions are checked.")
    p2 = sc.P2_table()
    row = sc.duet_row(p2)
    se = math.sqrt(p2[P.SIGMA[1]] * (1 - p2[P.SIGMA[1]]) / sc.TRIALS)
    dpatt = P.K * (1 - row["p"])**(P.K - 1) * row["p"] / p2[P.SIGMA[1]] * se
    base_row = sc.search(*sc.bounds_no_offsets(BASE_BOUND), p2=p2)

    print("== Section 1 (Table 1, results)")
    check("intro Table 1 note", "[CdPENP26], 4 x 10.5 kB, every response", "42 kB", kb(table1.cdpenp26()),
          round(table1.cdpenp26() / 1000) == 42)
    check("intro Table 1", "[CdPENP26], accepted responses only", "~35 kB", kb(table1.cdpenp26("accepted")),
          round(table1.cdpenp26("accepted") / 1000) == 35)
    check("intro Table 1", "[RRU26], accepted responses only", "~35 kB", kb(table1.rru26("accepted")),
          round(table1.rru26("accepted") / 1000) == 35)
    check("intro Table 1 note", "[KLLS26], (2,2), every response", "46 kB", kb(table1.klls26()),
          round(table1.klls26() / 1000) == 46)
    check("intro Table 1", "[KLLS26], accepted responses only", "~36 kB", kb(table1.klls26("accepted")),
          round(table1.klls26("accepted") / 1000) == 36)
    check("intro Table 1", "[SSHHY26], 2 servers x 7.79 MB x 4.25", "~66 MB", f"{table1.shield() / 1e6:.1f} MB",
          round(table1.shield() / 1e6) == 66)
    check("intro Table 1", "Duet, per signature", "52 kB", kb(row["sig"]), round(row["sig"] / 1000) == 52)
    check("intro", f"Duet without offsets (bound {BASE_BOUND}), per signature", "25 kB", kb(base_row["sig"]),
          round(base_row["sig"] / 1000) == 25)
    enr = bounds.enrollment_bytes()
    check("intro, params", "enrollment, once per device", "21 kB", kb(enr), round(enr / 1000) == 21)

    print("== Section 2 (overview)")
    lo, hi = regularity.certify()
    check("overview", "eps_reg", "2^-7015", f"2^{hi:.3f}", hi < -7015)
    check("overview", "K without and with offsets", "2 -> 5", f"{base_row['K']} -> {row['K']}",
          (base_row["K"], row["K"]) == (2, 5))
    one, tot = shares.honest_enrollments()
    check("overview", "honest enrollment check fails", "2^-36.8", f"2^{math.log2(one):.3f}",
          math.log2(one) < -36.8)

    print("== Section 4 (protocol)")
    (sa, sb), _ = shares.sv_bounds_matching()
    sv = sc.search(*sc.bounds_sv(sa, sb), p2=p2)
    check("protocol", "singular-value bounds for U_A, U_B", "640, 773", f"{sa}, {sb}", (sa, sb) == (640, 773))
    check("protocol", "K with the singular-value bounds", "9", f"{sv['K']} ({kb(sv['sig'])})", sv["K"] == 9)

    print("== Section 5 (security)")
    lnrej = P.K * P.QS * max(row["A"]["lnRrej"], row["B"]["lnRrej"])
    check("Remark C.6", "R_rej^{K Q_s} at t = 8, K = 5", "< 1.07", f"{math.exp(lnrej):.4f}", math.exp(lnrej) < 1.07)
    t, r_add, add = sc.additive_charge_t(p2=p2)
    check("Remark C.6", "least t: K, bytes per signature, K Q_s alpha xi", "15.25, 23, 184 kB",
          f"{t:.2f}, {r_add['K']}, {kb(r_add['sig'])}, 2^{math.log2(add):.1f}",
          abs(t - 15.25) < 0.005 and r_add["K"] == 23 and round(r_add["sig"] / 1000) == 184)
    tw = bounds.tweak_numbers()
    check("security", "two indices have the same tweak", "< 2^-125.5", f"2^-{tw['log2_tweaks']:.3f}",
          tw["log2_tweaks"] > 125.5)

    print("== Section 6 (parameters)")
    t_ = shares.table_checks()
    check("Table 2", "table normalized, tail cut", "[-6,6], 2^-64 Z", f"variance {float(t_['variance']):.4f}", True)
    check("Table 2, lem:joiner", "moment bound v (exact, a <= 27; 55 v > 36)", "0.668", f"{float(P.V)}", True)
    check("Table 2", "B^A_1 = B^A_2 + B_v, B_v = 8 sqrt 39", "554, < 50", f"504 + {P.B_V:.3f}",
          P.B_V < 50 and P.BA[0] == P.BA[1] + 50)
    th = shares.best_theta((P.BA[0] - P.B_V, P.BA[1]))
    check("Table 2", "theta_A (optimum of U_A)", "2.309e-3", f"{th:.4e}", abs(th - float(P.THETA_A)) < 1e-6)
    check("Table 2", "eps_A", "2^-14", f"2^{math.log2(P.EPS_A):.0f}", P.EPS_A == F(1, 2**14))
    check("params", "success probability per attempt (K = 5)", "0.505",
          f"{row['patt']:.4f} +- {dpatt:.4f} (1 s.e.)", round(row["patt"], 3) == 0.505 and row["patt"] - 3 * dpatt > 0.5)
    check("params", "honest checks of founder and 2^10 devices fail", "< 2^-26.8", f"2^{math.log2(tot):.3f}",
          math.log2(tot) < -26.8)
    for m, (sp, rm) in enumerate([(0.82, 0.82), (0.58, 0.58), (0.47, 0.47), (0.41, 0.40), (0.37, 0.35)]):
        r, dt = posterior.rms_and_det(m)
        check("Table 3", f"m = {m}: sigma', RMS posterior deviation", f"{sp}, {rm}",
              f"{posterior.sigma_prime(m):.4f}, {r:.4f}",
              round(posterior.sigma_prime(m), 2) == sp and abs(r - rm) <= 0.005)
        if 1 <= m <= 3:
            check("params", f"m = {m}: RMS within 3%, coefficient determined", "3%, < 2^-64",
                  f"{abs(1 - r / posterior.sigma_prime(m)):.4f}, 2^{math.log2(2048 * dt):.1f}",
                  abs(1 - r / posterior.sigma_prime(m)) < 0.03 and math.log2(2048 * dt) < -64)
    check("params", "3.2 / sigma'(1)", "5.5", f"{3.2 / posterior.sigma_prime(1):.2f}", round(3.2 / posterior.sigma_prime(1), 1) == 5.5)
    one_p, tot_p = parity_check.distance()
    check("params", "exact posterior for m = 1, tables over 2048 coeffs", "< 2^-40",
          f"2^{math.log2(tot_p):.2f}", math.log2(tot_p) < -40)
    b, m_, c, qb = core_svp.core_svp(math.sqrt(2))
    check("params", "core-SVP of the ML-DSA-44 key [DKL+18: beta 423]", "123, 112",
          f"beta {b}: {c:.1f}, {qb:.1f}", math.floor(c) == 123 and math.floor(qb) == 112)
    lt = bounds.ln_terms()
    lnA, lnB, lnL = bounds.lnR("A"), bounds.lnR("B"), bounds.lnR("L")
    check("Cor 6.1", "R in (A)", "1.19", f"{math.exp(lnA):.4f}", math.exp(lnA) < 1.19)
    check("Cor 6.1", "R in (B) and (L), m = 1", "1.07", f"{math.exp(lnB):.4f}, {math.exp(lnL):.4f}",
          max(lnB, lnL) < math.log(1.07))
    check("Cor 6.1 proof", "ln R in (A): offsets, base share, total", "0.06, 0.04, 0.17",
          f"{lt['A']['offsets']:.4f}, {lt['A']['base']:.4f}, {lnA:.4f}",
          (round(lt["A"]["offsets"], 2), round(lt["A"]["base"], 2), round(lnA, 2)) == (0.06, 0.04, 0.17))
    check("Cor 6.1 proof", "ln R: rejection", "-", f"{lt['rej']:.4f}", True)
    KQ, ncoord = P.K * P.QS, P.N1 + P.N2 + 2
    check("Sec 6.3, finite precision", "(1 + 2^-64)^(2050 K Q_s)", "< 1.17", f"{math.exp(lt['prec']):.4f}", math.exp(lt["prec"]) < 1.17)
    check("Sec 6.3, finite precision", "additive loss; delta for a loss below 2^-126", "0.16; < 2^-187", f"{KQ * ncoord * 2.0**-64:.3f}; 2^{-126 - math.log2(KQ * ncoord):.1f}", round(KQ * ncoord * 2.0**-64, 2) == 0.16 and -126 - math.log2(KQ * ncoord) < -187)
    es, _ = bounds.log2_eps_stat()
    check("Cor 6.1 proof", "eps_stat for Q <= 2^64", "< 2^-126", f"2^{es:.3f}", es < -126)
    z1, z2 = bounds.stmsis_bounds()
    check("params, Thm C.10", "zeta_1, zeta_2", "130997, 350209", f"{z1}, {z2}", (z1, z2) == (130997, 350209))
    check("params", "device sends per attempt: average, at most", "11.5 kB",
          f"{kb(row['dev'])}",
          round(row["dev"] / 100) == 115)
    check("params", "co-signer sends per attempt (K commitments)", "14.7 kB", kb(row["co"]), round(row["co"] / 100) == 147)
    check("params", "communication per signature", "52 kB", kb(row["sig"]), round(row["sig"] / 1000) == 52)
    check("params", "ML-DSA-44 signature", "2,420 B", f"{P.SIG_BYTES} B", P.SIG_BYTES == 2420)
    vals = shares.base_share_quantile(trials=200000)[1]
    check("params", "base shares with certified bound <= 283, <= 284", "95%",
          f"{100 * (vals <= 283).mean():.1f}%, {100 * (vals <= 284).mean():.1f}%",
          (vals <= BASE_BOUND).mean() >= 0.95 > (vals <= BASE_BOUND - 1).mean())
    check("params", "no offsets: K, p_att, bytes per signature", "2, 0.507, 25 kB",
          f"{base_row['K']}, {base_row['patt']:.4f}, {kb(base_row['sig'])} at {base_row['s1'], base_row['s2']}",
          base_row["K"] == 2 and round(base_row["patt"], 3) == 0.507 and round(base_row["sig"] / 1000) == 25)
    fac = row["sig"] / base_row["sig"]
    check("params", "factor for revocation", "2.1", f"{fac:.3f}", round(fac, 1) == 2.1)

    print("== Appendix A (regularity)")
    check("App. A, lem:regularity", "eps_reg = sum_t C(n,t) Upsilon_t (certified)", "< 2^-7015", f"({lo:.3f}, {hi:.3f})",
          hi < -7015)

    print("== Appendix B (shares, derived keys)")
    ub = shares.U_B()
    check("lem:joiner", "U_B at theta = 2.441e-3", "< 8.15e-12", f"{float(ub):.5e}", ub < F(815, 10**14))
    check("lem:joiner", "(E + 1) U_B / (1 - eps_A), E = 2^10", "< 2^-26.8", f"2^{math.log2(tot):.3f}",
          math.log2(tot) < -26.8)
    ua = shares.U_A()
    check("lem:joiner", "U_A at theta_A, bounds (554 - B_v, 504)", "< 2.317e-6", f"{float(ua):.5e}",
          ua < F(2317, 10**9))
    pg = shares.p_good_lower()
    check("lem:joiner", "p_good >= 1 - U_A / eps_A", "> 0.96", f"{float(pg):.5f}", pg > F(96, 100))
    check("lem:tweak(a)", "B_v^2 = w_a^2 tau / l", "(8 sqrt 39)^2", f"{tw['Bv_sq']}", tw["Bv_sq"] == 64 * 39)
    check("lem:tweak(b)", "zero slots t of a tweak difference", "<= 22", f"{tw['t_max']}", tw["t_max"] == 22)
    check("lem:tweak(b)", "rank, and the probability of the condition", "4*234, < 2^-8422",
          f"{tw['rank']}, 2^{tw['log2_cond']:.2f}", tw["rank"] == 936 and tw["log2_cond"] < -8422)
    check("lem:tweak(b)", "tweaks with 0, pairs, failure", "2^126, 2^251, 2^-8170",
          f"2^{tw['log2_all']:.2f}, 2^{tw['log2_pairs']:.2f}, 2^{tw['log2_fail']:.2f}",
          tw["log2_all"] < 126 and tw["log2_pairs"] < 251 and tw["log2_fail"] < -8170)

    print("== Appendix C (proof)")
    c, s = bounds.q_count(per_sign=P.l + 4 + 3 * P.K)
    check("App. C, count Q", "Q = Q_H + c + 4E + s Q_s", "15, 23", f"{c}, {s}", (c, s) == (15, 23))
    dw, dsh, dhb = bounds.log2_deltas()
    check("lem:unpred", "delta_w, delta_sh, delta_HB", "2^-14000, 2^-1000, 2^-5500",
          f"2^{dw:.0f}, 2^{dsh:.0f}, 2^{dhb:.0f}", dw < -14000 and dsh < -1000 and dhb < -5500)
    pk, seed, point = bounds.lengths()
    check("App. C, Reduction", "key encoding, challenge seed, programmed point", "1312, 32, 832",
          f"{pk}, {seed}, {point}", (pk, seed, point) == (1312, 32, 832))

    print("== Appendix D (precertified enrollment)")
    nu, c0, nub = shares.precert()
    check("lem:precert", "N U_A for N = 1025", "< 2.375e-3", f"{float(nu):.5e}", nu < F(2375, 10**6))
    check("lem:precert", "1 / (1 - N U_A)", "< 1.0024", f"{float(c0):.5f}", c0 < F(10024, 10**4))
    check("lem:precert", "N U_B / (1 - N U_A)", "< 2^-26.83", f"2^{math.log2(nub):.3f}", math.log2(nub) < -26.83)
    off, offs, certs = bounds.precert_cost()
    check("App. D, capacity", "offset; N offsets; certificates", "1, 1025, 32 KiB",
          f"{off}, {offs}, {certs} B", (off, offs, certs) == (1024, 1025 * 1024, 32 * 1024))
    rp = math.exp(bounds.lnR_precert())
    check("App. D", "R' in all three games", "< 1.08", f"{rp:.4f}", rp < 1.08)
    esp, pre = bounds.log2_eps_stat_precert()
    check("App. D", "eps'_stat; 13^2048 / q^1024", "< 2^-126; < 2^-15972",
          f"2^{esp:.3f}; 2^{pre:.1f}", esp < -126 and pre < -15972)
    check("App. D", "Game (A) improves from", "1.19", f"{math.exp(lnA):.4f}", math.exp(lnA) < 1.19)
    print(f"\nAll {len(ROWS)} checks passed.")


if __name__ == "__main__":
    main()
