"""Communication per signature in Table 1 (tab:comparison) for the cells marked with approx.

Convention of the table: expected total over all signers per signature, two signers, online plus
message-independent preprocessing, the message and the signature not counted, 1 kB = 1000 bytes.
Byte sizes for ML-DSA-44: a commitment w in R_q^k takes 2944 bytes, a hash 2 lambda = 256 bits.

    python3 table1.py
"""
import math

import duet44 as P
import signing_cost as sc

# [CdPENP26], Table 3: 10.5 kB per party for one attempt of (N, T) = (2, 2) with success
# probability 1/2 (Fig. 9: K = 2, r = 252778, r' = 252833). Its first message is the commitment hash.
CDPENP26_PARTY_ATTEMPT = 10500
# Fig. 9: K = 2 repetitions; the rejection parameter of Sec. 2 is M = (r'/r)^(n(k+l)) per party and repetition
# (the expansion factor nu is ignored), and a party aborts a repetition when HRej returns bottom (Fig. 6).
CDPENP26_K, CDPENP26_R, CDPENP26_R1 = 2, 252778, 252833
# [KLLS26] (Pebble), Table 3, ML-DSA-44 (2, 2) with the [CdPE+26] heuristic: k = 2 parallel
# repetitions, sigma_y = 50000, M = 1.86, success p_outer = 0.4762 per outer attempt; Table 2(b):
# ||c s|| <= 559.8. Sign0 sends cmt_i (2 lambda bits), Sign1 sends w_i, Sign2 sends z_i^(0) in R^l.
PEBBLE = dict(k=2, sigma_y=50000, M=1.86, p=0.4762, B=559.8)


def cdpenp26(responses="all"):
    """Four times the per-party cost per attempt (two signers, two attempts at success 1/2).
    responses="accepted" sends z only for repetitions that the party accepts locally (Duet's convention):
    the z part of the 10.5 kB, (10500 - 32 - K 2944) / K bytes per repetition, is scaled by 1/M."""
    if responses == "all":
        return 2 * 2 * CDPENP26_PARTY_ATTEMPT
    K = CDPENP26_K
    z = (CDPENP26_PARTY_ATTEMPT - P.HASH - K * P.COMMIT) / K
    M = (CDPENP26_R1 / CDPENP26_R) ** (P.n * (P.k + P.l))
    return 2 * 2 * (P.HASH + K * P.COMMIT + K * z / M)


def rru26(responses="all"):
    """[RRU26] sends the messages of [CdPENP26] without the commitment hash."""
    if responses == "all":
        return 2 * 2 * (CDPENP26_PARTY_ATTEMPT - P.HASH)
    return cdpenp26("accepted") - 2 * 2 * P.HASH


def klls26(responses="all"):
    """Pebble for (2, 2): per party and attempt, cmt + k w_i + k z_i^(0), the response with the
    encoding of signing_cost.resp_bytes. responses="accepted" sends z only after local acceptance."""
    k, s, B = PEBBLE["k"], PEBBLE["sigma_y"], PEBBLE["B"]
    z = sc.resp_bytes(s, B)
    share = 1.0 if responses == "all" else 1 / PEBBLE["M"]
    party = P.HASH + k * P.COMMIT + k * share * z
    return 2 * party / PEBBLE["p"]


def shield(servers=2, iterations=4.25):
    """[SSHHY26] (SHIELD), Table 7, NIST-2 (ML-DSA-44): 7.7 + 0.045 n MB per server and iteration, 23 rounds.
    Total over all servers and the expected iterations of ML-DSA-44 (4.25, [BdCEPT26] Table 2). The paper reports the
    preprocessing time of authenticated garbled circuits, not its communication."""
    return servers * (7.7 + 0.045 * servers) * 1e6 * iterations


def duet():
    return sc.duet_row()["sig"]


if __name__ == "__main__":
    print(f"[CdPENP26] {cdpenp26() / 1000:.1f} kB "
          f"({cdpenp26('accepted') / 1000:.1f} kB if rejected repetitions send no response)")
    print(f"[RRU26]    {rru26() / 1000:.2f} kB ({rru26('accepted') / 1000:.1f} kB if rejected repetitions send no response)")
    print(f"[KLLS26]   {klls26() / 1000:.2f} kB "
          f"({sc.resp_bytes(PEBBLE['sigma_y'], PEBBLE['B'])} B per response; "
          f"{klls26('accepted') / 1000:.1f} kB if rejected repetitions send no response)")
    print(f"[SSHHY26]  {shield() / 1e6:.1f} MB online (preprocessing communication not reported)")
    print(f"Duet       {duet() / 1000:.1f} kB")
