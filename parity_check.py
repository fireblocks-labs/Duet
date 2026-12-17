"""Exact posterior of one hint for the share table (rem:hint1, P-19).

For b, o independent with law chi_sh = chi_off and the hint h = b - o, the exact posterior of b
given h depends on h through floor(h/2) and the parity of h, as for discrete Gaussians of equal
parameter. Equivalently, h depends on u = b + o only through u mod 2. This script computes, in
rational arithmetic, the statistical distance between the joint law of (h, u) and the law in which
h is resampled given u mod 2, per coefficient and over the n(l + k) = 2048 coefficients.

    python3 parity_check.py
"""
import math

from shares import masses
import duet44 as P


def distance():
    p = masses()
    joint = {}
    for b in p:
        for o in p:
            key = (b - o, b + o)
            joint[key] = joint.get(key, 0) + p[b] * p[o]
    pu, phr = {}, {}
    for (h, u), v in joint.items():
        pu[u] = pu.get(u, 0) + v
        phr[(h, u % 2)] = phr.get((h, u % 2), 0) + v
    pr = {r: sum(v for u, v in pu.items() if u % 2 == r) for r in (0, 1)}
    keys = set(joint) | {(h, u) for u in pu for (h, r) in phr if r == u % 2}
    tv = sum(abs(joint.get((h, u), 0) - pu[u] * phr.get((h, u % 2), 0) / pr[u % 2])
             for (h, u) in keys) / 2
    return tv, (P.N1 + P.N2) * tv


if __name__ == "__main__":
    one, total = distance()
    print(f"statistical distance per coefficient: 2^{math.log2(one):.2f}")
    print(f"over n(l+k) = {P.N1 + P.N2} coefficients (union bound): 2^{math.log2(total):.2f}")
