"""Posterior of a coefficient of the hidden base share given m hints (Table 3, Section 6.1).

For a coefficient a of s^B and hints h_j = a - o_j with a, o_j independent with law chi_sh = chi_off:
  sigma'(m)  width of the homogeneous model, (sigma_sh^-2 + m sigma_off^-2)^(-1/2);
  rms(m)     root-mean-square posterior standard deviation, sqrt(E_h Var(a | h)), exact enumeration;
  det(m)     probability that the hints determine a, i.e. that a single value of a is consistent;
             over n(l + k) coefficients the union bound multiplies it by 2048.
The table rows "Classical bits" and "Quantum bits" come from lattice_estimate.py.

    python3 posterior.py
"""
import itertools
import math

from shares import masses
import duet44 as P


def sigma_prime(m):
    return (P.SIGMA_SH**-2 + m * P.SIGMA_SH**-2)**-0.5


def rms_and_det(m):
    p = {a: float(w) for a, w in masses().items()}
    support = sorted(p)
    if m == 0:
        return math.sqrt(sum(a * a * w for a, w in p.items())), 0.0
    ev, det = 0.0, 0.0
    hs = range(-2 * P.TCUT, 2 * P.TCUT + 1)
    for h in itertools.product(hs, repeat=m):
        post = {a: p[a] * math.prod(p.get(a - hj, 0.0) for hj in h) for a in support}
        z = sum(post.values())
        if z == 0:
            continue
        mean = sum(a * w for a, w in post.items()) / z
        var = sum((a - mean)**2 * w for a, w in post.items()) / z
        ev += z * var
        if sum(1 for w in post.values() if w > 0) == 1:
            det += z
    return math.sqrt(ev), det


if __name__ == "__main__":
    for m in range(5):
        r, dt = rms_and_det(m)
        extra = f", determined: 2^{math.log2((P.N1 + P.N2) * dt):.1f} over 2048" if dt else ""
        print(f"m={m}: sigma' = {sigma_prime(m):.4f}, RMS = {r:.4f}, ratio {r / sigma_prime(m):.4f}{extra}")
