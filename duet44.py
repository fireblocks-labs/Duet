"""ML-DSA-44 constants (FIPS 204) and the parameters of Duet in Table 2 (tab:params).

Every other script of the artifact imports its constants from here.
"""
import math
from fractions import Fraction as F

# ML-DSA-44 (FIPS 204, tab:mldsa)
q, n, k, l = 8380417, 256, 4, 4
d, tau, eta, beta = 13, 39, 2, 78
gamma1, gamma2, omega, lam = 2**17, (8380417 - 1) // 88, 80, 128
N1, N2 = n * l, n * k

# Share table chi_sh = chi_off: masses of 0..6 times 2^64, approximating D_{Z,sqrt(2/3)} on [-6, 6].
TABLE = [9013090751835162864, 4257482607986296358, 448735365467379481,
         10553244281665196, 55378343539094, 64841373883, 16940364]
TCUT = len(TABLE) - 1                      # tail cut 6
SIGMA_SH = math.sqrt(2 / 3)
V = F(668, 1000)                           # moment bound v

# Admissibility and good base shares (tab:params, lem:joiner, lem:precert)
J_TAU = n // (2 * tau)                     # j_tau = 3
NU = F(n, 2 * tau)                         # nu = n / (2 tau) = 3.282...
W_A = 16                                   # tweak weight
B_V = W_A * math.sqrt(tau / l)             # = 8 sqrt(39) < 50
BA = (554, 504)                            # (B^A_1, B^A_2), B^A_1 includes B_v
BB = (568, 568)                            # B^B_1 = B^B_2
THETA_A = F(2309, 10**6)                   # theta_A = 2.309e-3
THETA_B = F(2441, 10**6)                   # theta for U_B in lem:joiner = 2.441e-3
EPS_A = F(1, 2**14)                        # eps_A
SLACK = F(1, 2**32)                        # implementation margin

# Signing (tab:params)
SIGMA = (22000, 7000)                      # (sigma_1, sigma_2)
T_TAIL = 8.0                               # t_1 = t_2
K = 5
DELTA_S = DELTA_C = 2.0**-64

# Limits of cor:main44
QS, E, Q = 2**48, 2**10, 2**64
N_SLOTS = 1025                             # capacity N of App. D

# Encodings (bytes)
HASH = 2 * lam // 8                        # H_cm, H_cf output: 32 bytes
SEED = 32                                  # rho, rho_A, rho_B
RQ_COEFF_BITS = math.ceil(math.log2(q))    # 23
COMMIT = N2 * RQ_COEFF_BITS // 8           # w in R_q^k: 2944
RQ_LK = (N1 + N2) * RQ_COEFF_BITS // 8     # element of R_q^{l+k}: 5888
SIG_BYTES = lam // 4 + N1 * (1 + int(math.log2(gamma1))) // 8 + omega + k   # 2420
PK_BYTES = 32 + N2 * (RQ_COEFF_BITS - d) // 8                                 # 1312
