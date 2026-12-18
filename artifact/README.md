# Artifact

These scripts compute every number in the paper for ML-DSA-44. `paper_constants.py` prints the constants in paper
order, each next to the value printed in the paper, and asserts that the printed value follows from the computation.

## Quick start

```
pip install -r requirements.txt
python3 paper_constants.py        # 69 checks, about 40 s with the cache, a few minutes without
```

The scripts need Python 3.9 or later with numpy, scipy and mpmath (tested with numpy 1.26 and 2.0, scipy 1.13,
and mpmath 1.2 and 1.4). Each script also runs on its own, e.g. `python3 shares.py`, and prints its part of the numbers.

## Lattice estimates

The figures of Table 3 and §6.1 come from the lattice estimator [APS15] at commit
`67e4e7d7f658b572128c22698a0fb6226e1e8358`, which runs under Sage:

```
git clone https://github.com/malb/lattice-estimator && git -C lattice-estimator checkout 67e4e7d
ESTIMATOR=lattice-estimator sage -python lattice_estimate.py stats          # no estimator needed
ESTIMATOR=lattice-estimator sage -python lattice_estimate.py classical
ESTIMATOR=lattice-estimator sage -python lattice_estimate.py quantum
ESTIMATOR=lattice-estimator sage -python hybrid_estimate.py classical 1 2 3
ESTIMATOR=lattice-estimator sage -python hybrid_estimate.py quantum 1 2 3
```

Each run of `hybrid_estimate.py` takes about an hour. Use `JOBS=1`, since the estimator's worker processes re-import
the script. The estimator skips its plain `dual` attack for $m\geq1$, where the override of the number of nonzero
coefficients makes the secret sparse in its sense. Its `dual_hybrid` attains every minimum and is cheaper than `dual`
wherever both run.

## Where each number comes from

Locations refer to the numbering of [`Duet.pdf`](../Duet.pdf).

| Location | Number | Function |
|---|---|---|
| Table 1 | [CdPENP26] $\approx35$ kB (published $42$ kB) | `table1.cdpenp26` |
| Table 1 | [RRU26] $\approx35$ kB | `table1.rru26` |
| Table 1 | [KLLS26] $\approx36$ kB (counting every response $46$ kB) | `table1.klls26` |
| Table 1 | [SSHHY26] $\approx66$ MB | `table1.shield` |
| Abstract, Table 1, §1, §6.3 | Duet $52$ kB per signature | `signing_cost.duet_row` |
| §1, §6.3 | $25$ kB without offsets, factor $2.1$ | `signing_cost.search(*bounds_no_offsets(284))` |
| §1, §6.3 | enrollment $21$ kB | `bounds.enrollment_bytes` |
| §2, App. A | $\epsilon_{\mathsf{reg}}=\sum_t\binom nt\Upsilon_t<2^{-7015}$ | `regularity.certify` |
| §2 | $K=2$ without offsets, $K=5$ with | `signing_cost.search`, `duet_row` |
| §2 | one honest check fails w.p. $<2^{-36.8}$ | `shares.honest_enrollments` |
| §6 | $p_{\mathrm{att}}=0.505$, $K=5$ | `signing_cost.duet_row` |
| §6, Lemma B.5 | $(E+1)U_B/(1-\epsilon_A)<2^{-26.8}$ | `shares.honest_enrollments` |
| Table 2 | $v=0.668$, $\theta_A=2.309\cdot10^{-3}$, $B_v<50$ | `shares.table_checks`, `shares.best_theta`, `bounds.tweak_numbers` |
| Table 3 | $\sigma'$, RMS posterior deviation | `posterior.sigma_prime`, `posterior.rms_and_det` |
| Table 3 | classical and quantum bits | `lattice_estimate.py` |
| §6.1 | $148$ and $108$ bits for the ML-DSA-44 key | `lattice_estimate.py` |
| §6.1 | the fraction of nonzero coefficients is set to its value at width $\sigma'$, since the estimator's default approximation is inaccurate below $\sigma\approx0.5$ and vanishes below $0.4$ | `lattice_estimate.py` |
| §6.1 | core-SVP $123$ and $112$ | `core_svp.core_svp` |
| §6.1 | $\sigma'$ within $1\%$ of the RMS deviation, a coefficient determined w.p. $<2^{-64}$ for $m\leq3$ | `posterior.rms_and_det` |
| §6.1, Remark 3.7 | posterior for $m=1$ up to distance $2^{-40}$ | `parity_check.distance` |
| §6.1 | the hybrid attack does not lower the costs; $122.5$ and $85.8$ at the RMS width | `hybrid_estimate.py`, `lattice_estimate.py --rms` |
| Corollary 6.1 | $1.19$ in (A), $1.07$ in (B), (L); $0.06$ and $0.04$ of $0.17$ | `bounds.lnR`, `bounds.ln_terms` |
| Corollary 6.1 | $\epsilon_{\mathsf{stat}}<2^{-126}$ | `bounds.log2_eps_stat` |
| §6.2, Theorem C.10 | $\zeta_1=130997$, $\zeta_2=350209$ | `bounds.stmsis_bounds` |
| §6.3 | device $11.5$ kB per attempt, A $14.7$ kB, signature $2420$ B | `signing_cost.duet_row`, `duet44.SIG_BYTES` |
| §6.3 | singular-value bounds $640$ and $773$, $K=9$ | `shares.sv_bounds_matching`, `signing_cost.search(*bounds_sv(640, 773))` |
| §6.3, finite precision | $(1+2^{-64})^{2050KQ_s}<1.17$; additive loss $0.16$; $\delta<2^{-187}$ for a loss below $2^{-126}$ | `bounds.ln_terms` (`prec`) |
| App. B.3 | equal tweaks w.p. $<2^{-125.5}$ | `bounds.tweak_numbers` |
| Lemma B.5 | $U_B<8.15\cdot10^{-12}$, $U_A<2.317\cdot10^{-6}$, $p_{\mathsf{good}}>0.96$ | `shares.U_B`, `shares.U_A`, `shares.p_good_lower` |
| Lemma B.5 | every threshold is multiplied by $1-2^{-32}$ (§6.3); $U_A$ uses the bounds $B^A_1-B_v=554-8\sqrt{39}$ and $B^A_2=504$ | `duet44.BA`, `duet44.B_V`, `shares.U_A` |
| Lemma B.6 | $t\leq22$, $2^{-8422}$, $2^{126}$ tweaks, $2^{251}$ pairs, $2^{-8170}$ | `bounds.tweak_numbers` |
| Lemma C.1 | $\delta_{\mathbf{w}}<2^{-14000}$, $\delta_{\mathsf{sh}}<2^{-1000}$, $\delta_{\mathsf{HB}}<2^{-5500}$ | `bounds.log2_deltas` |
| Remark C.6 | $\mathcal{R}_{\mathsf{rej}}^{KQ_s}<1.07$; $t_b\geq15.25$, $K\geq23$, $184$ kB | `bounds.ln_terms`, `signing_cost.additive_charge_t` |
| App. C | $Q=Q_H+15+4E+23Q_s$ | `bounds.q_count` |
| App. C | $1312$, $32$ and $832$ bytes | `bounds.lengths` |
| Lemma D.1 | $NU_A<2.375\cdot10^{-3}$, $1/(1-NU_A)<1.0024$, $NU_B/(1-NU_A)<2^{-26.83}$ | `shares.precert` |
| App. D | $1$ KiB per offset, $1025$ KiB, $32$ KiB | `bounds.precert_cost` |
| App. D | $\mathcal{R}'<1.08$, $\epsilon'_{\mathsf{stat}}<2^{-126}$, $13^{2048}/q^{1024}<2^{-15972}$ | `bounds.lnR_precert`, `bounds.log2_eps_stat_precert` |

## Scripts

| File | Contents |
|---|---|
| `duet44.py` | ML-DSA-44 constants and the parameters of Table 2. Every script imports them from here. |
| `shares.py` | The table $\chi_{\mathsf{sh}}$ and its moment bound, the spectrum and `TopSum`, $U_A$, $U_B$, $p_{\mathsf{good}}$ in exact rational arithmetic, the singular-value comparison, the base-share quantile. |
| `signing_cost.py` | $M^P_b$, $\alpha_P$, $\xi_P$, $\mathcal{R}^P_{\mathsf{rej}}$, the global checks $P_1,P_2$, $p_{\mathrm{att}}$, $K$ and bytes per signature; the search over $(\sigma_1,\sigma_2)$. |
| `bounds.py` | $\mathcal{R}$ in games (A), (B), (L), $\mathcal{R}'$ of App. D, $\epsilon_{\mathsf{stat}}$, $\delta_{\mathbf{w}},\delta_{\mathsf{sh}},\delta_{\mathsf{HB}}$, the tweak counts, $\zeta_1,\zeta_2$, the count $Q$, enrollment bytes. |
| `regularity.py` | $\epsilon_{\mathsf{reg}}$ of Lemma A.2: numeric evaluation and an exact rational enclosure. |
| `parity_check.py` | The exact posterior for one hint (Remark 3.7): distance $2^{-40.05}$ over $2048$ coefficients. |
| `posterior.py` | Table 3 rows $\sigma'$ and RMS posterior deviation; probability that $m$ hints determine a coefficient. |
| `core_svp.py` | Core-SVP estimate of the ML-DSA-44 key in the model of [DKL+18]. |
| `table1.py` | The cells of Table 1 marked $\approx$ and the Duet cell, on the basis that a response is sent only for locally accepted instances; the published figures (42 kB, 46 kB) are the `all` option. |
| `lattice_estimate.py` | Table 3: `stats` gives the widths, the posterior classes and the probability that the hints determine a coefficient; `classical` and `quantum` give the cost of every estimator attack on the homogeneous instance, and the 148 and 108 bits of an ML-DSA-44 key. `--rms` uses the root-mean-square width. |
| `hybrid_estimate.py` | The hybrid attack of §6.1: the exact per-class posterior, a guess over the most concentrated coefficients, and the estimator's primal hybrid on the rest. The search returns no guessed coefficient at $m\leq3$ (classical 132.1, 128.8, 126.5 and quantum 95.1, 92.2, 89.7 at $m=1,2,3$, all above the homogeneous figures). `--reduced-only` runs the whole attack sweep on the reduced instance instead. `validate` reproduces three docstring examples of the estimator. |
| `paper_constants.py` | All of the above in paper order, with assertions. |
| `results/p2_cache.json` | Counts of the Monte Carlo estimate of $P_2$ (400,000 trials, seed 7). Delete it to recompute. |

## Models

- **Success probability.** One instance succeeds with probability $p_{\mathsf{glob}}\,\alpha_A\alpha_B$, and an
  attempt with $K$ instances with $1-(1-p_{\mathsf{glob}}\alpha_A\alpha_B)^K$. $P_1$ is exact for a Gaussian of
  variance $2\sigma_1^2$. $P_2$ is a Monte Carlo estimate with $400{,}000$ trials: $t_0$ uniform, $c$ uniform in
  the challenge set, the low part of the commitment uniform. At Table 2, $p_{\mathrm{att}}=0.5053$ with standard
  error $0.0004$.
- **Communication.** Expected bytes per attempt, divided by $p_{\mathrm{att}}$. Flow 1 is the $32$-byte batch hash,
  flow 2 the $K$ commitments of A ($2944$ bytes each), and flow 3, per instance, the commitment and the
  response ($2944+2432$ bytes) if the device accepts it and the $32$-byte instance hash otherwise. The response
  takes $\lceil\log_2(2(10\sigma_1+B_1)+1)\rceil$ bits per coefficient. The message and the signature are not
  counted, and 1 kB is 1000 bytes.
- **Parameter search.** $\sigma_1\in\{16000,\ldots,26000\}$ and $\sigma_2\in\{4000,\ldots,12000\}$ in steps of
  $1000$: the least $K$ with $p_{\mathrm{att}}\geq1/2$, then the least bytes per signature.
- **Shares.** $U$ includes the implementation margin $(1-2^{-32})$ on the thresholds. The bounds on $U_A$ and
  $U_B$ are certified in rational arithmetic. The quantiles of the certified bound use $200{,}000$ shares.

## Table 1 notes

Convention: expected total over all signers per signature, in the smallest configuration (two signers, or three parties with an honest majority), ML-DSA-44, online plus message-independent preprocessing, and the response of an instance counted only if its signer accepts it locally (Duet's basis). Flows count every round of one attempt, including rounds that do not depend on the message. The protocols built on generic MPC or on a helper ([DKLS25], [KOP26], [BdCPST26], [LLWYYZ26], [SSHHY26]) have a preprocessing phase that produces correlated randomness. Its rounds are not counted in the flows, and its communication is the second figure of the cell where reported.

- **[BdCPST26].** Stands for its predecessor [BdCEPT26] (Quorus v1), which is not listed.
- **[DKLS25].** $14$ flows are the rounds of a whole attempt, which the paper does not split at the message.
- **[PPS26].** The figure uses parameters for up to $128$ decryptors and excludes ciphertext transfer. Its proof covers semi-honest adversaries.
- **[RRU26].** The signatures verify with the request salt as the context string. Its $2$ flows are one message-independent round and one online round.
- **Duet.** The figure uses shares of width $\sqrt{2/3}$ (§6). The row without offsets uses $K=2$ and shares redrawn until the bound is at most $284$ (§6.3, `signing_cost.search(*bounds_no_offsets(284))`).
- **Published figures.** [CdPENP26] $42$ kB, [RRU26] $42$ kB, [KLLS26] $46$ kB, each counting every response.

The cells marked $\approx$:

- **[CdPENP26].** `table1.cdpenp26`. Four times its per-party cost of 10.5 kB per attempt for $N=T=2$ at success probability $1/2$ (Table 3, Fig. 9: $K=2$, $r=252778$, $r'=252833$). The published figure counts every response, $42$ kB (`responses="all"`). The accepted-only figure scales the response part by $1/M$ with $M=(r'/r)^{n(k+\ell)}=1.561$, i.e. a local acceptance probability of about $0.64$, which gives $35.4$ kB.
- **[RRU26].** `table1.rru26`. Sends the messages of [CdPENP26] without the commitment hash: $41.87$ kB counting every response and $35.3$ kB accepted-only.
- **[KLLS26] (Pebble).** `table1.klls26`. Table 3 parameters for ML-DSA-44 with $(N,T)=(2,2)$: $k=2$ repetitions, $\sigma_y=50000$, $M=1.86$, success $0.4762$ per outer attempt. $46.37$ kB counting every response (2560 B each), $36.4$ kB accepted-only.
- **[SSHHY26] (SHIELD).** `table1.shield`. Online communication $7.7+0.045n$ MB per server and iteration (Table 7, ML-DSA-44) with two servers and $4.25$ expected iterations, $66.2$ MB. The paper reports the time of its preprocessing but not its communication, so that is not counted.
