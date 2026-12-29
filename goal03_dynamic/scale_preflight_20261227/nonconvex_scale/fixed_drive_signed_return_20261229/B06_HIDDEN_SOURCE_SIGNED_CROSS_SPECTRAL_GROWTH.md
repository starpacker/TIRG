# B06 — actual H_m growth must contain a signed zero/hidden connected response
2026-12-30 Shanghai. Builds on collaborator [round5 power criterion and deep window](https://github.com/starpacker/TIRG/blob/a27605f168881a6725614e34f54bdbd9035225f5/reports/TIRG_BOUNTY_D-B06_worker/round5/power/AUDIT_DEEP_ZH.md) and B06_HIDDEN_SOURCE_SPECTRUM_CONNECTED_LEDGER.md. Original physical protocol unchanged. Goal: constrain the actual filtered source using its *signed* cross with W, not merely positive total power.

## 1. Exact source filter with true q, no independent forcing assumption
Use physical s=9t_phys, S=E W², χ=VS, W=q−m, A=∫η². True one-arm drift in the collaborator notation is
 dW=(-δ(KW)+δH_m)ds+√(2/V)dB₀,
 K=τ+A/6+(q²+qm+m²)/18,
 H_m=a∫|Dη|²−∫η³/18−mA/6.
Define U_X(s)=∫₀∞e^(−u)δX(s−u)du. From the true integral equation or integration by parts against the deterministic exponential,
 **U_{H_m}=W−U_W+U_{KW}−N**, N=√(2/V)∫_{−∞}^s e^(−(s−t))dB₀(t).
EN²=1/V. N is not assumed independent of W or H_m. 

The collaborator round5 deep proof gives, on −.234≤τ≤0, some fixed T and positive d (e.g. d=.0002 for the deepest window) with P(T⁻¹∫₀^T K≤d)≤V⁻⁸, and uniform fourth moments/good-domain bounds as in the original radial estimates. Their proof also uses ||KW||₂≤C√S and S≥c/V. We take these exact inherited hypotheses, not a pointwise restoring assumption.

## 2. Genuine critical slowing forces signed exponential-lag response
Suppose χ→∞ and the actual q correlation tends to one at every fixed physical lag. Equivalently ||W(s−u)−W(s)||₂=o(√S) for each fixed u, uniformly on any fixed compact physical lag window under the corresponding zero-frequency spectral concentration; pointwise suffices for the integrals below. The collaborator deep proof gives
 E[K W²]=E[W(0)² T⁻¹∫₀^T K(t)dt]+o(S)≥d S−o(S).
For the first equality, compare W(0)² with W(t)² using Cauchy on the fixed good domain and tail control. No prescribed q shape or S→0 is needed. If slow relaxation is established by the direct forward-backward bound from e62b037, this condition follows from E v_q²=o(S) and χ→∞.

Then E W(W−U_W)=o(S) by dominated convergence using normalized covariance. For the true signed contribution:
 |E W U_{KW}−E K W²| ≤∫₀∞e^(−u)||W(s)−W(s−u)||₂ ||δ(KW)||₂ du=o(S).
The bound uses only the actual same-history product KW and the inherited ||KW||₂≤C√S. By χ→∞, |E WN|≤√(S/V)=o(S). The exact filter identity therefore proves
 **liminf E[W U_{H_m}]/S ≥ d>0.**
This uses the exact exponential window in the source power definition, so one does not need a frequency-dependent sharp cutoff or an L¹ bound on a sinc filter. It is not inferred from P(H_m) alone: a large source variance of the wrong sign cannot satisfy it. By Cauchy it also yields P(H_m)≥(d−o(1))² S, consistent with the collaborator's stronger unconditional equivalence.

## 3. Only specific connected cumulants carry this signed cross response
Let Y_k=η̂_k, k≠0, and α_k=a|k/R|²−m/6, β=−1/18. Translation invariance of the true stationary one-arm process gives pair covariance E W(s)Y_k(t)=0 at all real lags for every nonzero k. All one-point means of W and Y_k are zero. Thus even for fully non-Gaussian joint laws,
 E[W(s)δH_m(s−u)]
 = Σ_k α_k κ₃(W(s),Y_k(s−u),Y_{−k}(s−u))
 + β Σ_{k+l+n=0, all nonzero} κ₄(W(s),Y_k(s−u),Y_l(s−u),Y_n(s−u)).
No disconnected Gaussian pairing survives: every four-point 2+2 partition pairs W with a nonzero charge, and odd expressions are centered. This identity is exact for each lag.

Define the nonnegative actual weighted envelopes
 K₃^0(R)=sup_k ∫₀∞e^(−u)|κ₃(W(s),Y_k(s−u),Y_{−k}(s−u))|du,
 K₄^0(R)=sup_T ∫₀∞e^(−u)|κ₄(W(s),Y_k(s−u),Y_l(s−u),Y_n(s−u))|du.
Then |E WU_Hm|≤C(V K₃^0+V² K₄^0), since the retained set has O(V) modes and O(V²) neutral triples. Thus along the genuinely slow susceptibility-divergent sequence:
 **V² K₃^0 + V³ K₄^0 ≥ c χ** (liminf ratio positive).
There is no √χ exception from products of triples and no extra static two-point-envelope hypothesis, unlike the source auto-spectrum ledger. This is a stronger *mixed* target: at least one actual normalized connected response with one zero-coordinate leg must grow order χ. The true signed weighted sum itself has positive lower ≥dS, not merely some large absolute cumulant. If K₃^0=O(V⁻²) and K₄^0=O(V⁻³) hold on a candidate τ window, true slow criticality with χ→∞ there is excluded. These are sufficient estimates, currently not established for M1.

## 4. Equivalent spatial response observable for the next proof
Translation invariance transforms those sums into the exponential-lag integral of the connected spatial-average correlation of the true local hidden source a|Dη|²−η³/18−mη²/6 with q. Thus one may prove the needed upper through an actual signed two-point response bound in spatial coordinates or operator-moment correlation, instead of controlling all individual cumulants. It is not necessary to estimate generic order-six cumulants if one can show the two mixed ledgers are o(S) directly under the physical candidate conditions.

A useful paired route remains: the direct time criterion says if χ→∞ yet q stays fast, then true conditional hidden force variance ≥const·S and its old-history part must carry it; if q genuinely slows, the signed connected response above must grow. These are distinct cases. The original definition of ξ and first-shell clock still need their own actual control; one cannot rule out mere cusp length by this integrated q test. Gate D OPEN.
