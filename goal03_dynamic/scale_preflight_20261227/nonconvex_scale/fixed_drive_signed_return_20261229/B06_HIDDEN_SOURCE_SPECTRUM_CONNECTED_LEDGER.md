# B06 — true H_m spectral power: exact connected-cumulant ledger and growth thresholds
2026-12-30 Shanghai. Original continuous stationary M1, one fixed physical drive sign, zero external field. Uses collaborator's new [D-B06 round5 hidden source theorem](https://github.com/starpacker/TIRG/tree/a27605f168881a6725614e34f54bdbd9035225f5/reports/TIRG_BOUNTY_D-B06_worker/round5) at fixed mass window −.234≤τ≤0. No new data or Gaussian replacement. The target is precisely the actual hidden source spectral growth which the new collaboration theorem reduced the critical question to. 

## 1. Definition and full time normalization
Write physical ψ=X_eng/√R, s=9t_phys, V=R³. q=∫ψ, η=ψ−q, m=Eq, S=Var(q), χ=VS. For nonzero retained integer k, Y_k(s)=η̂_k(s), with Y_{−k}=conj Y_k. Translation symmetry gives E Y_k=0 and time-lag covariance E[Y_k(t)Y_l(0)]=1_{k+l=0} C_k(t), C_{−k}=conj C_k. Let s_k=C_k(0)≥0; |C_k(t)|≤s_k by actual stationarity. In the bounded physical mass window Σ_{k≠0}s_k=EA=O(1) by original radial moments. This does not assume a Gaussian law or orthogonality of higher powers.

Set α_k=a|k/R|²−m/6 (bounded), β=−1/18; T={(k,l,n): k+l+n=0, all three nonzero retained}. Then
 Q(s)=Σ_k α_k Y_k(s)Y_{−k}(s), C(s)=Σ_{T}Y_k(s)Y_l(s)Y_n(s),
 H_m=Q+β C,
 exactly the collaborator source. Its centered filtered power is
 **P(H_m)=E[(∫₀∞ e^(-u)δH_m(s−u)du)²]=(1/2)∫_R e^(−|t|) Cov(H_m(t),H_m(0))dt.**
The identity follows by Fubini under finite actual second moments. Keep this single signed source: do not independently square active, cubic, and mean-field terms.

## 2. Exact pair part, retaining actual non-Gaussian connected remainder
Use the joint cumulant identities algebraically for the actual two-time joint law. No probability law is replaced. For each time t:
- Cov(Q_t,Q_0) = 2Σ α_k² |C_k(t)|² + the weighted κ4 term of (Y_k(t),Y_{−k}(t),Y_l(0),Y_{−l}(0)).
- Cov(Q_t,C_0) = weighted κ5 + the 6 possible cross-time pair×κ3 partitions. The within-quadratic pair×pure-cubic mean is subtracted by covariance; a within-triple pair would require remaining zero mode, excluded. Cov(C_t,Q_0) is the time-reversed analogue.
- Cov(C_t,C_0) = 6Σ_T C_k(t)C_l(t)C_n(t) + weighted κ6 + 9 cross-time pair×κ4 partitions + 9 genuinely mixed κ3×κ3 partitions. The pure-side triple×triple product cancels the means. The surviving pair-only partitions are exactly the 3! cross-pair permutations; both within-side pairs are forbidden since no zero legs are present.

Thus
 P(H_m)=P_pair+P_conn
 with the explicit actual pair integrand
 C_pair(t)=2Σ α_k² |C_k(t)|² + 6β² Σ_T C_k(t)C_l(t)C_n(t).
P_pair denotes its e^(-|t|)/2 integral. P_conn is the **signed sum** of all the listed non-pair terms, with α and β weighting before integration. One may bound its absolute value for a sufficient criterion, but cannot declare the separated contributions independent. In particular a product of two genuine three-point cumulants is not a disconnected Gaussian pairing.

Direct actual bound: |P_pair| ≤C[Σ_k s_k²+Σ_T s_k s_l s_n].
If the candidate shrinking critical cloud has s_max=O(S), S→0, and some growing integer K satisfies K³ S→0 and sup_{|k|>K}s_k=o(S), split the sums into low and high legs. Low pair-square ≤C K³ S²=o(S); high square ≤sup_high s ×Σs=o(S). Cubic all-low ≤C K⁶ S³=o(S); for a term with at least one high leg, bound that leg by sup_high s and sum the other two independently, ≤3 sup_high s (Σs)²=o(S). Thus **P_pair=o(S)** for this actual two-point localization criterion, irrespective of hidden non-Gaussian time correlations. This criterion is not presumed for original M1. It is weaker than a universal momentum exponent.

Example only, conditional: if s_k≤C R^(α−3)|k|^(−α) for all nonzero k, α∈(0,3), and S≥c R^(α−3), then take small K=R^δ, 0<δ<(3−α)/3. All conditions hold (α>0). This includes ordinary low-momentum critical shapes but does not assert that M1 has an Ising spectrum.

## 3. Necessary connected growth using the collaborator's actual source theorem
Round5 proves (on its true bounded mass window, no confirmation) c χ≤1+V P(H_m)≤C χ. Thus if χ→∞ and the above actual two-point localization criterion holds, then
 **liminf P_conn/S>0**
 and in particular V P_conn must grow at least order χ: the actual source's required critical power cannot come solely from Wick-style pair contractions built from the measured actual two-point propagators. It must come from signed non-Gaussian connected higher cumulants or mixed triple partitions. This separates the physical mechanism from merely accumulating slow Gaussian modes.

For a quantitative sufficient *no-divergence* criterion define K_n(R) as an upper bound on every actual order-n joint cumulant of the indicated nonzero Fourier coordinates at two times (take sup over t or weighted integral envelope if handled separately for product terms). Translation invariance enforces total charge zero for each connected cluster. Let N=O(V). Exact partition counting gives
 |P_conn| ≤ C[N² K₄ + N³ K₅ + N K₃ Σs + N² K₄ Σs + N³ K₃² + N⁴ K₆].
Proof of the nontrivial counts: Q×C cross pair fixes one triple leg to the negative of a quadratic leg, leaving O(N) choices for remaining independent triple mode and weighted sum Σs. C×C cross pair leaves O(N²) choices for the remaining two independent legs after fixing the paired momentum, again weighted by Σs. A mixed 3+3 partition requires the single k leg in the mixed group to equal the remaining l leg of the other side (since sum l=0), leaving at most N³ configurations. Full charge-neutral triple × triple count ≤N⁴. These bounds keep the actual cross-time covariance |C_k(t)|≤s_k, multiplying only by actual cumulant bounds. Constants involve bounded α,β and N/V, independent of R. All terms are valid for finite R.

Using Σs=O(1) and multiplying by V:
 **V |P_conn| ≤ C[ M₃+M₃²+M₄+M₅+M₆ ], M_n=V^(n−1) K_n.**
In particular actual uniform volume-order connected bounds K_n=O(V^(1−n)), n=3..6, yield P_conn=O(V⁻¹). If additionally P_pair=o(S) and χ→∞, contradict the source theorem. More generally, in the critical localization case at least one of {M₃,M₃²,M₄,M₅,M₆} must be Ω(χ) along a subsequence (or their sum uniformly). A merely bounded normalized cumulant is insufficient. If only the mixed triple×triple product dominates, at least M₃=Ω(√χ); otherwise a normalized connected cumulant must grow Ω(χ). This is a concrete target for actual original conditional history estimates.

## 4. What remains to be proved
A useful next bound is on the actual weighted connected terms, not necessarily their sup K_n. The thin movable-shell estimate gives local conditional variance only; it does not control all cross-shell low-history neutral covariance, which lies precisely in P_conn. Use true conditional concentration plus signed old-prefix cross-correlations to estimate these terms. If the connected ledger remains O(1/V) (or o(S) under actual spectral localization), the new collaborator result excludes a true susceptibility divergence over −.234≤τ≤0. If it grows, establish whether it's a true collective two-time critical mode with independent ξ and physical clock, not a sharp-cutoff artifact. A finite-box pointwise spectrum or Gaussian proxy cannot settle this. No new physical acquisition; original Gate D OPEN.
