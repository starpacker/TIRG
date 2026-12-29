# 对真实稀有权 entropy / fast kernel / projected cubic 三份证明的独立核验

审计原真实固定物理驱动 M1、原五帧、同一工程/physical normalization 的
- tirg_actual_weighted_path_entropy_pair/REPORT_ZH.md
- tirg_actual_fast_kernel_rare_score/REPORT_ZH.md
- tirg_actual_projected_cubic_rare_energy/REPORT_ZH.md.
No new physical samples, no Git write, no confirmation. Core estimates and constants/powers verified. Main additions: sharper initial entropy without log R, no maximum path-energy assumption needed for deterministic BV projected-cubic fee, and explicit restriction on transferring path-dependent Doob weights to the conditional entropy pair.

## 1. Föllmer and true time reversal: factors checked

Let P stationary actual branch with b=−DU+F, P0 same Hamiltonian stationary passive reversible with b0=−DU, diffusion √2. Fixed movie weight W(Y)∈[0,1], h=E W>0; Q=dQ/dP=E[W|latent path]/h after integrating unchanged Gaussian detector. Thus Q≪P, bounded density ratio 1/h, D(Q||P)≤log1/h, including initial entropy. In the natural forward filtration, Föllmer drift has b+2u with ∫E_Q|u|²≤log1/h (diffusion √2). To justify reference P0 entropy even if Novikov at arbitrary large parameter is not immediate, use local Girsanov on expanding balls, both actual/passive finite-R nonexplosion and uniqueness, strictly positive initial densities. This gives mutual AC for full finite time laws (stopped RN derivatives, union of paths staying within some finite ball; neither law explodes). Under P,
 log(dP/dP0) = log(ρ/μ)(X0) + 1/√2∫ F·dB_P + 1/4∫|F|².
Under Q, dB_P=dB_Q+√2u dt; adapted stochastic integral expectation zero by finite Q F² integral. Initial log integrable by finite D(Q0||μ) and bounded D(Q0||ρ) (negative entropy parts always controlled). Chain rule then explicitly
 D(Q||P0) = D(Q0||μ)+∫E_Q |u+F/2|²
under exact Föllmer energy identity, or the corresponding ≤ bound follows from ∫u²≤log1/h and the cross-term Cauchy. No need assume Q Markov. If exact energy identity is only available as ≤ relative entropy, use inequality with D(Q||P) instead, giving same desired upper. All prefactors in root polynomial scaling are valid.

Under inverse path Q^rev, P0 reversal invariant, hence D(Q^rev||P0)=same D. Relative controls U_f,U_b (drift b0+2U) with both energy bounds. Conditional forward/backward drift SUM (backward defined as drift of reverse chronological displacement, not backward derivative with negative sign) is 2D log q_t. Verify via test φ and stationary diffusion cross variation:
 E φ(X_t)(b_f+b_b) = lim ε^-1 E φ(X_t)(Δ_+X+Δ_-X)=−2E Dφ,
where reverse increment Δ_-X=X_(t−ε)−X_t. First use time-integrated smooth compact test and localize each L² Föllmer process; quadratic variation of sqrt2 Brownian gives2, drift cross terms vanish by L² differentiability/integrability in time. Thus weak score formula D_X log(q_t/μ)=E_Q[U_f+U_b|X_t], a.e. t (not arbitrary endpoints). Jensen gives ∫ E score²≤2(∫Ef²+∫Eb²)≤4 D(Q||P0). All signs/factors check.

## 2. Sharpen actual initial entropy: eliminate spurious log R by natural volume scaling

Actual earlier quartic-energy Lyapunov (tirg_actual_quartic_energy_exponential_tail) gave L U≤C R⁵−c||DU||², pointwise F²≤C g_phys² R³ Q4_eng, true stationary E Q4_eng≤C R². All assumptions original family u_R∼R,r_R=O(R²), fixed g_phys bounded. Hence actual stationary ∫||DU||²ρ≤CR⁵, ∫|b|²ρ≤CR⁵. Absolute Fisher I_X≤∫|b|²ρ (stationary Fokker–Planck, not a reversible bound). A fully localizing proof: convolve stationary density/flux with small Gaussian. Then mollified flux b_ε ρ_ε has ∫|b_ε|²ρ_ε≤∫|b|²ρ by conditional Jensen. Smooth ρ_ε bounded above and log ρ_ε bounded below quadratically (positive mass on a compact set). Integrate mollified divergence equation against cutoff logρ_ε, boundary terms tend to zero by finite stationary polynomial moments and Gaussian kernel derivative moments. Cauchy bounds I(ρ_ε) by flux energy; lower semicontinuity of Fisher gives desired bound. This avoids assuming stationary true score moments before proof.

Let y=R X (pure mathematical scaling), n=N_R∼R³, ρ_y=R^-nρ_X, I_y=R^-2 I_X≤CR³≤Cn. The product Sobolev proof in root §5 can retain the dimension gain:
   ||u||_{2n/(n−2)} ≤ (2(n−1)/(n−2)) ∏||∂_j u||₂^(1/n)
                     ≤ 4 ||Du||₂ /√n.
First inequality is Loomis–Whitney along coordinates and Cauchy with v=|u|^{2(n−1)/(n−2)}; second geometric/arithmetic mean. For u=√ρ_y, ||D√ρ_y||₂²=I_y/4, thus ||√ρ_y||_{2n/(n−2)}²≤4 I_y/n≤C. α=2/(n−2): Eρ_y ρ_y^α≤C^{n/(n−2)}≤C' (n≥3). Since Q0/ρ≤1/h,
   E_Q log_+ρ_y ≤ α^-1[log1/h+log(1+C')] ≤ C n(1+log1/h).
Also U(X)≥c R²||X||²−CR³ (any fixed c positive after quartic Young absorbs negative mass and c term). Thus scaled normalization log Z_y=log(R^n Z_X)≤CR³ by ordinary Gaussian integral in y. Crucial cancellation log ρ_X+log Z_X=logρ_y+log Z_y exactly. Actual tilted U upper via stationary exponential quartic-energy tail ≤C(R³+log1/h). Hence genuine improvement
   **D(Q0||μ)≤ C R³ (1+log1/h).**
No hidden LR, no R-log from dimension entropy. Same proof at every deterministic cut, no path maximal premise. Active action bound E_Q∫_I F² ≤Cℓ g_phys²[R⁵+R² log1/h] still holds. Root fast-kernel equations (1)–(2) can therefore replace B=1+log(1+R)+log1/h by B0=1+log1/h in true initial and path score terms; movie readout entropy B_h may retain logR from independently bounded whitened signal. Modest improvement, not elimination of h logarithm or critical exponent proof. For h finite-power in R, still subpower.

## 3. Fast deterministic kernel and conditional pair: scope and caveat

For every subinterval I, Q_I is marginal of SAME Q: density ratio≤1/h, physical stationary reference P_I, passive P0_I reversible. Initial bound above at a, action length ℓ, same time-reversal formula. Layer cake for k≥0 deterministic with ≤M0 interval components each superlevel gives ∫k score²≤C[M0 R³ B0||k||∞+g_phys²(R⁵+R²B0)||k||1]. For k_R=κR²exp(−κR²Δt), sup κR², norm1≤1, no additional high R loss. Correct.

Physical safe-high conditional μ_H|L has Hessian≥c V, V=R³ in ψ=X/√R; passive conditional LSI D( q_H|L || μ_H|L)≤(C/V) E|Dψ log ratios|². Dψ=√R D_X, hence weighted time entropy factor R/V=R^-2. Conditional pair concentration Lipschitz CK³ gives squared bias CK⁶/V times relative entropy, verified. The density disintegration difference
 E_Q log(ρ_H|L/μ_H|L)=E_{q_L}[D(q_H|L||μ_H|L)−D(q_H|L||ρ_H|L)]
is exact finite given these entropy bounds and Q_t/ρ≤1/h, and provides required one-sided inequality. Root final K⁶ h factors are R/V²=R^-5 times score and match. W(Y) condition is essential:

* For e_t(L_t,Y)=E_P[C_K|L_t,Y]−g_K(L_t), the entropy conditional decomposition needs W measurable in (L_t,Y) (fixed W(Y) sufficient all t). Cannot directly insert W_* = sup history martingale² (general path dependent): E[W_* e_t²]=E[E(W_*|L,Y)e_t²], but reweighted original conditional density H then changes. In general E[E(W_*|L,Y) log ρ_H/μ] != E[W_* log ρ_H/μ]; the per-cut projection of W_* would generate different tilted path Q_t, losing the common fast-score proof. This is an application caveat, not a flaw in the stated root W(Y) theorem.
* Likewise L_t is instantaneous mathematical low block. A whole low history L_≤t introduces additional conditional mutual information and no direct passive conditional Gibbs LSI. Do not simply rename L_t as history. 
* For direct amplitude-level pair bounds, if specific C_K and g_K already have pointwise polynomial physical Q4 envelope (root full-rare-amplitude lemma), arbitrary path W_* is fine without entropy: let barW_t=E[W_*|L,Y] of same mass. Jensen gives E[W_* |e_t|²]≤2 E[barW_t |C_K|²]+2 E[barW_t |g_K|²]. Each bounded rare weight of mean h gets true single-time radial envelope O(h(1+B/R³)^m). This preserves h-subpower absolute amplitude under arbitrary path weight, but not sharpened entropy bias g_phys or inverse-R smallness. 
* Random fast kernels can be paid by pointwise deterministic envelope (e.g. actual pathwise high contraction); expectation-only envelope plus correlation is not enough for this layer cake.

## 4. Projected cubic rare time energy: rigorous BV proof, no maximum tail needed

Physical ψ=X/√R, L_eng=R² L_phys, physical diffusion1/V, V=R³. ∇ψ Q4=4 Πψ³, Δψ Q4=12 N_R Z due complete real Fourier modes; physical kinetic integral <ψ³,K'ψ>=3∫ψ²|∇'ψ|²≥0. Physical active Bernstein pointwise ||Π|∇'ψ|²||₂ ≤ C Q4^{1/2}. Young plus bounded r',u'>0 yields root exact L_engQ4≤R²[C(1+Q4)−c||Πψ³||²]. On Q tilt, the extra drift term is (8/√R)u·Πψ³≤(c/2)R²||Πψ³||²+CR^-3|u|², so after normalization (2) coefficient R^-5||k||∞ log1/h correct. Importantly with deterministic nonnegative BV k, root does not need true maximum Q4 tail (which independently exists):
Use smooth increasing concave f_m(Q4), f_m'∈[0,1], f_m'→1, f_m''≤0, derivative zero outside large positive Q4; since Q4 coercive this gives bounded compact-support derivatives. Ito under Q has extra f_m'' Γ term nonpositive, absorb u term with f_m' multiplier. Nonnegative projected dissipation ∫k f_m' ||Πψ³||². Let m_m(t)=E_Q f_m(Q4(t)), absolutely continuous after usual localization of the finite-energy Föllmer control. Integrate inequality with deterministic BV k and integrate by parts in time. Endpoint and variation fees ≤(2||k||∞+TV(k)) sup_t E_Q Q4(t), not E_Q sup Q4. The uniform pointwise stationary rare tail gives sup_t E_Q Q4≤C(1+B0/R³), irrespective of future-dependent W or α. Let m→∞ by Fatou on nonnegative dissipation and bounded RHS. This directly reproduces root (2) and actually removes unnecessary maximal-tail premise and log R there as well (unless other signal factors). No unprojected L6 conclusion.

Doob weighting: if U bounded original sign posterior and u_t=E[U|low filtration] under a fixed branch, Doob L2 gives E W_*≤4E U². If U defined under four-arm mixture and using same mixture martingale, apply Doob under mixture; each physical branch dominated by4× mixture gives E_arm W_*≤16 p_B², regardless of whether u_t is a martingale under individual branch. This constant also covers U from mixture with u_t recalculated under branch. One need not illegally use a mixture conditional martingale as a branch martingale. Apply projected-cubic rare energy to each branch, or combine with concavity Σπ_i h_i log1/h_i≤h log1/h. Since h(1+B0/R³) is monotone on (0,1], h smaller than p_B² is safe; p_B=0 exact zero. Similar J branch and marks. Product p_B J via Cauchy needs true normalized row op bound and actual reached direction norm; no independent-arm assumption. This proves genuine projected cubic energy, not automatic entire signed covariance suppression.

## 5. Verdict

No substantive sign, factor, physical R scaling, entropy or Lyapunov error found in three lemmas in their stated scopes. Added rigorous localizations, sharper entropy normalization, and a precise limitation on path-dependent weights / low history conditionings. These are useful true bounds but do not yet control the full multi-direction hidden posterior or numerical KL / critical Jp ratio; keep Gate D open. 
