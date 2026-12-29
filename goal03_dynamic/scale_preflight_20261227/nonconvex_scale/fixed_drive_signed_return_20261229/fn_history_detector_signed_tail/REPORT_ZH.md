# Exact TV-to-H audit and weaker source-specific physical tail criterion

Original actual whitened finite movie X, fixed dimension, independent unit Gaussian detector. No new physical data, no modified detector. Target t_R=p_B J_B with independently required t_R≥R^−K. Actual signed latent movie measure ν, |ν|≤μ, p=φ*ν, m=φ*μ, H=∫p²/m. Root assumes ||p||_1≤t_R R^{o(1)} and all-order true normalized exponential moments. Here audit and weaken which tail theorem would suffice.

## 1. Independent audit root tirg_actual_detector_TV_to_H_exponential
All inequalities and parameter order are correct:
* root Hermite normalization: use complex Cauchy radii √α_j in e^{z·y−z²/2}, √(α!)≤∏α_j^{α_j/2} to obtain |He_α(y)|/√α!≤exp(√n||y||+n/2).
* Exact shifted Gaussian second moment E He_α(N+x)²/α!=∏Σ_{k≤α_j} binom(α_j,k)x_j^{2k}/k!, bounded by exp(2√n||x||) using binomial and Bessel series.
* For compact signed source total mass≤1, Jensen and multinomial give high Hermite tail Σ_{n>N} M^{2n}/n!; geometric/Stirling bound correct.
* Root all-order physical exponential assumption permits independently tiny a0>0 with superpolynomial tail in latent ball radius M=√(a0 logR), and simultaneously large observed B. Actual density lower on core correct. Errors in true relative norm use original μ and cannot replace it with Gaussian latent law.
No algebra error found. This is strictly conditional on physical all-order exponential moments in fixed detector normalization, not finite-R quartic tails or finite-order subpower moments.

## 2. Whole-system exponential tails can be replaced by signed-source tail and true mixture small ball
Assume only:
(A) actual μ has a deterministic radius M0,R=o(√logR) with μ(B_{M0,R})≥R^{-o(1)}. In particular actual bounded whitened second moment implies constant M0 and ≥1/2 mass by Markov; ordinary bounded matched SNR in each fixed mode suffices if independently established.
(B) for every fixed tiny a0>0 and A>0,
    |ν|({||X||>√(a0 logR)}) ≤ R^−A+o(1).
It is enough instead to have true latent squared-mark tail
    ∫_{||X||>M} (dν/dμ)² dμ ≤ R^−A+o(1)
for every a0,A, since Cauchy implies (B) with A halved, or directly the relative detector tail norm ||φ*(ν−ν_M)/√m||₂ superpolynomial AND the corresponding L1 tail (implied by norm). These are source-specific conditions, not necessarily tails of positive μ, and not equality to desired H theorem.

Proof: choose A arbitrarily large relative K; choose B fixed sufficiently large so Gaussian noise beyond √(B logR)−√logR has probability ≤R^−A+o(1). Set L=√(B logR). For any a0≤1, compact p_M=φ*ν_M obeys |p_M|≤φ*|ν_M|≤m, and outside observed core,
    ∫_{||y||>L} p_M²/m ≤ ∫_{||y||>L}|p_M| ≤ R^−A+o(1).
Last uses compact shift and original Gaussian, NOT observed μ tail. For ν-tail, conditional Jensen gives ||(p−p_M)/√m||₂²≤∫tail (dν/dμ)²dμ≤|ν|(tail); and ||p_M||₁≤||p||₁+|ν|(tail). Under direct relative residual norm assumption use Cauchy instead. Thus tail errors negligible relative t_R².

On core use actual positive mixture small ball independent of signed cutoff:
    m(y)≥μ(B_M0) φ(y)e^{-M0 L−M0²/2} = φ(y) R^{-o(1)}.
Choose δ small (N=δ logR) to pay root Hermite low coefficient loss, then a0 tiny to pay high-degree tail exponent as in root proof. The shifted Gaussian tail of truncated source needed in low-coefficient calculation is already paid by compact ball; no μ observed tail used. Consequently for any η>0 true H≤t_R² R^{η+o(1)}, i.e.
    **H ≤ t_R² R^{o(1)} under A+B and actual TV.**
This condition distinguishes low observed signed arrow tail from latent *positive* distribution tail. E.g. positive μ may have polynomially rare distant blobs entirely time symmetric/sign unmarked and contribute zero ν there; they need not satisfy all-order exp hypothesis. This is a genuine weakening of required physics. Source tail is an actual signed projection on noise-free original movie; cannot infer it from observed TV alone, or from rapidly recovering hidden drive using unobserved paths.

## 3. Actual physical stationary low-mode route and scope
Previous exact original marginal equation in fn_history_low_mode_moments has S=|X_k|², P_k=ES, w'(S)=−λ_k(S)w(S), λ=−E Re(bar X_k b_k)|S/S. It already includes all true high/low conditional quartic/active force, not passive Gibbs. Strong enough explicit sufficient criterion for each fixed camera leg:
    for every q>0, some finite L_q independent R has
    P_k λ_k(S) ≥ 2q for all S≥L_q P_k.
Then for normalized s=S/P_k≥L_q survival tail H_k(s+t)≤e^{-2q t} H_k(s), so E exp(q S/P_k)≤e^{q L_q}(1+q/(2q−q))=2e^{q L_q}. More generally L_q=o(logR) suffices for subpower. If physical signal/noise power P_k/ν_k bounded uniformly, a finite collection of such marginals implies every fixed q exponential movie norm by Hölder across frames without time independence; if ratio grows, need appropriately stronger quantitative bounds in detector units. This is an exact actual conditional drift target, unlike unconditional mass renormalization. Previous approximate monotonicity/positive hazard sufficient all fixed moments gives only one exponential radius and is NOT enough for root arbitrary small cutoff coefficient. A uniform positive normalized slope outside fixed normalized radius, together with lower hazard there, would give the required all-q tail.

Physical issue: direct derivative identity 2S λ'_k(S)=uS + actual hidden harmonic terms − actual projected conditional score covariance. For current original physical family known true radial moment bounds and active Fisher control bound the score covariance only in a global weighted norm with large polynomial R cost. They do not supply the needed pointwise normalized tail hazard, even at S≈P logR. Global radial quartic tails are in Ztot/R and cannot bound these fixed low-mode amplitudes after detector whitening. Collaborator archived prior/fisher/HIGH.md §376 likewise only P_i≳R^-2 and polynomial high moments; their channel/channel.md §48 states finite-box polynomial density but order-dependent constants still owing. No actual normalized exponential tail or signed-source superpolynomial tail certificate found in these existing proofs.

No further physical sampling. The physical bottleneck is now narrower: either actual normalized single-mode radial hazard eventually arbitrarily large, or much weaker actual tail of the signed movie source plus genuine camera small ball. Neither is currently proved along full true critical family, and all-order positive μ assumption must not be claimed as established. Gate D unchanged.
