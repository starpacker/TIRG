# Actual signed centered thermal-mass correlator: direct high initial gradient layer and true remaining low feedback

In the actual signed imbalance correlator elimination, the variable mass term is C_{D,μD}(h)=〈D,P_h(μD)〉−〈μD,P_hD〉. A constant μ contributes exactly zero, so use g0=(V−c)D with V=uΣ_H real power (same actual common damping convention), any deterministic c (e.g. D²-weighted optimal centering), H disjoint b,c. Bare r cancels; do not assume centered V small. Below one further direct high-layer bound uses the other agent's true outer shell tangent contraction theorem (shell/theorem.md and shell/memory.md in signed archive), conditional on the actual physical family satisfying their r_R/R²≥−1 and sufficiently thin shell; no assumption of active conditional Gibbs or global spectral gap. If this bare-envelope condition not separately verified in a physical scale, the bound remains conditional.

## 1. Actual stationary signed gradient representation
For arbitrary real f,g0 in true stationary L², domain by finite-R polynomial moments and semigroup smoothing, with centered variables as appropriate,
 C_{f,g0}(h)=2∫₀^∞ [〈∇P_t f,∇P_{t+h}g0〉−〈∇P_{t+h}f,∇P_t g0〉]dt.
Proof use true stationarity on L(P_t f·P_{t+h}g0), then integrate derivative in t; uniqueness/mixing at each fixed finite dimension makes final covariance zero. Also ||∇P_t f||² integrated over t equals Var(f)/2. This requires only actual stationary diffusion, no detailed balance. It preserves full signed high and low contributions, not independent unsigned kernels.

Let U^f_H(t)=∇_H P_t f and U^f_L rest. Real high tangent operator B_H=L+(Db)_{HH}^T, S_H(t)=e^{tB_H}; A=(Db)_{LH}^T. The proven true pointwise shell contraction gives ||S_H(t)||_{L²→L²}≤e^{−Λt}, Λ=.1R². For f=D, initial U_H^D(0)=0. For g0=(V−c)D, initial q=D∇_H V exactly (c disappears).
  U_H^{g0}(t)=S_H(t)q+∫₀ᵗ S_H(t−s) A U_L^{g0}(s)ds.
The *direct initial high gradient layer* in C_{D,g0}, after this exact decomposition, is
  C_init=2∫₀^∞ [〈U_H^D(t), S_H(t+h)q〉−〈U_H^D(t+h),S_H(t)q〉]dt.
It includes an extra short memory on this initial insertion even when the actual high variable is correlated with D.

## 2. Positive-power relative initial-layer bound
Write σ_D=sqrt(Varρ D). True contraction and total signed gradient energy give
  **|C_init|≤σ_D ||q||₂ (1+e^{−Λh})/sqrt(Λ).**
Indeed ||S_H(t)q||_{L²(dt dρ)}≤||q||₂/sqrt(2Λ), and ||U_H^D||≤σ_D/sqrt2; for shifted q use e^{−Λh}. Thus this direct high insertion pays one positive R power *relative to its actual q norm*. q=D∇V can grow strongly, so this is not an absolute Jp bound.

Stronger time-local version for any a>0: define true achieved prediction dissipation
  Δ_D(h,a)=||P_h(D−ED)||₂²−||P_{h+a}(D−ED)||₂²≥0.
Using the exact dissipation over t∈[h,h+a] and splitting at t=a,
  **|C_init|≤||q||₂/√Λ [σ_D e^{−Λh}+√Δ_D(h,a)+σ_D e^{−Λa}].**
At a=N log R/Λ, tail terms are exponential or R^−N. This replaces any arbitrary uniform high slope assumption by an actual low predictor variance loss. Moreover Δ_D(h,a)≤2σ_D||D−P_a D||₂ ≤2σ_D sqrt(E[(D(X_a)−D(X_0))²]), by contraction, commutation of true time semigroup, and Jensen. The very short time a is only an analytic diagnostic, not changing physical h or acquiring new trajectories.

## 3. What remains
This only prices the explicit initial high gradient term of the mass covariance; U_L^{g0} receives actual feedback including q, and the driven high gradient integral cannot be discarded. Nor does it price other signed μ and parity score insertions from the dual-correlator report. The actual relative norm ||D∇V|| and actual directional Δ_D must be controlled with true physical scales and p_B J_B. No use of passive Gibbs gap for the actual active arm; no new data or Gate D pass.
