# B06 — actual source amplification must remain predictable from an old full state; finite-history common sector is explicit
2026-12-30. Original fixed physical drive and zero field, continuous actual stationary M1, no new data. Follow-up to 3dba2050bdefe4b60888e02441e26204eda37d98 and real round5 H_m criterion. Two results remove ambiguity about the common-history sector on a finite window and give an actual old-state innovation bound for the target filtered source. Neither assumes invariant Gaussian modes, uniform global spectral gap, or temporal mixing.

## 1. Finite-window intersection of all complementary histories
Fix finite R, T>0, full original prehistory F_{-T} known; this is mathematical information, not a real camera observation. For each disjoint contracted nonzero shell P_j set
 L_j^T=F_{-T} ∨ σ{(I−P_j)ψ_s : −T≤s≤0},
 L_low^T=F_{-T} ∨ σ{(I−Σ_j P_j)ψ_s : −T≤s≤0}.
**Intersection of the (completed) measurable subspaces of L_j^T equals that of L_low^T.** Conditional on the full old state/prehistory, the full finite path law of actual Galerkin M1 is equivalent to the product Wiener law (independent real Fourier noise coordinates with the original variance and initial state). Justification: both nondegenerate finite-dimensional actual SDE with smooth polynomial drift and comparison Brownian are nonexplosive; stop at balls, truncate drift, localized finite-time Girsanov densities are strictly positive both directions; exhaust paths by their bounded supremum on the finite window. No global Novikov assertion on untruncated drift is needed. Thus null sets and completed measurable subspaces are the same for the two laws for almost every initial state. Under conditional product Wiener measure, projections that omit disjoint independent path coordinates commute and their product is conditional expectation onto the common unremoved path and F_{-T}. An element in every complementary subspace is fixed by their product, hence in the stated common subspace. The converse inclusion is immediate. Transfer measurability back using mutual absolute continuity. This argument is for finite T; it neither gives a uniform density ratio nor asserts that infinite-past tails are trivial after conditioning.

Each L_j^T is larger than the previous actual full complement history L_j(0); adding full prehistory may only decrease conditional variance. Therefore the already proved actual summed filtered bound remains
 Σ_j E Var(U | L_j^T)≤C/V, U=∫₀∞e^-u δH_m(−u)du.
So the kernel of the enlarged finite-window conditional-resampling generator is now explicitly L_low^T (rather than an unspecified intersection). Its gap on the complement is not proved. Old full state and unremoved low histories may still contain amplified source information.

## 2. True gradient-energy estimate for finite forward time, no mixing
Let H=H_m−EH_m, original generator L, P_t its forward semigroup in s=9t_phys, D₀=1/V. Actual global bandlimited Jacobian one-sided bound ⟨v,b'v⟩≤C₀||v||² was established in the upstream B02 path proof for bounded mass. Take C₀≥1 if necessary. Synchronous variational propagation gives ||J_t||_op≤e^(C₀t). For the source, actual E||∇H||²≤C was proved in previous normal-form/shell ledger using the uniform real radial fourth moment. The standard differentiation of the true forward solution, tangent variation and conditional Jensen give
 E||∇P_t H||² ≤ e^(2C₀t) E P_t||∇H||² = C e^(2C₀t).
For polynomial H, use localization/cutoffs and actual moment envelopes to justify differentiation and the identity. All norms are taken in the true stationary law; no Gaussian estimate. Dissipative semigroup energy identity holds even though L is nonreversible:
 d/dt ||P_t H||²=−2D₀ E||∇P_t H||².
Consequently
 **E Var(H(X_t)|X₀)=||H||²−||P_t H||²≤C V⁻¹ e^(2C₀t).**
This is a uniform actual innovation bound from a full initial state, not a bound on correlation with that state. No new noise is simulated.

## 3. Apply to exactly the hidden-source past filter
Split the target at T:
 U(0)=e^(−T) U(−T)+∫₀ᵀ e^(−u)H(X_{−u})du.
Condition on the full old prehistory F_{−T}. The first term is known exactly and, by actual Markov evolution, conditional means of the second are P_{T−u}H(X_{−T}). Define
 Z_T(x)=∫₀ᵀ e^(−u) P_{T−u}H(x)du .
Using §2 at time T−u and triangle in L² of true stationary path,
 **||U(0)−e^(−T) U(−T)−Z_T(X_{−T})||₂≤C V⁻¹/² e^(C₀ T).**
Indeed ∫₀ᵀ e^-u e^(C₀(T−u))du≤e^(C₀T). The bound is uniform since the gradient energy argument holds at all times with that exponential envelope. This is a direct actual upper on fresh physical noise contributions to the integrated source.

Let (mathcal J=V EU²=V P(H_m)). If the actual source amplifies, J→∞. Set T=ζ log J/(2C₀), fixed 0<ζ<1. Then the error divided by √P is O(J^((ζ−1)/2))→0, and e^(-T)→0. Thus
 **||U(0)−Z_T(X_{−T})||₂/√P(H_m)→0,   ||Z_T||₂²/P(H_m)→1.**
A growing hidden source is almost entirely predictable from a single actual full state separated by a diverging physical time (at least this logarithmic window), without conditioning on a new trajectory or measuring hidden modes in the camera. The already-paid fresh thin-shell posterior innovations are a different, smaller source of variance. Likewise ||H||²≥P(H), and its realized full-state semigroup prediction norm remains close to ||H|| at such T: [||H||²−||P_T H||²]/||H||²≤C J^(ζ−1).

This is **not normalized temporal autocorrelation or a proof of a critical slow mode**: nonreversible deterministic transport can preserve predictability while changing the observable. The independent first-shell physical clock remains required by the gate.

## 4. What to prove next
A valid joint high-mode contraction/signed memory result would suppress the dependence of Z_T on old shell initial states, leaving a small number of slow physical modes. The finite-window common history in §1 is exactly that old full state plus the unremoved paths. It is now unnecessary to hypothesize that the infinite-past intersection equals low history; that is not used. To exclude growth, pay either the true common low-history signed response / predictor variance or the uniform joint conditional resampling gap plus old-state effect. The new result establishes the precise logarithmic memory threshold an amplifying source cannot avoid, but cannot substitute for that upper bound. Gate D OPEN. No physical acquisition or changed protocol.
