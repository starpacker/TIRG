# Actual nested boundary conditional mean covariance: localization and its distinct high-transfer debt

Scope: actual original passive Gibbs, physical variables `ψ=X/√R`, V=R³, ũ=1/3, high region safe a_H≥c>0. No active conditional Gibbs assumption or physical experiment. This addresses the *second* term in total covariance, not the already-priced centered boundary term.

## 1. Nested actual mean and deterministic minimizer

Fix the original complement of a broad safe region H. Split H=B⊔I, B the outer buffer of width W=R^ε, I the remaining safe region. O is a fixed-width outer strip inside B. Condition additionally on I. Write m_B=E_B ψ_B and y_*=argmin_B U_phys. The root mean-Hessian proof gives pointwise
```
||m_B−y_*||₂ ≤ C n_B (1+||E_B ψ||₂), n_B=N_B/V=O(W/R).
```
All norm estimates below can first be read conditional on original complement and then averaged over its true marginal; use global actual radial second moment. After engineering conversion and projection to O, the centered difference d=√R P_O(m_B−y_*) has E||d||²≤C W²/R. True broad conditional BL implies Tr Cov_H X_O≤C |O|/R²=O(1); thus also E Tr Cov_I E_B X_O≤O(1) by total variance. For any bounded matrix T on O, the difference between the two nested covariance traces (actual mean and conditional minimizer) averaged over original complement obeys
```
| E Tr T [Cov_I(E_B X_O)−Cov_I(√R P_O y_*)] |
 ≤ C ||T||op (W/√R + W²/R).
```
This follows by expanding the centered cross terms and Cauchy in the actual joint measure. In particular ε<1/2 suffices. For a signed low weight Q, the same formula holds in the positive measure |Q|dμ with the explicit factors E|Q| and E|Q|(1+||E_B ψ||²); broad conditional BL bound is deterministic at fixed original complement. If Q is not measurable in that complement this argument does not apply.

The marginal law on I of the actual high conditional Gibbs is still strongly convex in the physical stiffness by Prékopa (subtract c||I||²/2 before integrating B); BL hence yields
```
E Tr Cov_I(√R P_O y_*) ≤ (c R²)^−1 E ||P_O D_I y_*||HS².
```
The exact derivative is −A^-1 C, A=H_BB(ψ_*), C=H_BI(ψ_*); diagonal kinetic term has no cross-block element. No approximation of true high law is used in this BL step.

## 2. Finite-transfer component: actual buffer localization

Set f=ψ_*²≥0, α=ũ/2, replace f by its positive Fejér polynomial f_K (support |ℓ|∞≤K), only for evaluating the derivative. Let A_K=a_B+αP_B M_fK P_B, C_K=αP_B M_fK P_I. Both A and A_K≥c. On event ||f||₂≤L, A_K≤M_K I with M_K≤C(1+K^{3/2}L) by Bernstein. C_K has operator norm ≤M_K and its B output lies within √3 K of the inner boundary. Consequently
```
P_O (I−A_K/M_K)^j C_K=0 whenever (j+1)√3 K < W−w_O.
```
The finite-range multiplication and diagonal a_B prove this exactly in Fourier index, irrespective of the random f_K values (no translation invariant operator assumption). With n=floor((W−w_O)/(√3 K))−2≥0, geometric resolvent expansion gives
```
||P_O A_K^-1 C_K||HS ≤ √|O| (M_K/c)(1−c/M_K)^(n+1).
```
Hence the R^-2 normalized squared derivative is exponentially small in W/[K(1+K^{3/2}L)] for fixed K,L, or a positive-power growing W,K,L satisfying ε>5k/2+ℓ if K=R^k,L=R^ℓ. This is suppression of the *finite-transfer comparator*, not yet of the actual derivative. For bad-event control one can use full actual broad BL on original mean covariance, but should not truncate derivative estimates by an event depending on I and then apply BL as if constant. In particular clipping inverse/coefficient approximations for derivative integral requires separate derivative or global bound, not just an event probability. The displayed localization remains a pointwise statement.

## 3. Exact off-comparator identity and the unpriced high transfer

Writing δf=f−f_K, W_*=A^-1 C, W_K=A_K^-1 C_K, the exact identity
```
P_O W_* = P_O W_K + α P_O A_K^-1 P_B M_δf (P_I−P_B W_*).
```
The correction contains both high-transfer cross-block injection and high-transfer inverse feedback; they share the same actual δf and W_* (sign retained). It does not reduce to a commutator. Sufficient for a relative covariance bound is a genuine actual norm estimate of this joint term, e.g.
```
R^-2 E |Q| ||P_O A_K^-1 P_B M_δf (P_I−P_B W_*)||HS² = o(E|Q|),
```
or the corresponding signed contraction in the original source ledger. Ordinary triangle bounds lose cancellation but display exact source.

Unlike B×B fixed-width masked overlap, O×I high shifts into a broad interior do NOT have general 1/|ℓ| attenuation: a shift ℓ≈R e₁ takes a positive fraction of the outer sphere into a safe interior annulus for appropriate fixed-angle caps. For instance let safe interior contain radii [.6R,.9R], take |ℓ|≈R; for x/|x| near a direction with e₁·ω≈.7, |x−ℓ|≈√.6 R lies in that annulus. On open cap angular region this holds for all fixed-width outer x at large R. The routed shell weak measure then gives Θ(R²) such pairs. Thus
```
R^-2 ||P_O M_δf P_I||HS²
 = R^-2 Σ_ℓ |δf_ℓ|² # (O∩(I+ℓ))
```
is not deterministically small from a uniform L² bound on f. A nonnegative polynomial f=1+cos(ℓ x) has bounded L² yet this quantity bounded below along such rows. Such f is even the square of a bandlimited real plane wave (up to normalization) if ℓ is twice an integer mode. This is an algebraic obstruction to a uniform projection-only estimate, not a counterexample under the actual Gibbs law. Actual f=ψ_*² need not have such high amplitudes, but exclusion must come from its actual weighted high-transfer moments or a signed feedback identity.

The previous narrow B×B Fejér trace argument cannot be pasted onto the broad C_BI. Even on B×B with W growing, overlap bound costs W² and therefore must be paid before taking K large. The outer localization above avoids fake independent-mask cancellation but does not prove the remaining high transfer small. No fixed-gap or critical Jp conclusion.
