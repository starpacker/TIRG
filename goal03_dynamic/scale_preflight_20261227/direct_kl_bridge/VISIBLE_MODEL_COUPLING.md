# Visible-only control for the direct modeled-reverse entropy fee

This is an exact conditional theorem with quantitative requirements on the modeled drift; not a new original-camera KL endpoint. Original Q and modeled Q_* start at the same true μ. Write true reverse b_Q=b_*+2δ, where δ is the score-model error (including chosen clipping). Both are cubic-equivariant for rotationally equivariant cap. For the fixed A camera projection O, symmetry gives ||Oδ||₂²≤||δ||₂²/3; all norm integrals here are under actual stationary Q.

## Coupled visible control
Construct a pair (X,Y) with X the true reverse process under its stationary law, Y0=X0, shared Brownian noise; force OY_t=OX_t, and evolve hidden Y by model drift Π_H b_*(Y). The Y process then has model drift plus only visible adapted control
    u_t=O[b_Q(X_t)−b_*(Y_t)]
       =2Oδ(X_t)+O[b_*(X_t)−b_*(Y_t)].
Its noisy camera observation is exactly the true Q camera (use the same noise). In its own filtration the drift is b_*(Y)+E[u|Y_history], so localized relative entropy versus Q_* is bounded by ∫E|u|²/4. This follows from Gaussian Girsanov with drift adapted to the enlarged filtration or its conditional expectation in Y filtration, using localization, finite energy and nonexplosive reference. Thus direct model error for the OBSERVED law can be paid by visible control only, not all hidden drift components.

Assume uniform hidden one-sided bound and cross Lipschitz bound for the particular b_*:
    <h,Π_H[b_*(x+h)−b_*(x)]>≤L_H||h||²,
    ||O[b_*(x+h)−b_*(x)]||≤L_OH||h||,  Oh=0.
These are **not yet certified** for the complete model. Put k(t)=∫₀ᵗ exp(L_H s)ds. Hidden discrepancy obeys
    ||X_H(t)−Y_H(t)||_{2}≤2||Π_Hδ||₂ k(t)
by deterministic energy and Minkowski. Consequently
    D(Q_C||Q_*C) ≤ T (||Oδ||₂+β||Π_Hδ||₂)²,
    β=L_OH sqrt(T^-1∫₀ᵀ k(t)²dt)≤L_OH e^(max(0,L_H)T) T/√3.
For β≤√2 and equivariance, this is at most
    T||δ||₂² (1/√3+β√(2/3))².
For larger β use (1+β²) times T||δ||²; in any case retain the older full-drift fee as fallback. Visible-only price improves upon global fee when β<(√3−1)/√2≈.517638. With T=.016, many moderate cross bounds would suffice. This applies to the direct KL bridge or the positive trial version with appropriate observed d. No premise that a locally small Jacobian is a global bound.

## Original geometry diagnostic
Frozen physical field states from the archived Gaussian development rows and low-Hodge modeled reverse give local cross operator and hidden symmetric Jacobian eigenvalues below. They motivate the theorem, but not its uniform assumptions. The complete high-degree Hodge term needs either globally Lipschitz clipping with rigorously paid tails, or a true energy-weighted local control; merely capping its values does not imply bounded derivative. A reference-only derivative cutoff must not be mistaken for changing original physical B or Q. The original physical global contraction does not automatically apply to the modeled reverse.

The strict existing model full-drift fee at cap100 remains .180600531 μnat, while visible-only ideal β=0 would reduce the model fee to .060200177 μnat given the same score ball. Still far from sufficient scale resolution, and reference likelihood remains unpriced. See threshold_price.json. No new physical observations.

Independent 2D linear-Gaussian coupling calibration (same initial law, constant discrepancy) checks that the exact noisy-camera relative entropy lies below visible coupling bound. This algebraic test does not prove the required original-model Lipschitz bounds.

The local low-Hodge diagnostic gives hidden symmetric max eigenvalue range [−3.8895,−1.9163] and cross operator [1.8884,5.6148] (median3.4455) across 24 archived Gaussian fields. Not a uniform bound, and omits high third-Hodge correction. Linear Gaussian 2D exercise camera KL6.34665e−6 vs visible control fee6.47670e−6. Results support feasibility of an actual model drift derivative certificate but do not provide it.
