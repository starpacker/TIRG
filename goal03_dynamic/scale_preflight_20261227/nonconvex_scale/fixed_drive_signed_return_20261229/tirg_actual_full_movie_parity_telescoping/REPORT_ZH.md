# Original five-frame fixed-drive movie: exact signed parity telescoping with all terms carrying true stationary parity

This extends the two-power angular signed bridge to **the complete original five-frame camera movie density** (fixed h=.004, actual same detector and fixed physical g, no change of protocol). For one arm σ∈{+,−}, Lσ=Δ−∇H·∇+σF·∇, F=gβ, μ∝e^(−H), actual stationary ρσ. Put ρ_s=(ρ_++ρ_−)/2, d=(ρ_+−ρ_−)/(ρ_++ρ_−), m=log(ρ_s/μ), G=∇m, ℓσ=log(ρσ/μ). Then exactly
  Lσ†−L_−σ=2∇ℓσ·∇,
  ρσ∇ℓσ=ρ_s[(1+σd)G+σ∇d].
Summed true stationary continuity equations give div(ρ_s(G−dF))=0, hence G=Π_grad(dF) in L²(ρ_s) whenever fields in that space; otherwise use the weak gradient equation and localization. Quartic finite-R tails justify polynomial F; check score domain as in actual stationary score notes. Π_grad is the actual weighted orthogonal projection onto closure of gradients, not passive Gibbs.

For fixed detector movie y=(y0,...,y4) write G_i(x)=physical detector likelihood of y_i given x, and M_i multiplication by G_i. To avoid confusion detector G_i differs from stationary score G. Let C_σ(x)=M0 Pσ_h M1 Pσ_h M2 Pσ_h M3 Pσ_h M4 1(x).
The arm forward density fσ(y)=Eρσ Cσ; reverse rσ(y) uses Pσ† in all gaps. Their randomized-drive means f,r average over σ. Exact same physical movie reversal, independent detector frame noise.

## 1. Entire four-gap telescoping
Write
  rσ−f_−σ = 2σ Eρ_s[d C_−σ] + Eρσ[(M0 Pσ† M1 ... Pσ† M4 − M0 P_−σ M1 ... P_−σ M4)1].
In the second term telescope the four factors, reversing all gaps before j and using opposite-sign forward factors after j. Duhamel on the actual generators:
  Pσ†_h−P_−σ_h = 2∫₀ʰ Pσ†_{h−t} (∇ℓσ·∇) P_−σ_t dt.
Define L_j = M_j Pσ_h M_{j−1} ... Pσ_h M0 1 (j=0 gives G0) by adjointing the reverse prefix in ρσ, and R_{j+1}=M_{j+1} P_−σ_h M_{j+2}...M4 1. Let A_{σjt}=Pσ_{h−t} L_j, B_{σjt}=P_−σ_t R_{j+1}. All are true reached messages, on the actual stationary state; none is assumed to depend only on observed coordinates. Then
  rσ−f_−σ = 2σ E_s[d C_−σ] +2Σ_{j=0}³∫ E_s[((1+σd)G+σ∇d)·A_{σjt}∇B_{σjt}]dt.
This is exact all four gaps, not a single-edge or weak-drive extrapolation.

## 2. Combine before taking norms
Average signs and weighted IBP / Hodge projection gives
  **r(y)−f(y) = E_s[d Ψ_y],**
  Ψ_y = Σσ σ C_−σ
       +Σ_{σ,j}∫₀ʰ [F·Π_grad((1+σd) A_{σjt}∇B_{σjt})
                      −σ div_{ρ_s}(A_{σjt}∇B_{σjt})]dt.
Neither 1/(1+σd) nor global uncontrolled likelihood ratio enters this expression. It is a weak identity for fixed finite R, or regularized smooth detector test under standard score/gradient integrability. The first sum is the true stationary density mismatch; omitting it does not reproduce the physical movie. The Hodge term retains actual d and all outside-coordinate feedback. Products of detector likelihoods are harmless bounded smooth functions at fixed movie y, but the intensity-tail bounds needed uniformly in y,R remain nontrivial. If desired apply first to bounded cylinder test integrals, and only then take actual likelihood weak density. Do not substitute independent forward/reverse residuals.

## 3. Connect to directional score and K_t without claiming a gate
For an observation statistic O(y), integrate Ψ_y against O, and E[ε O] for equal playback signs is (1/2)∫ O(y)(f−r)dy = −(1/2) E_s[d ∫O(y)Ψ_y dy]. This couples the same true stationary parity d to complete reached differential, including four internal propagations and total endpoint term. In the earlier conditional-Gaussian reveal identity ∫ E[D_t^O·K_t]dt=E[ε O] on common legs, this is another exact representation for the *whole* signed K_t integral, not only bare b+c source.

However ||d||_{L²(ρ_s)} is hidden-state parity, not measured B-camera drive information p. To prove Jp dominance still need a directional contraction from this joint full-movie parity differential to the **actual** p_B J_B scaling (plus other terms for camera A), with uniform physical critical tail control. The fact that every term has a factor d does not prove the desired projected p_B. The new rotational Ward can be used inside ∇B and divergence to isolate graph anisotropy; it is not automatically a complete bound for Gaussian likelihoods (their angular derivatives are nonzero and explicitly must be included). This theorem preserves both actual arms and all detector frames. No new acquisition, Gate D unchanged.
