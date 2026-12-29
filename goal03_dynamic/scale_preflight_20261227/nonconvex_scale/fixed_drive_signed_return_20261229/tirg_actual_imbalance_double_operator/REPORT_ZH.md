# Original M1 exact double-operator cancellation: bare observed product cannot return through the joint imbalance block without actual mass mismatch/residual

This follows from actual fixed-drive original b,c,d,k coefficients, not a weak-drive fit. Let D=S_b−S_c, W=S_b+S_c, ZΣ=Z_++Z_−, ZΔ=Z_+−Z_−, R≥4. Choose H disjoint from all four modes, V=u Σ_H S_{physical modes} with convention of earlier common power damping, μ=2r+V. Keep all actual non-common terms in R_D,R_W,R_Σ,R_Δ. In particular these residuals include all remaining quartic low anisotropy, non-H mass, other active triangles, diffusion terms, and the two direct Z± feedback terms proportional to S_k or S_d in R_Σ,R_Δ. They are not assumed negligible. If H is chosen differently, the same identity holds by exact subtraction; use identical μ for each amplitude (3/2 μ for triads).

The exact actual block, collecting only the cited bare pieces:
  L D = −(63+μ)D +27 W +108g ZΣ +R_D,
  L W = 27D−(63+μ)W +252g ZΣ+216g ZΔ+R_W,
  L ZΣ = −(126+3μ/2) ZΣ−54 ZΔ+R_Σ,
  L ZΔ = −54 ZΣ−(126+3μ/2) ZΔ−108g S_b S_c+R_Δ.
Earlier report proved cancellation of naked S_b S_c in actual LZΣ. Here another exact cancellation occurs across the kinetic feedback of the radial W itself.

## 1. Exact physical operator elimination (common μ arbitrary random state function)
Let B=L+63+M_μ, where M_μ means multiplication by actual μ(X), not a constant. Then
  B D=27W+108g ZΣ+R_D,
  B W=27D+252g ZΣ+216g ZΔ+R_W,
  B ZΣ=−(63+μ/2) ZΣ−54 ZΔ+R_Σ.
Apply the SAME operator B to the first equation. No commuting L past μ:
  B² D=27 B W+108g B ZΣ+B R_D.
The Σ and Δ coefficients from radial kinetic feedback and direct triad transfer cancel identically:
  27·252=108·63=6804,
  27·216=108·54=5832.
Thus
  **[(L+63+M_μ)²−729]D = −54g μ ZΣ+108g R_Σ+27 R_W+(L+63+M_μ) R_D.**
Equivalently factor the left as (L+36+M_μ)(L+90+M_μ)D; same operator plus constants commute exactly, no assumption that L and μ commute. On smooth polynomials all compositions pointwise defined. Full principal derivatives of μ are on the left, not silently dropped. The naked direct S_b S_c forcing in ZΔ does not enter the explicit right-hand side at all. Explicit direct active return has reduced to a common mass mismatch times ZΣ and other true residuals. This is a second-order identity on the actual state, not just instantaneous linear rank-one cancellation.

For clarity R_D contains no passive cross-charge terms from the mixed quadratic low/outside potential (prior imbalance report), while R_W contains them and actual radial driving. Applying B to R_D may regenerate cross charges, hence cannot be thrown away. μ can be critical and negative; not legitimate to replace it by positive high mass or approximate μZΣ by a small term without actual critical estimates.

## 2. Exact zero of all bare kinetic transfers into imbalance (scope: explicit bare transfer only)
For the constant bare kinetic subblock μ=0, write
  A_x=[[-63,27],[27,-63]], A_z=[[-126,-54],[-54,-126]],
  C=g[[108,0],[252,216]], source in z is (0,−108g S_b S_c).
Laplace transfer *from a prescribed direct source in the Δ coordinate* into D is
  e_Dᵀ (sI−A_x)^−1 C (sI−A_z)^−1 e_Δ
  = 108g [(s+126),54] [−54,s+126]ᵀ /
      {[(s+63)²−729][(s+126)²−2916]}
  = 0.
This is exact at all h in the bare block, not merely extra short-time power. In particular the two length-three transfer paths have opposite matching coefficients ±629856 g². For constant nonzero μ the numerator becomes 2916g μ; so the surviving transfer comes precisely from the distinct degree-2 versus degree-3 common mass shift. In the real model μ is random, and the operator formula in section 1 (not this transfer function) is the appropriate exact statement. No finite-h full-model cancellation assumed.

## 3. Implication for actual signed F
F_bc=½E[D0 Wh−W0 Dh] with actual original detector power expectation as before. The paired sum/difference bare active loop and radial kinetic feedback have an exact cancellation in the imbalance equation, while passive mixed d/k charge forcing simultaneously cancels directly from R_D. It leaves the actual mass-mismatch term μZΣ, residual actual radial R_W, triad R_Σ, and the derivative of actual directional residual R_D. This is a precise physical target for a signed propagation estimate; the original observed F still contains W and cannot be bounded by asserting autonomous imbalance. Full critical Jp, actual p_B projection and Gate D remain open. No integrations, protocol modification, or confirmation use.
