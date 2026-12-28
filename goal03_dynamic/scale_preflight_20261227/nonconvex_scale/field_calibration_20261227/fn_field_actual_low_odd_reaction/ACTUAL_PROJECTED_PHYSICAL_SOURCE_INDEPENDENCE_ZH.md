# True finite-u stationary physical forcing after high conditional projection: strict functional independence

Original true passive quartic Gibbs finite Galerkin μ, u>0, D>0, K=−Δ_space (engineering K_k=9|k|²), r arbitrary finite, original H=0 or fixed uniform H. Choose safe high Hset with K_H+r>0; low L is retained complement, contains zero and at least one nonzero fixed k such that 2k retained and all retained harmonics of ±k up to degree3 are in L (or outside original cutoff). For final cubic distinction choose K_k≠2r; if needed another fixed low k. This holds e.g. appropriate safe outer shell decomposition with sufficiently large original cutoff; for arbitrary L not meeting support no claim. No physics acquisition. Actual conditional **stationary source** theorem only, not full dynamic projected response/Jp.

## 1. Physical source span and target

Raw actual source vector fields:
 V_J=−2P(φ Kφ), V_λ=−P|∇φ|²+2P(φ Kφ),
 B_C=Pφ² (local cubic gradient), B_r=−φ (mass), B_H=e0 (uniform field).
Optionally B_a=−Kφ (kinetic coefficient gradient).
For any linear combination B, true weak stationary score s_B solves
 L s_B=div_μ B = div B−D^-1 B·G,
 G=Kφ+rφ+(u/6)Pφ³−H e0.
Score convention matches root. This is known polynomial (degrees ≤5) even if actual score itself unknown. Let P_L denote true passive conditional expectation over high Hset. Want actual conditional function
 F_B(x)=P_L(div_μ B)(x).
Projection integrates genuine high interaction law; no Gaussian approximation. Show linear independence of F for five physical source directions (six optionally), hence no arbitrary scalar calibration of listed directions can remove raw low stationary forcing as function.

## 2. Conditional large-ray expansion exact with true Gibbs

Choose low x=t x0 with t→∞, x0 either constant c0>0 or positive c0+a cos(k·r), 0<|a|<c0. Support assumptions imply P_H x0³=0. Quadratic low-high orthogonal, field zero high. True conditional y minimizer 0 (gradient0 and safe strict convexity). Let z=t y and τ=t^-2. Conditional energy minus x-only constant exactly
 U(tx0+z/t)−U(tx0)
 = (u/4)∫ x0² z²
 +τ[½〈z,(K_H+r)z〉+(u/6)∫ x0 z³]
 +τ²(u/24)∫ z⁴.
No omitted projector terms because local potential integral on retained fields. Uniform coercive lower for τ≥0 near0 follows
 6x²y²+4xy³+y⁴ = y²[(y+2x)²+2x²] ≥2x²y²
and safe quadratic. Hence density in z dominated by fixed exp(−c||z||²) at fixed finite R, with Z bounded below via compact ball. Differentiation in τ near0 one-sided dominated by fixed polynomial moments. At τ=0 centered Gaussian in z (the limiting conditional saddle, not replacement actual μ); E z=O(τ) by bounded derivative, all fixed moments uniformly bounded. Therefore
 **Eν_t y=O(t^-3), Eν_t||y||^p=O_p(t^-p)**.
For any homogeneous polynomial P_d degree d in full X, expand at tx0:
 P_d(tx0+y)=t^d P_d(x0)+linear_y t^{d−1}+quadratic_y t^{d−2}+...;
 conditional expectation difference O(t^{d−4}) (linear mean t^-3, quadratic moment t^-2, higher smaller). For d=1 only linear estimate; d=0 exact. Thus for actual source polynomial degree≤5, evaluated P_L divμ B at ray has same leading t^5,t^4,t^3 coefficients as bare polynomial on x0, remainder O(t²) or smaller (degree2 physical H etc; high fluctuation from degree5 only O(t)). Constants finite-R, not R-uniform.

## 3. Exact noncancellation under gradient calibration

Suppose F_B vanishes identically for
 B=a_J V_J+a_λ V_λ+a_C B_C+a_r B_r+a_H B_H [ + a_a B_a optional ].
On constant ray x0=c0, J,λ and B_a vanish. Leading degree5 from a_C B_C·P x0³ proportional a_C c0⁵, so a_C=0. Next degree4 only mass B_r·quartic force, nonzero if a_r, thus a_r=0. Next degree3 only uniform field B_H·quartic force, nonzero if a_H, hence a_H=0. High conditional fluctuation terms cannot cancel these powers by §2; ordinary divergence terms lower order. This also shows local cubic/field redundancy of observable coordinate shift does **not** mean stationary forcing functions identical.

On nonconstant positive cosine ray, products VJ,Vλ support ≤2k retained, so their pairing with P x0³ equals full space integrals (3k may be outside original). Let I3=∫ x0³|∇x0|²>0. Periodic spatial IBP:
 〈V_J,x0³〉=−2∫x0⁴ K x0=−8 I3,
 〈V_λ,x0³〉=−I3+2∫x0⁴ K x0=7 I3.
Thus degree5 forces **−8 a_J+7 a_λ=0**. If include kinetic gradient B_a, its degree4 pairing −∫ Kx0 x0³=−3∫x0²|∇x0|² nonzero, so a_a=0 after above quintic constraint.

Remaining V combination a_J(V_J+(8/7)V_λ)=a_J[(2/7)x0 Kx0−(8/7)|∇x0|²]. Let I1=∫x0|∇x0|²>0. Single cosine gives ∫|∇x0|²Kx0=0, ∫x0 (Kx0)²=K_k I1, and ∫x0²Kx0=2I1. Thus cubic pairing
 〈V_J+(8/7)V_λ,(K+r)x0〉=(2/7)(K_k−2r) I1.
This is nonzero by chosen k. High fluctuation remainder O(t) from quintic cannot cancel t³. Therefore a_J=0, a_λ=0. All coefficients zero. Signs of divμ B just overall −D^-1 potential pairing, irrelevant for independence.

This proves genuine actual F_J cannot be represented by field/mass/local cubic/bare λ projected stationary functions. Optional kinetic gradient also independent. Does not exclude arbitrary physical p beyond this specific span; independent renormalized composite response may have more structure. Nor prove dynamic source after full odd Schur elimination cannot cancel.

## 4. Analytic support and finite-R quantitative form (not uniform)

For each finite R, conditional partition numerator/denominator of projected polynomial source real analytic in low x: complex neighborhood of real x, highest quartic in y same coercive positive real part, lower complex terms at most cubic uniformly on compact parameter set, dominated by exp(−c||y||⁴+C) times all polynomials. Differentiate/holomorphic dominated integration; real denominator strictly positive. Hence F_B real analytic on connected low coordinate space. Nonzero function by ray proof has zero set Lebesgue measure0 (standard real analytic identity/zero-set property); μ_L has positive smooth density. Thus nonzero not confined to far-tail points, cannot vanish identically on any open actual typical low region. **No bound on magnitude or sign in typical region**, ray proof only qualitative analyticity consequence.

All F_B in L²(μ_L) by Jensen and true finite-R quartic tails. Therefore true finite-R Gram G_{ij}=Eμ_L[F_i F_j] for listed physical source span is SPD. Best scalar calibration residual ||F_J−Σα_i F_i||₂ is strictly >0 (Schur complement) at each eligible finite R. No uniform lower eigenvalue or ratio to physical p as R→∞, and the actual dynamic effective Schur source could cancel even though projected stationary functions independent. This does not contradict observable coordinate-shift Ward, which is an exact camera law identity with dynamic/readout terms, not equality of full projected stationary polynomial forcing.

This is a concrete true interacting low odd reaction obstruction beyond reference Gaussian. It does not prove a1, fixed h signed movie coefficient, global J² vs Jp dominance, or Gate D. No physical integration.

## 5. Actual conditional low gradient finite-R Dirichlet lower

All source functions F_i=P_L(divμ V_i) are centered (true weighted divergence integration) and have actual L² low derivatives: conditional derivative ∇_L F_i = Eν∇_L polynomial + Covν(polynomial,s_cond), where s_cond=−D^-1(G_L−Eν G_L). Each polynomial power has finite moment by true quartic confinement; joint conditional Cauchy/Jensen gives L² derivatives. Thus G0=(E F_i F_j) SPD by independence, G1=(E∇F_i·∇F_j) SPD as well (a zero-gradient combination constant a.e.; centered means zero, impossible nontrivial).

For residual coefficients a with a_J=1, e actual linear score combo, F_res=P Le=Σ a_i F_i. Test low q=Σ c_i F_i:
 a^T G0 c=〈Le,q〉=−D E_{μ_L}〈P∇_L e,∇q〉.
Optimize c in positive G1 metric, obtaining precise finite-R lower
 **D²||P∇_L e||² ≥ a^T G0 G1^-1 G0 a.**
In particular q=F_res gives D||P∇_L e||≥||F_res||²/||∇F_res||. The matrix G0 G1^-1 G0 is SPD, so minimize over all constant scalar calibration coefficients a_J=1 yields strictly positive finite-R lower (Schur complement) without selecting coefficients by arrow. This is stronger than whole ∇e lower, specifically true conditional LOW gradient cannot vanish identically. No numerical lower or uniform critical ratio asserted; G matrices can vary with R, and actual dynamic Schur source or movie pairings may still cancel. Independent physical p outside this specific source span not covered.
