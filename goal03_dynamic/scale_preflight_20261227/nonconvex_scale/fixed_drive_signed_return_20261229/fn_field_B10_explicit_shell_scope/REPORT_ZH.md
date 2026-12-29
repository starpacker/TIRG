# D-B10: explicit actual sharp outer-shell contraction scope, retaining quartic dissipation

**VERIFIED conditional width:** δ0=1/25000=.00004, all R≥1, original physical u_R=R/3, g_R=±.02√(3/R), K=9|k|² and r_R/R²≥−1. Global pointwise same-low high contraction ≥.05 R² while retaining 1% of the actual quartic Jacobian dissipation. Without reserve, margin≥.13017 R² (> .1). This is a conservative explicit uniform modulus, not a practically wide shell at small R. **BLOCKED independently calibrated original critical mass envelope and width-1 application for listed small radii.** No physical integration or Git write.

## 1. Recover and replay the exact archived scalar certificate

Read recovered collaborator `recovery_archives/collab_signed/TIRG_Phase03_signed/shell/theorem.md` (SHA cc4a1f3ca92f8c9319c4bf579a776796c1281077c0e8b57b51f54904b1fb069a) and `shell/certificate.py` (SHA e7203af7eaa247348e0abd06d6792dc0995e43e4a71f385e5bee3f1ca903e85c). Replayed the latter exactly; all rational scalar bounds pass, cap 3.66. The only unquantified width term is the zero-set log remainder ∥η(∆v+v)∥₂ and elementary O(δ) terms. Below makes them explicit, preserving original proof shape and signed constants. No need to infer δ from numerical fit or alter any physical model.

Write D=∂/R, ∆=div D, normalization spatial torus (2π)^−3 dx. Let v real Fourier polynomial supported in (1−δ)R≤|k|≤R, ||v||₂=1, R≥1. Set q=|Dv|, d=∆v+v. Fourier gives ||d||₂≤2δ, ||q||₂≤1 and ||D^α v||₂≤1 for every fixed multiindex. Original η=(log(ℓ/|z|))_+, z=v/q, ℓ=.71. Nontrivial v and its gradient zero sets are null (analytic, shell excludes constants); truncated log handles exceptional values. Need explicit weighted tail ∫ d²1_{η>t}.

## 2. Explicit local constants without unspecified Sobolev embedding

Divide torus into N³ equal cubes, N=ceil(2π R). Scale each by R to side length L=2πR/N∈[6/7,1] (using π>3). For scalar smooth w on interval length L:
    sup|w|² ≤ (2/L)∫|w|² + 2L∫|w'|² ≤3∫(|w|²+|w'|²).
Proof pick point of value bounded by sqrt(mean square), then fundamental theorem and Cauchy. Iterating each coordinate gives
    sup_cube |w|² ≤27 Σ_{S⊂{1,2,3}}∫_cube |∂_S w|²
in scaled cube, using sup(sum)≤sum sup and exchanging upper bounds with integrals. Let M_j=max over |α|≤3 sup_cube |D^α v|. There are 20 α and 8 S. Summing cubes with normalized physical volume weight (scaled L³≤1), exact Fourier derivative norms imply
    Σ_j vol_norm(cube_j) M_j² ≤27*20*8=4320.
No hidden overlap or enlargement constant. On each scaled cube f=v/M_j (if M_j=0 all contributions zero), |f| and all derivatives order≤3 ≤1, q≤√3 M_j. Thus η>t implies |f|< .71√3 exp(−t)<2 exp(−t).

## 3. Explicit derivative sublevel tail

For a one-dimensional restriction f on an interval length L≤1, all first three derivatives ≤1. Partition into ≤3/s intervals of length≤s/2, 0<s<1. For i=1 or2, if |f^(i)|≤s throughout interval, contribution to integral ≤s² length. Otherwise continuity and derivative Lipschitz ≤1 imply |f^(i)|≥s/2 with fixed sign everywhere in that interval.

- i=1: monotone, measure |f|≤ε at most 4ε/s.
- i=2: f' monotone, split |f'|≤sqrt(ε s) (length ≤4sqrt(ε/s)) and at most two monotone branches outside (each low-f length ≤2sqrt(ε/s)); total ≤8sqrt(ε/s).

Since |f^(i)|≤1, these lengths bound corresponding squared-derivative integrals. Choose s=ε^(1/4) for i1, ε^(1/7) for i2. Uniform one-dimensional estimates:
    ∫_{|f|≤ε}|f'|²≤13 ε^(1/2),
    ∫_{|f|≤ε}|f''|²≤25 ε^(2/7).
Integrate transverse directions (L²≤1), divide by scaled cube volume L³>1/2. For 0<ε≤1/2 both normalized derivative averages ≤50 ε^(2/7). Taking ε=2e^-t for t≥2, these are ≤100e^(−2t/7); for t≤2 trivial average≤1 also bounded by same. For f² the same tail follows directly from |f|≤2e^-t on eta>t and |f|≤1. As (∆v+v)²≤2[(∆v)²+v²], (∆v)²≤3Σ_i |D_i²v|², and sum local M_j² weighted≤4320, we obtain a full uniform explicit bound
    **∫ d² 1_{η>t} ≤ 20*100*4320 exp(−2t/7)=8,640,000 exp(−2t/7).**
This also justifies log²/log⁴ weighted limits for first/second derivatives and v in original integration by parts (finite integrated exponential tail).

Split η at T=160. On low η, ||η d||₂≤2 T δ; on high η, tail integration gives
    ∫ η² d² 1_{η>T} ≤8,640,000 exp(−2T/7)(T²+7T+49/2).
Since 2T/7>45 and e>27/10 (positive Taylor), exact rational upper
    8,640,000 (160²+7*160+49/2)(10/27)^45 < (1/5000)².
Thus
    **||η d||₂ ≤ 320 δ + .0002.**
No asymptotic unspecified constant in this crucial remainder. (A coarse sqrtδ alternative is possible, but cutoff tail gives much larger explicit δ.)

## 4. Exact shell multiplier remainder and rational width certificate

Use original shell theorem notation B=η−c, c=.76, Γ(z)=∫₀^z(B²−c²), G=Γ−zΓ', I=∫ψ(v∆v+q²), F=ψ v, e=N−∆v/3, ι=−z B'∈{0,1}. Original two divergence identities exactly:
    I=∫B DF·Dv + ∫F[q C+ι e+(1+B+ι/3)d],
    ∫q² B²=c²∫q²+∫q² z(Γ+G/3)−∫ q G e−∫q(Γ+G/3)d.
Checked signs by expanding div(F B Dv) and div(q Γ Dv); truncated log then justified by explicit tail. Fourier ||DF||≤2||F||, ||e||²≤4/9. Original fixed parameters a=.92,b=.375,λ=.81,m=.22; Young 2x≤1/a+a x², y≤1/(4b)+b y². Archived scalar certificate (5) bounds the signed C/G combination by cap3.66. Keep Q=∫q²≤1: after integration scalar cap contribution is
    3.66 Q +(1−Q)[1/a+1/(4b)+4λ/9+m] ≤3.66,
because bracket<3.66 (exact rational check). Thus the common q² deviation introduces no positive error. For Γ,G use crude |Γ|≤2, |G|≤2 from explicit z=.71e^-t formula, t≥0, t²e^-t≤4/e²<1, (t+1)e^-t≤1, t e^-t≤1; signed outer branch constant within same caps. Then |Γ+G/3|≤8/3. The two remaining corrections beyond 3.66 are
    a |∫q(Γ+G/3)d| ≤(16a/3)δ,
    ||(1+B+ι/3)d||₂≤2δ+||η d||₂ (since 0<1-c+ι/3<1).
16a/3+2<7. Therefore the actual full uniform multiplier bound is
    **|I|≤[3.66+327δ+.0002] ||F||₂ ||v||₂**.
With δ≤1/25000, explicit upper cap=3.67328=11479/3125. No hidden big-O term remains.

Original engineering Jacobian with physical ψ=φ/√R, g̃=±.02√3, ũ=1/3:
    R^-2 <v, Db_R(φ) v>
      = −9||Dv||²−r̃||v||²−(ũ/2)||ψv||² +18 g̃∫v Dψ·Dv.
Projection disappears when pairing with v; ψv NOT projected to original ball. Integrate by parts to relate last integral to −I. Spend only 99% of quartic via Young, losing at most
    18² g̃²/(2ũ)*(3.67328)²/.99 = .5832*(3.67328)²/.99
and retain .01 ũ/2 times ||ψv||². At r̃≥−1, kinetic≥9(1−δ)²:
    margin≥9(1−1/25000)²−1−.5832*(3.67328)²/.99
          =8711424187/171875000000=.05068464981527273>.05.
Exact fraction guards in check.py. Hence same-low high direction even for arbitrary full fields contracts globally:
    <v,Db_R(φ)v> ≤−.05 R²||v||²−(.01u_R/2)∫φ²v².
Integrating Jacobian on same-L segment gives the actual finite difference contraction and extra quartic term used in fn_field_actual_filter_retained_quartic; no clamped Gibbs. Both physical signs. Without retained quartic, margin=.13017060346112>.1. Valid all R≥1 (nonempty shell assumed when discussing nonzero v).

## 5. Exact scope audit of analytic splits and original mass

The recovered original critical proof explicitly requires r_R/R²≥−1, not an independently established mass law. Original H0 R3 r=u=1 is verified (separate original full-field weighted Bernstein contraction Db_sym≤−I also known from fn_history_original_typical/ORIGINAL_R3_ORDINARY_RESPONSE_GRAM_ZH.md). R4–6 and R7–8 p_B-static tail results do not establish their bare physical mass. Main/root confirms original critical family not independently calibrated; no transfer from independent conjugate-field branch. First scale missing original mass verification R4.

Exact integer enumeration of original hard sphere (real mode count equals symmetric complex lattice cardinality) from check.py:

|R|full modes|certified δ0 shell = exact outer eigenshell|width-one modes|original mass prerequisite|
|--:|--:|--:|--:|--|
|3|123|30|96|r=1 verified|
|4|257|6|164|unverified|
|5|515|30|264|unverified|
|6|925|30|440|unverified|
|7|1419|54|524|unverified|
|8|2109|6|744|unverified|

All listed width-one masks fail this conservative width criterion, including R3 (though separately known full R3 contraction covers that specific box). For exact outer eigenshell, δ=0 always and original shell bound applies conditional on mass. Fixed radial width w>0 entirely covered for R≥25000w. This is sufficient, not a claim actual contraction fails below that level. For mathematical rectangular low masks from tirg_actual_safe_box_active_low_moments, kinetic positivity 9a²+r̃≥c is NOT sufficient for this active shell theorem. The complement must be subset of (1−1/25000)R≤|k|≤R or independently certified; any broader interior safe block remains open. No use of independent-static H/r calibration or physical confirmation.

**Bounty verdict:** exact uniform explicit width and conditional quartic retention VERIFIED; practical width-one contraction beyond separately known R3 and independent critical mass condition BLOCKED. This is a real sharp-cutoff scope certificate, not Gate D proof.
