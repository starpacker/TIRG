# Weak gu 真 physical gradient score：sharp shell inclusion-exclusion 与 irreducible low-charge residual

Addendum to ACTUAL_WEAK_GU_HIGH_VERTEX_SCORE_ZH.md. Original physical quadratic active vertex, true positive-mass Gaussian reference at u=0, exact first quartic derivative of weak active score. No physical integration, no actual u=1/fixed h movie inference.

## 1. Exact paired residual, positive and summable

For low external charge a, k=p+a, q_j=K_j+m, m>0 fixed, K=9|k|², Q=q_a+q_p+q_k. Current quadratic coefficient c_k=\bar K−K_k from actual Gaussian physical Hodge projection. Define f_a(p)=q_p^-1 c_{p+a}(p,a). Pair p↔−p−a (k exchange), for any symmetric allowed domain:
 P_a(p)=f_a(p)+f_a(−k)
 = (q_a/Q)[(K_a−K_k)/q_p+(K_a−K_p)/q_k].
Previously high pair sign strict negative when both Kp,Kk>Ka. New exact algebra subtracts local mass-like q denominator principal:
 **P_a(p)+(q_a/2)(1/q_p+1/q_k)
 = q_a [3q_a(q_p+q_k)−(q_p−q_k)^2]/[2 Q q_p q_k].**
Proof replace K_a−K_k=q_a−q_k; sum combined numerator q_a[(q_p−q_k+3q_a)/q_p+(q_k−q_p+3q_a)/q_k]/(2Q). Note
 (q_p−q_k)^2=(K_p−K_k)^2≤K_a[2(K_p+K_k)−K_a]≤2K_a(q_p+q_k)
 by vector Cauchy p+k and k−p=a. Thus residual strictly positive for m>0. For fixed a,m,p→∞ residual O_a(|p|^-4), absolutely summable in 3D. Define
 T_a(m)= (q_a/4) Σ_{p∈Z³} [3q_a(q_p+q_k)−(q_p−q_k)^2]/[Q q_p q_k] >0.
This is exact infinite lattice bulk residual (no physical acquisition); q denominators include p=0 without singularity.

## 2. High annular strip accounting

H={βR≤|p|≤R}, fixed β∈(0,1), a fixed nonzero integer. In high annulus, paired high residual O_a(R^-4) pointwise; total O(R^-1). Reference S_H^q=Σ_H 1/q_p. Both-high domain D_HH={p∈H,p+a∈H}. Thus
 F_HH(a)=−(q_a/2)Σ_{D_HH}1/q_p+O(R^-1).
D_HH excludes outer lost strip and inner lost strip. Prior exact lattice-string count (tirg_outer_trace_surface) yields lost number π|a|s²+O_a(s) for ball radius s at either boundary, by primitive translation chains; open/closed endpoints change only the same error estimate. Each high boundary weight near radius s=R or βR equals (9s²+m)^-1+O(R^-3), so weighted loss π|a|/9+O(R^-1) for fixed m at both radii. Hence
 **F_HH(a)=−q_a S_H^q/2+q_a π|a|/9+O(R^-1).**

At-least-one domain D_union={p,p+a retained in original sphere; p∈H or p+a∈H}. Add both inner crossing directions, weighted pair P_a leading −q_a/2(1/q_p+1/q_k) ≈−q_a/(9β²R²), count high→inner low π|a|β²R²+O(R). Hence
 cross pair sum=−q_a π|a|/9+O(R^-1),
 **F_union(a)=−q_a S_H^q/2+O(R^-1).**
Equivalently weighted outer loss minus inner addition cancel at order1 because 3D surface R² times inverse kinetic R^-2 constant. This is the correct symmetric inclusion-exclusion for fixed m. Does not hold in same form for m~R² (boundary weights differ) or arbitrary physical negative mass. No removal of true outer cutoff by merely relabeling artificial inner shells.

If only contracted leg p∈H (k retained) is counted physically, missing partner when k crosses into low. Then F_p-high=F_HH+unpaired inner crossing. Leading f_a(p)=−p·a/|p|²+O(R^-2) there; p·a<0, positive. Exact coefficient via primitive lattice strings: a=d v, v primitive, r=βR. Project onto v⊥ rank2 lattice Λ with covolume1/|v|. On each long string, d outside points p satisfying p+a inside lie at longitudinal −sqrt(r²−|z|²)+O_a(1). Thus
 Σ_inner-cross f_a(p)=(d |a|/r²) Σ_{z∈Λ,|z|≤r}sqrt(r²−|z|²)+O_a(1).
Short strings at edge included in error. Layer-cake:
 Σ sqrt =∫₀^r #Λ disk(sqrt(r²−t²)) dt
 =|v| (2π/3)r³ +O_a(r²)
 using count |v|π s²+O_v(s+1). Therefore
 **F_p-high(a)=−q_a S_H^q/2+(2π/3)|a|² β R+O_a(1).**
This partial asymmetric coefficient contains noncommon momentum term as large as leading local amplitude. It is not interchangeable with at-least-one high pair union; the omitted low contracted counterpart carries canceling term. Physical effective elimination must define which pairing sectors are included; no automatic cancellation just from charge.

## 3. Full original retained sphere: actual surviving outer mismatch and positive bulk

F_R(a)=Σ_{p,p+a∈B_R} f_a(p) with inversion-symmetric complete retained ball. Pair exact from §1:
 F_R(a)=−(q_a/2)Σ_{p,p+a∈B_R}1/q_p + T_a^R,
 T_a^R=(1/2)Σ_{p,p+a∈B_R}[P_a(p)+(q_a/2)(1/q_p+1/q_k)].
T_a^R→T_a with O_a(R^-1) tail since |p|^-4 summable. S_R^q=Σ_{p∈B_R}1/q_p. Outer lost weighted π|a|/9+O(R^-1) as before. Thus **exact full UV expansion**
 F_R(a)=−q_a S_R^q/2 + T_a(m)+π q_a |a|/18 +O_a(R^-1).
This holds without artificial high partition. Summing symmetric at-least-one high and low-low complement transfers the boundary bookkeeping to complement; cannot discard true outer mismatch. Low-low finite part plus its own local/reference terms reproduce full result.

For fixed low neutral ordered triad a+b+c=0, one-cross source coefficient sym=−[F_R(a)+F_R(b)+F_R(c)]/3. Divide by L0 eigenvalue −Q_L, Q_L=q_a+q_b+q_c. Normal-ordered quartic weak active score derivative rank3 coefficient:
 **−S_R^q/6 + [T_a+T_b+T_c]/(3 Q_L) + π[q_a|a|+q_b|b|+q_c|c|]/(54 Q_L) + O(R^-1).**
Local cubic constant −S_R^q/6 is shift/field redundancy sector, NOT identical to physical derivative λ/p eigenoperator (prior tirg_shell_p_operator_audit correct). This formula separates a positive, absolutely convergent bulk momentum residual and an explicit retained sharp UV nonanalytic charge residual. Total beyond local constant positive for every low triad (and T_a>0), though independent mass tadpole/field path or additional dynamic terms may cancel actual observable coefficient. Cannot label entire remainder as local derivative cubic invariant Ksum.

To show residual genuinely not a common constant (nor solely local symmetric quadratic momentum coefficient), vary low triad scaled by integer ℓ after R→∞ (each fixed ℓ valid asymptotic). For A=|a|≫1 fixed relative eventual R, m fixed:
 **T_a/q_a = Θ(A).**
Upper: numerator≤3 q_a(q_p+q_k), hence T_a/q_a≤C q_a Σ 1/(q_p q_k). Split |p|≤A/2, |k|≤A/2, both moderate O(A), and tail |p|>2A; elementary lattice sums give convolution O(1/A). Lower: numerator≥q_a(q_p+q_k), take shell 2A≤|p|≤3A (|k|~A), each term≥c A^-2, number Ω(A³), sum Ω(A). Thus normalized triad bulk residual [Σ T]/Q_L scales Θ(ℓ), as explicit outer term weighted |a| likewise Θ(ℓ). It cannot equal one constant over allowed triads, or a constant plus fixed local Ksum term ∝ℓ² for all ℓ. This is mathematical evidence of genuine momentum-dependent mixing in the Gaussian u tangent, even after local cubic subtraction. It is not a proof finite u=1 critical coefficient or original fixed h movie noncancellation. Actual pure J² propagation, independent physical p calibration, and dynamic cancellation remain.

No new physical integration; Gate D NOT PASS.
