# R153 — A sign-controlled deep low-block reduction: explicit saturated physical potential after eliminating every high tangent

31 December 2026. Original zero-external-field M1, physical β∈[0,.234], unchanged cutoff and driving. Extends R150–152 by controlling the **sign** of the real high-eliminated form without bounding its signed correlations separately. No integrations or confirmation reads. This gives a precise remaining low-space coercivity problem; it is not a proof of deep criticality or a Gate D PASS.

## 1. Full exact quadratic metric, with free metric parameter

Let G_s=I−sK, s∈(0,.25), where K=−Δ_sp is the original physical Laplacian on |k|≤1. Write

    α_s=(1−4s)/6, ζ_s=s/6, c_s=6a/s,
    d_s=9−6a²/s.

Take s>.0648, so d_s>0 for a=.18√3. For arbitrary actual state X and vector u in the retained sphere,

    −Re <G_s u,J(X)^T u>
     ≥ −β||u||_(G_s)² + d_s <G_s u,K u>
       + α_s||X u||² + ζ_s||u∇X−c_s∇G_s u||².        (1)

This is the general R106 square, with no small β restriction. To verify it directly, <G_s u,X²u>=||Xu||² + s[−||∇(Xu)||²+||u∇X||²], by spatial integration by parts. The product has physical band ≤2, hence ≥(1−4s)||Xu||²+s||u∇X||². The active part is exactly −2a<∇G_s u,u∇X>. Completing the square costs (6a²/s)||∇G_s u||²≤(6a²/s)<G_su,Ku>. Complex vectors are covered by real/imaginary parts. No sharp L^p projection estimate is needed.

Let μ be the true stationary law and A=𝓛+J^T the actual field-dependent gradient generator. In its G_s weighted state Hilbert space, the scalar generator adds the exact nonnegative dissipation D E||∂_X u||_(G_s)² to the right of (1), by invariance. This does not use a deep stationary LSI.

## 2. Exact low–high splitting and an explicit bounded local potential

Choose a physical cutoff k_c∈(0,1): L=|k|<k_c, H=k_c≤|k|≤1. Write u=l+h, with l=P_Lu,h=P_Hu. The two are orthogonal in G_s and in the K and state-gradient energies. Choose a constant b∈(0,d_s) with

    λ_H=(d_s−b) k_c²−β>0.

Split the high K energy: retain (d_s−b)<G_s h,K h> for high mass, use b< G_s h,K h>≥b||∇G_s h||² for the active square. Choose any reserve ρ∈[0,λ_H). Then

    −β||h||_(G_s)² + d_s <G_s h,K h>
      ≥ ρ||h||_(G_s)² + A_0||h||²+b||∇G_s h||²,
    A_0=(1−s)(λ_H−ρ)>0.

Pointwise apply the following exact minimization with p=∇G_s h and y=l+h:

    b|p|²+ζ_s|y∇X−c_s∇G_s l−c_s p|²
       ≥ γ |y∇X−c_s∇G_s l|²,
    γ=b ζ_s/(b+ζ_s c_s²).

This permits any p; restricting to a true gradient can only raise the left side. Next, for any ε_0∈(0,1),

    |y∇X−c_s∇G_s l|²
       ≥ (1−ε_0)|∇X|²|y|²−(1/ε_0−1)c_s² |∇G_s l|².

Take

    d_L=d_s−γ(1/ε_0−1)c_s²>0,
    W(X)=α_s X²+γ(1−ε_0)|∇X|²≥0.

The total local high mass and remaining potential are bounded below by the explicit pointwise minimum over all complex h:

    A_0 |h|² + W|l+h|² ≥ [A_0 W/(A_0+W)] |l|².

The minimizing formal value h=−W l/(A_0+W) need not belong to the high band. It is used only for a lower bound, not imposed as a model. Define the actual bounded saturated potential

    W_eff(X)=A_0 W(X)/(A_0+W(X)), 0≤W_eff≤A_0.

Substitution into (1), retaining the true state diffusion, proves

    −Re <u,A u>_(G_s,μ)
     ≥ ρ||h||²_(G_s,μ)+D E||∂_X h||²_(G_s)
       + D E||∂_X l||²_(G_s)
       + d_L E<G_s l,K l>
       + E∫ W_eff(X)|l|² dy − β||l||²_(G_s,μ).       (2)

This is valid for arbitrary actual state-dependent low/high vector functions, with the corresponding form domain; no joint score, no independence, no static conditional Gibbs, and no local quartic weighted low moment. All quantities retain the original volume-normalized spatial coordinates. The bounded potential is constructed from the real X and its spatial gradient, not a fitted effective force.

There is an even sharper (but less scalar) pointwise expression if the second relaxation with ε_0 is not made. Put W'=α_s X²+γ|∇X|² and p_l=∇G_s l. Direct minimization gives

    A_0|l|²+γ c_s²|p_l|²
          − |A_0 l+γ c_s(∇X·p_l)|²/(A_0+W').

It is nonnegative as the minimum of three nonnegative squared costs. This exact matrix-valued (l,p_l) weight can be retained in future numerical or analytic tests.

## 3. Actual high Schur real-part guard and sufficient low-only criterion

Use the true high lifted resolvent from R152 but with cutoff k_c and metric s (the unallocated high contraction is ≥d_s k_c²−β). For smooth low l and complex z in its high resolvent domain, set h=(z−A_H)^−1 A_HL l. Then high component of (z−A)(l+h) is exactly zero, so orthogonality gives

    Re <l,[z−A_LL−A_LH(z−A_H)^−1 A_HL] l>_(G_s,μ)
       = Re <l+h,(z−A)(l+h)>_(G_s,μ).

For Re z≥0, apply (2). In particular the Schur real part is bounded below by the actual low expression

    D E||∂_X l||_(G_s)²
      +d_L E<G_s l,K l>
      +E∫W_eff |l|² −(β−Re z)||l||²_(G_s,μ).        (3)

No unknown sign of a separately estimated high kernel appears in this lower guard. The state-dependent h correlated with l and X has been eliminated by a deterministic pointwise lower estimate. The closed form statement follows by the same high resolvent cutoff/energy justification in R152; equivalently first apply to smooth vector fields and retain the nonnegative bounded W_eff under form closure.

Moreover for any fixed ρ>0, a genuine sufficient low-only condition for volume-uniform full decay at a candidate β is:

    inf over nonzero l(X) in low form domain
      [ D E||∂_X l||_(G_s)² + d_L E<G_s l,K l>
          + E∫ W_eff |l|² ] / ||l||²_(G_s,μ)
          ≥ β+ε,   ε>0 volume-uniform.                (4)

If (4) holds, (2) gives full lifted gradient semigroup coercivity ≥min(ρ,ε), all spatial modes and actual state-dependent profiles. This in turn bounds actual stationary Fourier variances through

    V Var_μ(<X,φ>)=2∫_0^∞ E||∂_X P_t<X,φ>||²dt

at each finite stationary box with scalar centered convergence, and bounds its physical time correlations by the polarized semigroup identity. The original finite-box confining nondegenerate system ensures convergence to its unique stationary law; under uniform gradient decay the integral bound is uniform in volume. Thus (4), if proven, excludes divergent centered low susceptibility and critical time scale at that mass. This is not itself a proof of (4).

## 4. Explicit deep-mass parameter choice (pure arithmetic, not physical data)

For s=.1, b=.5, ε_0=.5, k_c=.75, choose ρ=.1 and the worst β=.234. Then

    α=.1, ζ=1/60, c_s²=349.92, d_s=3.168,
    λ_H=(3.168−.5)*.5625−.234 =1.26675,
    A_0=.9*(1.26675−.1)=1.050075,
    γ=(.5/60)/(.5+5.832) = 0.0013160665...,
    d_L=3.168−γ*349.92 > 2.707,
    W=.1 X² + (γ/2)|∇X|².

The bounded potential saturates at 1.050075, strictly above the deepest bare negative mass β=.234; it is not capped below the amount needed. The same constants are safe for β≤.234 by using the worst β in λ_H. The high projection is a fixed physical cutoff, not a new protocol or a choice using favorable data. Other cutoff/mass choices can improve coefficients but cannot by themselves establish the true low form lower bound. For direct comparison with R150's smaller k_c=.25 one may use its metric and obtain an explicit guard too, but the saturated ceiling can then be too small to close β solely by the scalar potential.

## 5. Ruling out a false conclusion, exact next problem

This reduction removes the need to establish a favorable sign of a separate UV conditional covariance. The hard remaining quantity is the **ground-form cost of a true low, field-adaptive vector l(X)** under the bounded nonnegative local potential W_eff, physical gradient penalty, and state diffusion. A positive static unweighted mean of W_eff is not sufficient; the adaptive tangent may concentrate where the weight is weak. Nor does pointwise high contraction imply (4). It is necessary to prove a robust weighted concentration/excitation bound for that actual low subspace, or develop a different criticality argument.

The original R142 separated thermal test cannot by itself reach deep β values. The explicit exact sign guard here is not another adjustment of its probe constants, but it introduces a new lower-form problem; its successful closure has not been demonstrated. Gate D remains INCONCLUSIVE / NOT PASSED.
