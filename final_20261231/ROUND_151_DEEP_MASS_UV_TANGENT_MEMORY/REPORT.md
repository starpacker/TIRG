# R151 — Exact deep-mass tangent memory elimination and analyticity of the high-band kernel

31 December 2026. Genuine analytical reduction of original M1 at β≤.234, including both deeper candidates. It uses the R150 high-block contraction with k_c=1/4, original fixed physical drive, original sharp cutoff and actual stationary field. No new simulations or confirmation reads. This repairs a particular ambiguity in the physical-clock problem; it does not close true criticality.

## 1. Exact pathwise Volterra elimination, not frozen conditional Gibbs

Along an actual stationary full trajectory X_t, J_t=Db(X_t). For the true tangent η_t solving ηdot=J_t η, define v_t=P_L η_t and w_t=P_H η_t, with P_L onto |k|<1/4 and P_H onto |k|≥1/4 inside the original sphere. Let U_H(t,s) solve the genuine high-block linear equation

    ∂_t U_H(t,s)=P_H J_t P_H U_H(t,s), U_H(s,s)=I_H.

R150 or the linear version of its common-metric proof gives, on every actual path,

    ||U_H(t,s)||_(M→M) ≤ exp(−λ_*(t−s)), λ_*=.0855.

Variation of constants and substitution are exact, for t≥s0:

    w_t=U_H(t,s0) w_(s0)+∫_(s0)^t U_H(t,s) P_H J_s P_L v_s ds,
    vdot_t=P_L J_t P_L v_t
         +P_L J_t P_H U_H(t,s0) w_(s0)
         +∫_(s0)^t K(t,s) v_s ds,

    K(t,s)=P_L J_t P_H U_H(t,s) P_H J_s P_L.

This is the actual random memory operator along the true trajectory; the feedback retains correlations with the past low tangent. It is not an autonomous Markov marginal or a deterministic average equation. In particular no low-mode memory term is discarded.

## 2. Actual stationary high-only kernel has uniform finite physical-time moments

For deterministic real fixed profiles f,v in L with bounded sup norms and v's first spatial gradient sup norm, define scalar

    K_(f,v)(t,s)=<f,K(t,s) v>.

The linearly projected bare drift has no cross-block contribution (K_sp commutes with the projections). Thus

    P_H J_s P_L v
       = P_H[−X_s² v/6 + 2a ∇X_s·∇v],
    <f,P_L J_t P_H w>
       = −<f X_t²,w>/6 + 2a<f ∇X_t,∇w>.

For sufficiently large R, the actual original whole-range radial moment bounds R122 give E||X||²≤13 and E∫ X⁴≤149, uniformly in β≤.234. G=I−.15K_sp and M=G^-1 have ||M||≤1/.85 and M≥I. Therefore

    (E||P_H J_s P_L v||_M²)^(1/2)
       ≤ [sqrt(149)||v||∞/6 + 2|a|sqrt(13)||∇v||∞]/sqrt(.85)
        = C_in(v).

For any adapted w∈H, the pointwise output inequality, using sharp bandwidth ||∇w||≤||w|| and Cauchy, is

    |<f,J_t w>| ≤ ||f||∞[||X_t||_4²/6+2|a|||X_t||] ||w||_M.

The factor on the right has L² norm at most

    C_out(f)=||f||∞[sqrt(149)/6+2|a|sqrt(13)].

Set w=U_H(t,s)P_H J_s P_L v. Use pathwise contraction and Cauchy between the two true field times, not independence. It follows

    E |K_(f,v)(t,s)| ≤ C_out(f) C_in(v) exp(−λ_*(t−s)).       (1)

This is volume-uniform even at the deep fixed masses. It applies e.g. to any fixed normalized real Fourier low row f,v (sup≤√2, |k|<1/4) or the zero mode f=v=1. For the true zero mode, the forcing has **no active-gradient derivative** P_H 2a∇X·∇v: the input constant C_in(1)=sqrt(149)/(6sqrt(.85)). The output still includes full active gradient feedback. These are simple explicit quantitative bounds, not assumed decoupled high and low stationary laws.

Stationarity makes the mean kernel k_(f,v)(t−s)=E K_(f,v)(t,s) a function of lag. Its Fourier/Laplace transform

    k_hat(ω)=∫_0^∞ e^(iωu) k_(f,v)(u)du

is analytic in the strip Im ω>−λ_* (and in particular |Im ω|<λ_*) by (1) and dominated convergence, with

    |k_hat^(n)(ω)|≤ C_out C_in n!/[λ_*+Im ω]^(n+1),   n=0,1,...

for that Fourier sign convention. Thus a fixed-source, fixed-output high-only mean response has no divergent time moment or nonanalytic low-frequency singularity anywhere at either deep candidate. The actual stationary mixed random kernel need not be independent of the low tangent; k_hat is not automatically the full response self-energy.

## 3. A complementary exact nonlinear gain for differing low inputs

R150 proved high-state forgetting for identical low histories. The same signed square gives a useful forcing bound for different low inputs without any derivative of the prescribed paths. Consider two auxiliary high solutions z,z' with shared high driver, prescribed low inputs y,y'. Write Δ_H=z−z', v=y−y', u=MΔ_H and segment X_r=y'+z'+r(v+Δ_H). The signed R106 square applies to the self high Jacobian pairing. Its cross-forcing is exactly

    <u,Db(X_r)v>
      = −<X_r u,X_r v>/6 + 2a<u∇X_r,∇v>.

Set S_r=u∇X_r−c_a∇G u. Since ∇G u=∇Δ_H is high while ∇v is low, the contribution 2a c_a<∇Δ_H,∇v> is **exactly zero**. Therefore completing each cross square against the actual high dissipations gives

    −(1/15)||X_r u||²−<X_r u,X_r v>/6
        ≤ (5/48)||X_r v||²,
    −(.15/6)||S_r||²+2a<S_r,∇v>
        ≤ 3.888 ||∇v||².

The constants are exact: (1/6)²/[4(1/15)]=5/48 and a²/(.15/6)=3.888. Dropping only the remaining nonnegative high energy terms yields the actual pathwise high input-to-state bound

    (1/2)(||Δ_H||_M²)' ≤ −λ_*||Δ_H||_M²
        +(5/48)∫_0^1 ||X_r v||² dr +3.888||∇v||².

Consequently

    ||Δ_H(t)||_M² ≤ e^(−2λ_*(t−s0))||Δ_H(s0)||_M²
     +2∫_(s0)^t e^(−2λ_*(t−s))
        [(5/48)∫_0^1 ||X_r(s)v(s)||² dr +3.888||∇v(s)||²] ds.

This is for arbitrary paths for which the compared solutions exist; it does not require independence. For constant-in-space low input differences, the active forcing cost vanishes. It gives a controlled actual causal gain in the low weighted norm but not in an unweighted state-adaptive low norm if X_r is large.

## 4. Remaining physical problem

The high band does not have an autonomous critical clock with the low history held fixed, and its true fixed-profile response kernels have bounded moments even at the two deep negative masses. This is stronger than a bare UV Gaussian Hessian or a one-loop locality assumption. It narrows the genuinely critical question to the coupled low system and its correlations with the fast random environment, including the signed low feedback. One may not replace K(t,s)v_s by its mean kernel times the mean of v_s: that would erase exactly the physical correlation that can create slow collective feedback. No bound on the full low susceptibility or full time exponent z follows from (1). A potential strict critical limit must solve this low-history problem. Gate D remains INCONCLUSIVE / NOT PASSED.
