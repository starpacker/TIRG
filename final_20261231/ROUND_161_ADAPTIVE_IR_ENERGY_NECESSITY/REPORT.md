# R161 — Actual divergent susceptibility necessarily spends a positive fraction of gradient energy in the field-adaptive infrared block

31 December 2026. Original M1, zero external field and frozen physical driving, sufficiently large boxes; no new physical integration or confirmation access. The R160 deterministic-input Schur guard eliminates the true high feedback for that compression but does not eliminate the state-adaptive low block. Here we derive a separate necessary condition on the *genuine gradient response*, including the low-state/high-state cross feedback, rather than try to optimize a local mass bound. It localizes a hypothetical divergence quantitatively in the state-adaptive low block. This is not an exclusion of that divergence.

## 1. Exact integrated mean-gradient inequality

Use the same physical metric s=.24, G=I−sK, d_s=6.57 as R160, where the Fourier eigenvalue k=|ξ|² lies in [0,1]. In the stationary Hilbert space of actual state-dependent vector functions, let

    f(X)=<e_ξ,X>, u(t)=∂_X P_t f, A=𝓛+J^T,
    ∂_t u=A u, u(0)=e_ξ, ||e_ξ||=1,
    m(t)=E_μ u(t), w(t)=u(t)−m(t).

Use complex Fourier conventions or the corresponding real sine/cosine pair. Simultaneous translations imply m(t) is a multiple of the deterministic e_ξ, including at nonzero physical wavenumber. Orthogonality gives E||u||_G²=||m||_G²+E||w||_G². Define M, F, I as these integrated mean, fluctuation and total squared G-norms over [0,T], with I=M+F. The integrals refer to **analytic semigroup energy**, not numerical physical integrals.

Invariance removes E𝓛u. From R160, E J e_ξ=−λe_ξ with λ=9k+r/6, r=z−6β>1.04. Thus (m/e_ξ)'=−λ(m/e_ξ)+b with b=E<(J−EJ)e_ξ,w>, in the consistent complex conjugation convention. The unequal J versus J^T matters: it is J applied to a deterministic *test* here. Equation (1) of R160 bounds E||(J−EJ)e_ξ||²≤d/36+.0648k. Consequently, if g=1−sk, completing the scalar time derivative square gives

    M ≤ g/λ + B ∫_0^T E||w(t)||² dt,
    B = g [d+2.3328 k]/(r+54k)² ≤ B0=12.5/(1.04)².             (1)

To check the last bound, substitute d≤12.5+3.5(r−1.04), drop g≤1; the ratio has negative derivatives in k≥0 and r≥1.04 (numerators respectively 2.3328(r+54k)−108[d_+(r)+2.3328k] and 3.5(r+54k)−2[d_+(r)+2.3328k]; for the second derivative this simple argument need not hold at large k). First maximize in k, which is strictly decreasing for every r≥1.04, then maximize at k=0 in r, which is strictly decreasing. Thus (1) holds throughout the original sphere. The initial term is at most 6/1.04 independently of volume.

## 2. Retain the physical spatial kinetic budget, not just a high/fraction estimate

The exact R153/R160 pointwise completed square and true stationary state diffusion give

    (1/2) ∂_t E||u||_G²
       ≤ β E||u||_G² − d_s E<G u,K u>.

We only discard nonnegative potential and state diffusion terms. Integrating and discarding the nonnegative terminal squared norm,

    d_s ∫ E<G u,K u> ≤ β I + g/2.                            (2)

The expectation of w is zero, so the fluctuation portion of this spatial kinetic integral is bounded by the same right-hand side. No independence of state and w, no approximate Gaussian closure, and no stationarity assumption about u(t).

Let ν denote the positive integrated Fourier G-energy measure of w on physical squared wave number x∈[0,1]. Thus ν([0,1])=F and ∫ x ν(dx)≤(β I+g/2)/d_s. The unweighted w integral in (1) equals ∫ [1/(1−sx)]ν(dx) exactly. Combining (1) with I=M+F gives

    I ≤ g/λ + ∫ a(x) ν(dx),       a(x)=1+B0/(1−sx).            (3)

For any proof split k_c with t_c=k_c²>0, define Q=a(t_c)/t_c. The function a(x)/x is strictly decreasing on (0,1] for s=.24: write a(x)/x=1/x+B0/[x(1−sx)], where x(1−sx) is strictly increasing. Also a(x) is convex on [0,1]. Hence

    a(x) ≤ Q x + a(0) 1_{x<t_c},   0≤x≤1.                    (4)

For x≥t_c this follows from the ratio. For x<t_c, convexity of a(x)−Qx bounds it by the larger endpoint value a(0) and 0. Thus (3)–(4) and (2) give the following finite-time actual response certificate:

    ∫_0^T E||P_{|k_phys|<k_c}(u−E u)||_G² dt
       ≥ [(1−Q β/d_s) I − g/λ − Qg/(2d_s)] / (1+B0).        (5)

This is a joint signed-budget lower bound, not an independent estimate of high and total adaptive fractions. It also applies if the observation ξ is in the high band; the Fourier-mode mean stays deterministic but cannot supply a divergent response without the low-state fluctuation when the right-hand coefficient is positive.

## 3. Genuine volume-uniform IR necessity

The actual variance-energy identity is χ_e=V Var_μ(<e,X>)=2∫_0^∞ E||∂P_t f||²dt when centered semigroup convergence holds (as at each finite box). Since .76 I_Euclidean≤I≤I_Euclidean, any sequence with χ_e→∞ admits T and I→∞. Dividing (5) by I, letting I grow, and using the uniform proved stationary moments thus shows:

    liminf F_low/I ≥ [1−Q β/d_s]/(1+B0).

No assumption is made about how T or the physical observation wave number depends on the volume. Exact rational arithmetic in verify_adaptive_ir.js checks 10 strict numerical floors:

| Physical split k_c | β=.15625 lower | β=.234 lower |
|---:|---:|---:|
| .78 | .03439 | .01188 |
| .80 | .03627 | .01469 |
| .85 | .04036 | .02082 |
| .90 | .04375 | .02590 |
| .95 | .04657 | .03013 |

For the exact same .85 proof split as R160, any actual divergence must spend **at least 4.036% / 2.082%** of its accumulated weighted gradient energy in the *zero-mean state-dependent low spatial Fourier sector* at the two original deep mass candidates, respectively. Even the narrower band .78 must retain a positive fraction. This goes beyond the earlier all-spatial-mode state-dependence necessity: high-mode state adaptation alone is insufficient. The bound is a necessary condition, not a claim that 2% suffices for divergence or that the remaining sector has been proven costly enough to exclude it. It involves the gradient of the real semigroup, not an arbitrary variational low test.

## 4. Independent collaborator checks

Read immutable collaboration commit 6510c01ad3935d0999e0b2613b5c0134614d8d7a: discrete signed thermal balance permits resets on equal-or-better real gradient-amplitude level sets. Algebraic cancellation of the log amplitude terms is correct; one still needs a sufficiently dissipative representative meeting the *actual amplitude* threshold. Not valid to substitute an arbitrary large-field state. Also read latest 6f40d47795c820f6168af3d36052ed0e1fb1911c: true connected three/four-point cross spectrum with the target, direct D=1/V thermal Lorentzian, and spectral-matrix Cauchy bound. This eliminates thermal noise as the dominant cancellation in a superthermal band but leaves the signed active/thermal nonlinear cumulant difference independent of the variance equation unpaid. These two identity checks are analytic review only; no new collaborator source was merged or executed here.

The central question remains whether the original field-adaptive low-state response actually realizes the required low-energy fraction **and** survives the potential, physical gradient and state-diffusion costs. R161 identifies a sharper necessary sector, not a complete proof. Original Gate D remains INCONCLUSIVE / NOT PASSED, with no protocol change or newly opened confirmation data.
