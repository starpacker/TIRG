# R152 — Full stationary *state-dependent* tangent Schur reduction: genuine ultraviolet resolvent strip and quadratic weighted low feedback

31 December 2026. Original zero-field fixed-drive M1 deep physical range 0≤β≤.234. The R150–151 high conditional-input contraction is now lifted to the actual field-dependent vector gradient generator in the true stationary measure. This keeps, rather than averages away, the correlations of the low tangent with the high medium. No new physical acquisition or confirmation access. Gate D is still NOT PASSED: the remaining low weighted feedback has not been shown small enough.

## 1. Actual stationary lifted vector generator

Let μ be the unique finite-box true stationary law, not assumed Gibbs and not assumed to satisfy a volume-uniform LS bound at the deeper masses. Let \mathcal L be the full scalar original generator on X, J(X)=Db(X), and define the gradient propagation generator

    \mathcal A u = \mathcal L u + J(X)^T u

on vector functions u(X) with spatial coordinates in the retained Fourier sphere. The original scalar actual gradient obeys ∂_t ∇P_t f=\mathcal A ∇P_t f. We use the full true X as the state, not just one low conditional coordinate. The inner product is

    <h,u>_G = E_μ <h(X),G u(X)>, G=I−.15K_sp.

The high spatial projection H (k≥1/4) commutes with G and with the componentwise state generator \mathcal L. Let A_H=P_H \mathcal A P_H. The genuine R106 pointwise common-metric identity, evaluated at any state including any field-adaptive high vector u(X), and the exact invariant diffusion integration by parts imply

    −Re <u,A_H u>_G
      ≥ λ_*||u||_G²
        +D E||∂_X u||_G²
        +(1/15) E||X u||²
        +(.15/6) E||u∇X−c_a∇G u||²,

    λ_*=5.112/16−.234=.0855, c_a=6a/.15.                 (1)

The componentwise state diffusion identity is valid for any stationary nonreversible scalar diffusion with constant D: Re E(u^* G \mathcal L u)=−D E∂_X u^* G ∂_X u. It follows from E_\mu \mathcal L||u||_G²=0. No stationary score or density approximation is introduced. Complex vectors use the real and imaginary quadratic inequalities separately.

This coercivity holds on smooth compact vector fields and by energy closure on the corresponding semigroup domain. Importantly, u may depend on the entire X and rotate with its state; unlike a frozen-profile scalar killing estimate, this controls the full *high spatial block* of the actual adaptive gradient generator.

## 2. True high lifted resolvent

Define the high semigroup by matrix Feynman–Kac on the actual full process:

    T_H(t) u(x) = E_x[ W_H(0,t) u(X_t) ],

where W_H is the backwards-ordered fundamental matrix of the pointwise high adjoint-Jacobian insertion P_H J(X_s)^T P_H along the path (time product with earlier insertion on the left). Each short factor has G norm≤e^(−λ_* ds) by the true pointwise common-metric inequality. The product limit therefore has norm≤e^(−λ_*t). This is a mathematical tangent evolution along the real full path, not actual independent high Brownian resampling. Jensen and μ-invariance prove

    ||T_H(t)u||_G ≤ e^(−λ_*t)||u||_G.

The semigroup is strongly continuous by approximation from bounded continuous test functions, continuous trajectories and local coefficients. Its generator acts as the displayed high vector differential operator on smooth compact tests; use the Feynman–Kac generator for its closed-domain meaning. For Re z>−λ_*,

    R_H(z)=∫_0^∞ e^(−zt) T_H(t) dt,
    ||R_H(z)||_(G→G) ≤ 1/(Re z+λ_*).

This is a true analytic operator-valued high resolvent in a volume-uniform half-plane, even when the full low/high system has arbitrarily slow time correlations. No error from averaging over random kernel/endpoints has been incurred. The true full lifted semigroup similarly has norm≤e^(βt) in G by the full R106 inequality, without a deep-volume uniform decay claim.

For Re z≥−λ_*/2, define a high energy norm (square)

    E_H(u)^2 = (λ_*/2)||u||_G²
       +D E||∂_X u||_G²+(1/15) E||X u||²
       +(.15/6) E||u∇X−c_a∇G u||².

By (1), Re <u,(z−A_H)u>_G≥E_H(u)^2. The norm also controls ||u∇X|| in combined space-state L² because ||∇G u||≤||u||_G. It controls ||∇G u|| and ||u||, uniformly.

## 3. Bounded cross-block form *without* quartic low-coefficient moments

P_L=I−P_H is the low spatial projection. As \mathcal L componentwise and the bare linear drift commute with these projections, the only off-diagonal blocks are

    A_HL=P_H J^T P_L, A_LH=P_L J^T P_H.

The exact pairing for a low vector l(X) and high h(X) is

    <h,A_HL l>_G = E<l,J G h>.

The bare linear pairing vanishes. For the cubic part:

    <l X²,G h>=<G(l X²),h>,

using full periodic spatial integration by parts even though the product need not be retained. The product rule is

    G(l X²)= l X² + .15[(Δ_sp l) X²
                          +4X ∇l·∇X+2l|∇X|²+2lX Δ_sp X].

The true active part is 2a<l∇X,∇G h>. Consequently for the low quadratic weighted norm

    B_in(l)^2 = E[ ||X l||²+||X Δ_sp l||²+||∇X·∇l||²
                  +||l∇X||²+||l Δ_sp X||² ],

space/state Cauchy and the high energy give

    |<h,A_HL l>_G|≤C E_H(h) B_in(l).                     (2)

No term ||X² l||² or local weighted X⁴ moment has been used in this form bound. For example the cubic term containing Δ_sp X is bounded as ||Xh||·||l Δ_sp X||, and |∇X|² as ||h∇X||·||l∇X||. The active term pairs against the high ∇G h energy. State-dependent low l is allowed; spatial differentiation is at fixed state.

In the other direction, for a low test f,

    <f,A_LH h>_G=E <h,J G f>.

The linear part again vanishes. The cubic term pairs ||Xh||·||X G f|| and the active term pairs ||h∇X||·||∇G f||. Define

    B_out(f)^2=E[||X G f||²+||∇G f||²].

Then

    |<f,A_LH h>_G|≤C E_H(h) B_out(f).                    (3)

For smooth finite-box low vector functions with compact state support, A_HL l and the output functional are in the state Hilbert dual by polynomial coefficients and finite moments. Apply the actual high resolvent to get h=R_H(z)A_HL l. Testing its equation with h and (1)–(2) yields

    E_H(h) ≤ C B_in(l),  Re z≥−λ_*/2.

For a direct energy-domain justification without assuming an unproved core for the unbounded matrix potential, truncate that potential as B_n(X)=χ_n(X)P_H J(X)^T P_H−(1−χ_n(X))λ_* I_H, where 0≤χ_n≤1 are smooth compact state cutoffs equal to one on growing balls. This bounded multiplication perturbation of the actual scalar state semigroup has the same λ_* contraction and inequality (1) with each weighted local square multiplied by χ_n. For h_n=R_{H,n}(z)A_HL l, ordinary stationary L² generator energy testing is legitimate (bounded perturbation; the invariant scalar Dirichlet energy identity extends from smooth tests). Take n large enough that χ_n=1 on the support of smooth compact l; then the pairing (2) uses only the fully retained high weighted squares on this support. Thus the truncated energy bound is independent of n. Along every continuous finite-time actual path the cutoff eventually equals one throughout the path, while matrix products have the common exponential norm bound. Jensen/dominated convergence and stationarity yield strong L² convergence of the truncated high semigroups to T_H(t), then of their resolvents for Re z>−λ_*. Weak state-gradient lower semicontinuity and local weighted norm lower semicontinuity on each compact state region, followed by increasing the compact region, give the full E_H(h) bound. This proves the claimed energy-domain extension by the weighted-norm completion; it does not invoke a deep stationary LS estimate.

Combining with (3) proves an actual state-correlated analytic Schur form

    S_z(f,l)=<f,A_LH R_H(z) A_HL l>_G,

    |S_z(f,l)|≤C B_out(f) B_in(l), Re z≥−λ_*/2,           (4)

with C independent of physical volume, deeper candidate β, and z in the stated half-strip. For smooth fixed-box f,l, analyticity already follows from the actual high resolvent for Re z>−λ_*. Formula (4) controls its extension in the specified low weighted form norms. No independence, mean-medium replacement, or frozen high stationary Gibbs prior is used.

For a bounded deterministic finite Fourier low profile, f and l and their spatial derivatives have fixed sup bounds; the original whole-range Haar second moments bound B_in,B_out. For arbitrary state-adaptive low gradients, these weights need not be uniformly controlled by their bare L² norms at a deep candidate; this is the explicit remaining debt, not a missing high spectral constant.

## 4. Exact reduced response and what could still become critical

Project the full gradient semigroup on L/H and solve the high equation by actual T_H. The resulting Duhamel low equation is

    ldot(t)=A_LL l(t)+A_LH T_H(t) h(0)
             +∫_0^t A_LH T_H(t−s) A_HL l(s) ds.

Here l,h are vector functions of the full X. No state averaging has removed correlations; the state generator remains in A_LL and T_H. On the initial common Laplace half-plane Re z>β, with usual closed-domain interpretation, elimination gives the exact low Schur equation

    [z−A_LL−A_LH R_H(z)A_HL] l_hat
       = l(0)+A_LH R_H(z) h(0).

At any other z where the original resolvent is defined, the same block test identity holds. The high resolvent alone is uniformly nonsingular near zero for all tested masses. The effective Schur contribution is analytic and bounded in the weighted low forms (4). Thus any true critical singularity of the full response must come from the remaining coupled low operator and/or lack of uniform low weighted control, not an independently critical UV resolvent.

This is a genuine state-adaptive reduction at the actual deeper masses, stronger than just a conditional same-input path contraction or the fixed-profile mean kernel of R151. However the low space contains many modes as R increases. Its sign, correlation with the full environment, and possible weighted concentration still require a new estimate; asymptotic low Schur eigenvalue need not be positive. Neither a proof of a true critical point nor a rigorous exclusion of shifted criticality follows. The original common critical clock and Gate D remain open.
