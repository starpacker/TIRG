# R146 — Near-parametric inference of extensive hidden dissipation from a reversible low-mode camera

31 December 2026. Analytic extension of the R144 actual positive-mass interacting M2 class. The original critical M1 Gate D remains INCONCLUSIVE / NOT PASSED; no additional physical integration or confirmation acquisition. This is a finite-resource inference result under the precisely specified model class, not an unrestricted hidden-force bound.

## Main statement

Fix the R144 extensive-energy nearest-neighbor O(2) lattice, at fixed spacing, dimension d, true H,T,Γ, with r,u,T,Γ>0 and κ≥0 fixed and g the only unknown irreversible parameter, |g|≤g_max<∞. The true Gibbs law is independent of g. Let N be the number of sites and f=U=w·φ1 for any real unit spatial row w, including the lowest varying Fourier mode. Use just the reflection-even noisy camera Y_t=f(X_t)+Z_t, with known fixed Gaussian noise variance σ²>0, independent per sample. The entire observed history law is **exactly reversible**, for any N and g, but the intensive all-even physical entropy rate s_N=Sdot_N/N can be estimated from independent observed movies with the following uniform bound:

For every fixed `p≥1`, target absolute error ε>0 sufficiently small and failure probability γ∈(0,1), take p+2 frames at a common physical delay h=Θ(ε^(1/p)) within each movie and n independent movies. There is an explicit estimator with

    P(|s_hat−s_N|>ε) ≤ γ
    whenever n ≥ C_p ε^(−2−4/p)/γ,

with constants independent of N, w and g in the specified compact interval. Thus for any fixed κ'>0 one can choose a fixed finite temporal grid size so that the required number of independent movies is O(ε^(−2−κ')) at fixed confidence, uniformly in thermodynamic volume. The camera has zero arrow for all these movies. This is an achievable upper, not an optimal lower, and the constants depend on derivative order. It assumes arbitrarily small physical frame spacing can be chosen as accuracy increases, not a fixed sampling-resolution floor, and counts independent movies, not raw trajectory time.

## 1. Exact thermodynamic quantity and curvature

For the Gibbs law, write H_UU for the directional Hessian in direction w of component 1. Let K_N(w)=E H_UU. By strong convexity and Gibbs moment bounds,

    r ≤ K_N(w) ≤ K_* = r+4dκ+4uT/r.

Original all-even drive gJ gives Sdot_N=(g²/Γ) E tr Hess H. Let k_N=(ΓN)^−1 E tr Hess H. It is a known equilibrium static quantity under the fixed model, with positive bounded constants

    2r/Γ ≤ k_N ≤ [2(r+2dκ)+8uT/r]/Γ = k_*.

Then s_N=k_N g². For the true stationary covariance C(t)=E f(X_0) f(X_t),

    C''(0+)=(Γ²−g²) T K_N(w),
    s_N = k_N [Γ²−C''(0+)/(T K_N(w))].

At t>0 the true observed covariance is C(t); at t=0 subtract the known σ². Internal reflection keeps the entire observed movie law unchanged under reversal, so its arrow KL is zero regardless of the nonzero entropy to be inferred. The EPR is constrained by the model, not by a lower bound on arbitrary hidden thermodynamics. If K_N or k_N is computed numerically from H, its independent calibration error must be charged; here those quantities are known exact model inputs. For fixed H the Gibbs measure is the same at every g.

## 2. Generator polynomial locality gives *all fixed orders* of volume-uniform covariance derivatives

Let L=(−Γ∇H+gJ∇H)·∇+ΓTΔ. For any fixed integer a≥0, L^a φ_{i,1} is a polynomial of degree at most 2a+1 whose variables lie in the graph ball of radius a around i. This follows inductively: one drift factor is a local cubic polynomial, taking one derivative then multiplying increases degree by at most 2 and expands support by at most one; each diffusion second derivative decreases degree. The coefficients, support size and counts of monomials have finite bounds depending on fixed a,d,H,T,Γ,g_max, not N. The same holds for Gibbs adjoint L* with g replaced by −g. For sufficiently small periodic boxes variables can coincide in the polynomial, which only leaves a bounded multiplicity; large-volume statement in particular is uniform.

The polynomial has zero Gibbs mean for a≥1 by stationarity (and for a=0 by reflection). Component moments of every fixed order are bounded uniformly by strong Gibbs convexity / Herbst at single sites; mixed polynomial moments on any fixed finite set of sites are uniformly bounded by Hölder, without independence. This implies there is a finite constant C_a bounding E|∇ L^a φ_{i,1}|² independent of N,i,g. It is computable by polynomial expansion and one-site moment upper bounds.

For unit w, L^a f=∑ w_i L^a φ_{i,1}. Each coordinate of its gradient contains at most q_a=(2a+1)^d terms indexed by i within radius a. Cauchy and ∑ w_i²=1 give

    E||∇ L^a f||² ≤ q_a ∑_i w_i² E||∇ L^a φ_{i,1}||²
                        ≤ q_a C_a,
    ||L^a f||₂² ≤ (T/r) q_a C_a,

using Gibbs Poincaré. The same bound holds for (L*)^a f. All polynomial moments are finite; differentiation of the actual finite-volume semigroup on this polynomial domain gives

    C^(k)(t)=<(L*)^floor(k/2) f, P_t L^ceil(k/2) f>,

with |C^(k)(t)| ≤ uniform M_k by Markov L² contraction, for every t≥0 (right derivatives at zero). This verifies without an output-model fit the volume-uniform derivative constants required for a numerical finite-difference approximation. It does not claim uniform growth control of M_k as k→∞ or analyticity.

## 3. Frozen high-order curvature stencil and actual noisy estimate

Choose p fixed, nodes j=0,...,p+1 and weights a_j equal to the second derivative at zero of the Lagrange cardinal polynomials for these nodes. They satisfy exactly

    ∑_j a_j j^k = 2 if k=2, and 0 otherwise, k=0,...,p+1.

Taylor with the actual covariance (one-sided, physical t) yields

    |h^-2 ∑ a_j C(jh) − C''(0+)| ≤ B_p h^p,
    B_p = (M_(p+2)/(p+2)!) ∑ |a_j| j^(p+2).

No time-even analytic extension across the cusp at t=0 is assumed; this is a one-sided derivative estimate. A direct independent exact rational check for p=1,...,6 gives 33/33 moment constraints, as recorded in the attached JSON (not physical tests).

Observe an independent set of movies containing Y_0,...,Y_((p+1)h). For a single movie the variable

    X_h = h^-2 [∑_j a_j Y_0 Y_(jh) − a_0 σ²]

has the correct finite-difference mean. Each Y_j is centered sub-Gaussian with variance proxy v=T/r+σ² and fourth moment ≤16v². For each product, E(Y0Yj)²≤16v² by Cauchy, including j=0. Therefore

    Var(X_h) ≤ 16 v² (∑_j |a_j|)² h^-4.

This does not assume different frames within a movie are independent. Independent movies give sample mean Xbar_h variance ≤that bound/n. Estimate

    s_hat = k_N [Γ²−Xbar_h/(T K_N(w))].

Optional clipping to [0,k_N g_max²] cannot increase absolute error. Since k_N/(T K_N(w))≤k_*/(Tr)=D_*, its bias is at most D_* B_p h^p and its variance at most D_*² 16v²(∑|a_j|)²/(n h⁴).

For B_p>0 choose h=(ε/(2D_*B_p))^(1/p) (or cap at a fixed maximum admissible h for larger ε). If B_p=0 use a fixed positive h. At sufficiently small ε this gives bias ≤ε/2. Chebyshev then gives error probability ≤γ as soon as

    n ≥ 64 D_*² v²(∑_j |a_j|)² /(γ ε² h⁴).

Plugging h=Θ(ε^(1/p)) proves the stated upper. For instance p=1 yields ε^-6, p=2 yields ε^-4, p=4 yields ε^-3, p=6 yields ε^-8/3. Choosing p large but fixed gives any exponent above 2; the hidden dependence of constants on p must not be dropped. This is uniform N even though the total dissipation is Θ(N); the accuracy concerns its density, not a fixed absolute error for the extensive total.

## 4. Physical meaning and limitations

At any size and even in the thermodynamic limit, an exactly time-reversible normalized long-wavelength observed movie can carry enough *time-even* dynamical information to estimate the specified model's hidden extensive dissipation density with a finite volume-independent record budget. Direction classification remains impossible with this same camera at every budget. This makes thermodynamic identifiability operationally distinct from direction detection, rather than merely a formal derivative identity.

The proof is confined to the known interacting Gibbs rotational class and independent-record budget; the rigorous finite-volume curvature identification itself was R144. Other experiments without known H,bath and drive structure are not constrained by this theorem. The static Gibbs quantities are assumed known/independently calibrated; no claim of arbitrarily fast calibration or generation of independent records is made. Any runtime due to producing stationary independent movies in a large box is not counted. No fixed minimum camera frame interval result or original critical-family validation. The original Gate D remains open; E/F formal downstream launches still blocked.
