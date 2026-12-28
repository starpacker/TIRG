# Real K twin-neighbor signed quadratic decomposition and guarded partial prices

The previous 130 micro generic norm fee is not the actual quadratic correction; mathematical QMC suggests a signed correction ~1e-11 and RMS ~1e-9. This development avoids assuming that K is identity, or assuming gates independent.

## Exact twin-neighbor identity

Let O=J or J+[H,K], T_O the antisymmetric score (zero on hold transitions), with true stationary reversible K. Take Y and Z conditionally independent **genuine K** transitions from X~μ; conditional proposals use independent Gaussian coordinates and the true MH gates. Then
  <K u,O v>+<u,O K v>
   = E[T_O(X,Y)(conj(u(Z))v(Y)−conj(u(Y))v(Z))].
Proof: first term is the forward conditional product; second is swapped by actual detailed balance on X,Y before the independent transition. No approximation. Hence for the common scalar gate components e_a=ρ U_a, e_b=ρ U_b, scalar ρ(Y)ρ(Z) factors outside the complete signed orbit wedge. The direct (d_a+d_b)<e_a,Oe_b> retains its factor 1/2; the twin sum has factor one.

Here ρ(x)=E_q[1−α|x]−r0, r0=.045. Centered harmonic conditional rejection plus exact diagonal degree-2 source moment yields μ||ρ||4≤.291229067, μ||ρ||2≤.146916604 (bound uses harmonic log scalar normal convolution and actual nonlinear log correction with exact local polynomial norms). No rejection independence assumption. Actual accepted score ||T||4≤.330392848 and ||T_H||4≤.489144643 previously certified.

## Common harmonic U and actual propagation

Unadjusted actual conditional mean gives U=a−Q0a, etc. Decompose
 U_a=A a + h d0_p x_p N_q+h d0_q x_q N_p−h²N_pN_q,
 U_b=B b+hN_r,
 A=1−d0_p d0_q, B=1−d0_r, N=Π(x³)/6 (here d0=1−hQ).
The harmonic part A a,B b has exact orbit polynomial for the direct and twin wedge. For twin **two accepted proposals**, use mean and half-difference of their noises, each independent variance h, and shift only the common mean by actual −hN(X), pricing all levels of finite Taylor shift. For Z hold, use the original edge polynomial (Z=X). On the genuine accepted-primary/secondary mixture the fourth norm is bounded by (||W_twin||4^4+||W_hold||4^4)^(1/4). Each endpoint marginal is dominated by μ and conditional weights ≤1, so Hölder with T_O in L4, W in L4, ρ(Y)ρ(Z) in L2 gives a true bound without accessing a new trajectory. All 48 group elements (24 distinct planar orientations) averaged before absolute values.

Pure harmonic polynomial direct base L4≤3.486215e−6, direct weighted d_a+d_b L4≤6.704257e−6, twin L4≤4.684043e−6, hold/twin mixture≤5.008155e−6. Combined actual price .139069µ direct + .207771µ true K sum = **.346839µ** (J-only .234273µ). Earlier |ρ|≤1 price remains but is superseded for this subterm.

## Mixed harmonic and first nonlinear U

For both directions h N×A/B combined together, exact degree5 sparse orbit Wick guard, direct 3,495,204 Wick accumulations, twin 104,243,112 (14,763,384 degree5 keys); exact 1e-8 mass guard and directed actual common-mean shift. Direct weighted L4≤2.554198e−6, twin/hold mixture≤1.784073e−6. Combined actual price .052983µ+.074015µ=**.126998µ**; J-only .085781µ. No double count with pure harmonic.

## Centered bulk and rho harmonic (both mixed orientations)

Choose P_a low degree of Q0a−d_a a+r0 U_a, P_b=Q0b−d_b b+r0 U_b. Keep the h² bulk tail separate. Define
 V(X,Y)=conj(P_a(X)) U_b^harm(Y)−conj(U_a^harm(Y)) P_b(X).
Direct mixed sum equals E[T_O(X,Y)ρ(Y)V(X,Y)] (the accepted edge reversal turns second mixed term into the minus sign). Twin sum is E[T_O(X,Y)(ρ(Y)V(Z,Y)−ρ(Z)V(Y,Z))]. Direct factors no additional 1/2; both mixed directions already included. Full orbit exact degree3/5 Wick contractions, true shared nonlinear mean shift and true K hold branch; accepted reversibility/conditional symmetry bound reverse V norm from the same direct/twin bound.
Direct weighted L2≤5.974623e−7, base≤3.106906e−7, twin≤3.289974e−7, mixture≤4.525128e−7. Hölder with score L4, rho L4, V L2 yields combined **.214035µ** (J-only .144570µ), including both orientations and actual K.

## Remaining prices and boundary

Centered P_a×P_b genuine K Dirichlet wedge price .228739µ combined (.154502µ J), previously certified. Generic nonlinear×nonlinear rho U prior .858793µ combined and h² U_a tail mixed with U_b .057332µ; common-group marginal vector route gave worse NN 1.048248µ: negative preserved. These and the three signed components above give a conservative *partial* combined subset fee ~1.833µ (not a full Q bound). Bulk×nonlinear rho U, h² bulk tail, and OU-inverse gate gradient components still need separate prices. Generic full centered component split and optimized score Holder scan do not close (mixed gate fees 3.8023µ+3.2439µ, gate²30.3781µ for combined); these are overprices, not evidence of a large actual signal. No use of physical data, no new fit, no original gate change, no full four-step PASS.

Reproduction:
- rho moments: mh_weak_B_fourstep_rho_moments.py
- harmonic direct/twin: mh_weak_B_fourstep_quadratic_harmonic_gate.py, mh_weak_B_fourstep_quadratic_harmonic_twin.py
- mixed gate and bulk-harmonic: compile each C++ with g++ -O2 -std=c++17; run `direct base`, `direct outer`, `twin base` to their corresponding JSON; then *_directed.py.
- generic negatives: mh_weak_B_fourstep_quadratic_mixed_bound.py, *_score_moment_grid.py, *_holderscan.py, *_gate_NN_bound.py, *_gate_NN_vector.py.
