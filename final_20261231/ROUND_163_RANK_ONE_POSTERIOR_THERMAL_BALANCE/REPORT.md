# R163 — In a hypothetical collective divergence, the true hidden posterior variance must see the full thermal injection into the observed conditional field

31 December 2026. Original fixed-drive, zero-field M1, original sharp physical sphere, β∈[0,.234]. This is a new **actual conditional stochastic-dynamics** constraint on collective low-mode reinforcement, not a further local mass constant optimization. It extends the invariant rank-one hidden-noise construction of the independent collaborator (pinned 06673cf582914e4674a14a7e2ea4f3b54862b884, stationary/ONE_NOISE_ZH.md and stationary/POSTERIOR_ZH.md). No physical integration, confirmation access or merged collaboration branch. We do not prove that the final deterministic conditional feedback pays the necessary cost. Gate D still open.

## 1. True rank-one posterior covariance: keep its martingale, not just its expected trace

Let V=R³,D=1/V,N be the real retained-mode count, and e_y the evaluation vector of the normalized real Fourier basis at y, with ||e_y||²=N at every y and ∫e_y e_y^T dy=I. In the collaborator's construction the true process X and observed Brownian noise W' differ only by replacing noise along a predictable rank-one orthogonal projection U_t; both noise laws are Brownian and the initial state is known. Retain the actual full probability space and observe G_t=σ(X_0,W'_[0,t]). Denote conditional expectations by a hat, m=hat X, d=X−m, R=hat U. Then 0≤R≤I, tr R=1, and (as in the collaborator)

    dm=hat b(X) dt+sqrt(2D)(I−R)dW'.

Do not replace R by a deterministic projection or treat U as known in G_t. In particular, the coupled noise of X and W' has true cross bracket (I−U)dt, not (I−R) until optional projection.

Take the fixed dual tangent metric of R153, s=.12, G=I−sK, M=G^-1, and w=M d. Define the actual nonnegative scalar posterior variance field

    B_t(y)=E[w_t(y)^2 | G_t],     Z(t)=V E<d,Md>.

Here B is local conditional variance of the transformed field, not a conditional covariance matrix or fitted closure. Let

    S=2R−R²,   r(y)=<M e_y,R M e_y>,
    z_y=E[w(y) U M e_y | G_t].

Stationary moments and finite-box stochastic localization justify optional projection of linear and quadratic functions of X. For example the martingale term of the projected (MX)(y)^2 is its true predictable bracket pairing with W'; the projection of the square of the conditional mean is then subtracted by Itô. The exact SDE is

    dB(y)= [2 E(w(y) (M b(X))(y) | G_t) + 2D <M e_y,S M e_y>]dt
            −2 sqrt(2D) z_y·dW'.                                  (1)

The martingale is generated only by the missing rank-one direction, not each visible thermal coordinate. Conditional Cauchy and U²=U give |z_y|²≤B(y) r(y). Also S≤I, tr S∈[1,2], r(y)≤||M||² N, and ∫r(y)dy=tr(MRM)≤||M||². Consequently, **all actual adaptive U** satisfy

    E∫ d[B(y)]/dt dy ≤ 8D ||M||² sqrt(N E∫B²).                    (2)

Here [B(y)] is the quadratic variation of the real scalar process B_t(y). Inequality (2) uses spatial Cauchy, r²≤||M||² N r, then ensemble Jensen. Neither field independence nor deterministic missing direction is assumed.

## 2. Exact quartic and mixed-mass budget during a real large-uncertainty excursion

From the true conditional second moment and (1) in vector form,

    Z'/2 = p_M+β Z−D_M,
    p_M=E tr(M S) ∈[1,2/(1−s)],
    D_M= V E[β||d||_M²−<Md,b(X)−b(m)>].

Since b difference = ∫_0^1 J(m+θd)d dθ, the exact R153 completed square for G applied to w=M d is

    −<Md,J(m+θd)d> ≥ −β||d||_M²
        + d_s <G w,K w> + α ||(m+θd)w||²,
    d_s=9−6a²/s, α=(1−4s)/6=13/150.

Integrate θ. The exact quadratic m²+md+d²/3 is ≥ m²/8+d²/24 (the residual 2x2 determinant is 1/192>0). The Fourier cutoff gives a further actual inequality

    ∫d w³ = ∫w⁴−3s∫w²|∇w|² ≥ (1−3s)∫w⁴,

because w² has physical band ≤2. Cauchy then gives ∫d²w²≥(1−3s)²∫w⁴. Hence with H=E∫m² B and C4=E∫B²,

    D_M ≥ V (c1 H+c2 C4),
    c1=α/8>0, c2=α(1−3s)²/24>0.                              (3)

The true weighted d and w quartic/spatial correlations have been retained; no unweighted stationary moments are substituted under posterior weighting. In (3) use E(w^4|G)≥B². The formula for Z'/2 follows by subtracting the conditional mean squared M-norm from the true squared M-norm; the trace thermal input after projection is 2R−R² and E<d,b(m)>=0.

Suppose for a sequence of original boxes some normalized real readout has genuine χ→∞. The exact ONE_NOISE/POSTERIOR construction selects an adaptive U and a finite T at each box with Z(T)≥χ/2. Let t_* be the first hit of H_*=χ/2 by Z. Use β_*=.234, p_*=2/(1−s). For large χ there is an interval I=[t_*−l,t_*], l=(log H_*)/(4β_*), throughout which

    Z(t) ≥ sqrt(H_*)−p_*/β_* →∞.

This follows directly by integrating Z'≤2p_*+2β_* Z backwards from the first hit, and the same forward inequality ensures t_*>l. Integrate the exact equation divided by Z and use the final first-hit inequality Z(t_*)≥Z(t_*−l):

    average_I D_M/Z ≤ β+O(H_*^-1/2).

In particular (3) implies the two **actual relative weighted moments** have uniformly bounded time averages:

    average_I H/(D Z) ≤ (β+o(1))/c1,
    average_I C4/(D Z) ≤ (β+o(1))/c2.                          (4)

Moreover b_0=E∫B=E||w||² satisfies D Z≤b_0≤D Z/(1−s). These are analytic expectation/time identities, not new numerical physical integrals.

## 3. The visible bath's thermal contribution is asymptotically *not* shieldable by the rank-one hidden noise

For m(y), its conditional noise coefficient is sqrt(2D)(I−R)e_y. Thus

    d[m(y)]/dt = 2D[N−<e_y,S e_y>].

Define the correction L=2D E∫ B <e_y,S e_y>. Since <e_y,S e_y>≤N and has spatial integral tr S≤2,

    L ≤2D sqrt(2N C4).
    L/(D Z) ≤ 2 sqrt(2DN) sqrt(C4/(D Z))/sqrt(Z).              (5)

The full missing-direction noise subtraction in the mixed variance balance therefore tends to zero in normalized time average by (4) and inf_I Z→∞. The same calculation with (2) proves

    average_I (E∫ d[B(y)]/dt)/(D Z) →0.                        (6)

The martingale covariance with the visible conditional mean also needs to be paid. From (1),

    d[m(y)^2,B(y)]/dt=−8D m(y) (I−R)e_y· z_y.

Use ||(I−R)e_y||≤sqrt N, |z_y|≤sqrt(B r), and ∫r≤||M||². The expectation/spatial integral Xc of this signed correction obeys

    |Xc|≤ 8D sqrt(N) ||M|| sqrt(H),
    |Xc|/(D Z) ≤8 sqrt(DN) ||M|| sqrt(H/(D Z))/sqrt Z.         (7)

Again its relative time average vanishes. The estimates are uniform across all chosen predictable rank-one directions and retain true posterior correlations. They use neither the actual low spin exponent nor a concentration claim for high Fourier noise after conditioning on an arbitrary adaptive field. Since DN→4π/3, the visible bath contribution 2DN b_0/(D Z) is at least 8π/3+o(1) throughout a hypothetical diverging excursion. The missing rank-one channel cannot suppress this leading contribution by targeting the hidden variance spatially or by the joint noise covariance.

## 4. New signed necessary condition on the *real collective* drift

Apply Itô to the actual mixed conditional quantity H(t)=E∫m(y)^2 B(y)dy, using (1). Set

    F(t) = 2 E∫ m B hat b(X)(y) dy
             + 2 E∫ m² E[w(y)(M b(X))(y)|G_t]dy,
    J_h(t)=2D E∫m² <M e_y,S M e_y>dy ≥0.

Here F is the **joint real conditional drift** of the mean and hidden variance, including all nonlinear and active feedback, not a product of unconditional moments. Then exactly

    H' = F + J_h + 2DN b_0 − L + Xc.                          (8)

There is no other conditional quadratic covariation because B and m have exactly the martingale coefficients above. Finite-box moment and localization arguments justify the expectations, and I can be shortened at its right end to ensure H/(D Z) is uniformly bounded there: by (4) choose t in the last quarter of I where H/(D Z)≤4 times its average. Denote the remaining interval I' (length ≥3l/4). All average bounds and vanishing corrections remain valid on I'. On I',

    H'/(D Z) = (H/(D Z))' + [H/(D Z)](Z'/Z),
    Z'/Z ≤2β+2p_*/Z.

The endpoint contribution has a uniform upper O(1/l) (initial H≥0). Integrating (8) divided by D Z, using (5)–(7), b_0/(D Z)≥1 and J_h≥0, yields a new exact necessary large-volume condition:

    limsup average_{I'} [ F/(D Z) − 2β H/(D Z) ] ≤ −8π/3.      (9)

In words: to maintain the hidden collective uncertainty associated with a divergent true susceptibility, the real **joint conditional deterministic drift**, with the bare growth allowance subtracted, must pay a finite negative price at least the entire physical thermal injection per normalized hidden variance. Neither rank-one shielding, its covariance martingale, nor a cross-noise sign can supply that price at leading order. This is stronger than the prior expected rank-one trace equation because (8) exposes the true localized thermal excitation of the observed field under the same evolving hidden uncertainty.

## 5. Scientific boundary

(9) is not a contradiction yet. The true F includes diffusion, projected cubic response, and active-gradient terms with adaptive posterior spatial weighting. In particular diffusion may legitimately pay thermal injection and cannot be ignored or assigned a sign favorable to the desired conclusion. The missing next step is a joint lower bound on F−2β H under the true conditional law and the same long-window energy budgets. No claim that rank-one reconstruction plus (9) excludes or proves original deep criticality. Original IA<IB in R3 remains separate; common critical z and information exponents not certified. No original protocol, new physical integration, confirmation set, or formal Phase04/05/Q changed.
