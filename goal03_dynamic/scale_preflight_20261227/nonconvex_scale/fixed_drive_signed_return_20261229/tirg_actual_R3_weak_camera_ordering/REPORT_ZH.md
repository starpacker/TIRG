# Actual original R3: a strict A/B ordering theorem for sufficiently small physical drive, at frozen .004

This is an actual weak-drive theorem about the original zero-field interacting R3 M1 and its original noisy five-frame cameras, not a synthetic Gaussian model. At fixed physical g=.02 the theorem does not yet yield a certified quantitative interval of applicability. No change of model, camera, detector, or parameter, and no additional data. In the actual mathematical one-parameter family ±εβ with original r=u=1, H=0, same five frames, h=.004, show
    I_B(ε) ≥ (6.68e−8+o(1)) ε²,
    I_A(ε) = O_R(|ε|^(4−δ)) for each fixed δ>0.
Thus I_A(ε)<I_B(ε) for all sufficiently small nonzero |ε|. Constants/radius are finite-R only.

## 1. Original A observed movie likelihood is exactly even

Original retained A charges (1,0,0), (−1,−1,0), (1,2,0) and conjugates all have odd x-component. Translation by half of the x-period maps every A measured complex Fourier amplitude to its negative. True stationary physical law at any ε is invariant under spatial translations since drift, UV projection, periodic noise and unique stationary measure preserve these symmetries. Gaussian detector noise is centrally symmetric. Therefore A's observed film law is invariant under simultaneous sign reversal of all its readings.

Global φ→−φ maps the +εβ path to −εβ in original H=0 family: passive drift odd, β even, Brownian sign unchanged in law. Consequently observed A laws at ±ε are identical for the original fixed time protocol, i.e. P_A(ε)=P_A(−ε). No Taylor approximation and no artificial sign averaging by camera. At ε=0 true passive process is reversible, so P_A(0)=Q_A(0), where Q is chronological reversal.

## 2. Path likelihood remainder in a space strong enough for KL

Work relative to original stationary passive raw latent path law P_0 on [0,T], T=4h, adding independent fixed detector exposures. True stationary density ratio r_ε=dμ_ε/dμ_0 has actual finite-dimensional H¹-convergent local Neumann expansion r_ε=1+ε s+O(ε²) in L²(μ_0), s∈L². This uses the previous actual polynomial drift extension: the fixed positive quartic leading term, uniform compact-parameter Kato tail sandwich for degree-two perturbations, actual Poincare/ground-state multiplication and actual energy response operator. Relevant audited sources: tirg_static_drift_draft/nonconvex_scale/field_calibration_20261227/ACTUAL_FINITE_R_PHYSICAL_RESPONSE_ANALYTIC_ZH.md, fn_field_b_differential_rank/ACTUAL_B_STATIC_DIFFERENTIAL_SOURCE_RANK_ZH.md. The two-sided actual tail sandwich and local density positivity give |log r_ε(x)|≤C_R(1+||x||³) uniformly on a small real interval. This implies uniform L^p(μ_0) moments for r_ε and r_ε^−1 for each fixed finite p, as μ_0 has quartic confinement. No R-uniform bound is assumed.

Girsanov true path likelihood with stationary start is
    L_ε=r_ε(X0) Z_ε, Z_ε=exp(ε M−ε² Q/2),
    M=(1/sqrt(2))∫₀ᵀ β(X_t)·dW_t, Q=(1/2)∫₀ᵀ ||β(X_t)||²dt.
At fixed R, ||β(x)||²≤C_R||x||⁴. Actual passive stationary quartic tail and Jensen in time give E_0 exp(η Q)<∞ for sufficiently small η>0:
    exp(η∫₀ᵀ F_t dt)≤(1/T)∫₀ᵀ exp(η T F_t)dt.
Via exponential martingale/Cauchy, E_0 exp(η'|M|)<∞ for sufficiently small η'>0. These give Novikov and true path likelihood for ε small. They also imply for each fixed q<∞ (shrink neighborhood if necessary)
    ||Z_ε−1−ε M||_q=O(ε²), ||Z_ε−1||_q=O(|ε|),
and uniform positive/negative fixed moments of Z_ε, by scalar exponential Taylor remainder. Hence for any p<2, expanding exactly
    L_ε−1−ε(s+M) = (r_ε−1−ε s) Z_ε
       + ε s (Z_ε−1) + (Z_ε−1−ε M),
and Holder with r remainder in L² and Z in sufficiently high L^q, gives L^p remainder O(ε²). This does not assert an L² product expansion without paying higher score moments. All fixed higher positive and negative moments of L_ε are uniformly bounded by Holder from r,Z bounds.

Let l_ε^A=dP_A(ε)/dP_A(0)=E_0[L_ε|A movie]. Exact evenness, contraction and cancellation of the linear term yield
    ||l_ε^A−1||_{p}=O(ε²) for each p<2.
Uniform arbitrary fixed positive moments of l_ε, and uniform inverse moments by Jensen (l_ε)^−k ≤ E_0[L_ε^−k|A], hold. This is the actual full observed movie, not just a finite list of polynomial modes.

## 3. KL upper rather than only Hellinger or TV

Let R denote playback, l_ε^R=l_ε∘R; baseline is invariant under R. Relative chi-square dominates KL:
    I_A(ε) ≤ ∫ (l_ε−l_ε^R)²/l_ε^R dP_A(0).
For any q>2, Holder bounds this by
    ||l_ε−l_ε^R||_q² ||(l_ε^R)^−1||_{q/(q−2)}.
Interpolate L^p (p<2) with uniform L^m (m>q); θ=(1/q−1/m)/(1/p−1/m). Thus ||l_ε−1||_q=O(|ε|^(2θ)). Choose p just below 2, q just above 2, and sufficiently large finite m; θ can be arbitrarily close to 1. For each δ>0 choose θ>(4−δ)/4, proving I_A=O(|ε|^(4−δ)). All higher-moment parameters and the small neighborhood can depend on δ and actual R. For a concrete explicit exponent choose p=3/2,q=5/2,m=10 gives θ=9/17, I_A=O(|ε|^(36/17))=o(ε²). This establishes the ordering without assuming KL twice differentiable in a tail region or dividing by an uncontrolled density floor.

## 4. Combine with actual B lower and scope of result

From actual full Hodge propagation at frozen h=.004 (954fb4f), original detector's total beta weak antisymmetric moment and positive lower KL via symmetric triangular discrimination (5de62fd),
    liminf_{ε→0} I_B(ε)/ε² > 6.68e−8.
Together with full A o(ε²), this proves I_A<I_B strictly in a nonzero weak-drive neighborhood for the actual original noisy R3 five-frame protocol, with no physical acquisition. The A upper is full-movie, not just an A witness. It does not prove the neighborhood contains ε=.02, nor that its radius, prefactor or Jp normalization persists across interacting critical family. The current fixed-drive original controls remain authoritative. Both physical conjugate-field/mass calibration and other protocols remain separate; Gate D remains not passed. This is a first rigorously ordered true weak neighborhood, useful because it is anchored at the actual frozen frame gap and actual interaction, and it identifies the precise remaining finite-drive continuation and scale-uniform gap.

## 5. Sharpen to the exact upper powers using higher-order finite differences

The preceding δ-loss can in fact be removed without assuming an L^p analytic continuation. Use actual r_ε analytic in L² and uniform fixed L^m real-parameter moments. Let s_n be its n-th derivative at 0 in L². For a fixed integer n≥1 and arbitrary integer M≥1, a standard one-sided finite difference on n+M nodes with rational weights w_j solving Σw_j j^k=n! 1_{k=n} for k=0,...,n+M−1 gives
    D_δ^{(n,M)}r = δ^−n Σ_j w_j r_{jδ},
    ||D_δ r−s_n||_2=O(δ^M),   ||D_δ r||_m=O(δ^−n).
The first follows from the convergent actual L² Taylor series, the second from true uniform real L^m moments. For any desired fixed p>2 choose m>p, let θ in (0,1) satisfy 1/p=θ/2+(1−θ)/m. Dyadic differences D_δ−D_{δ/2} have L² norm O(δ^M), L^m norm O(δ^−n), so by interpolation their L^p norms are O(δ^(θM−n(1−θ))). Choose M large enough for positive exponent. Dyadic differences are summable in L^p and converge to the same L² derivative. Thus every finite-order coefficient s_n belongs to every finite L^p, with constants depending on n,p,R.

For fixed p>2 and m>p, expand r through sufficiently large finite N. The remainder after N terms has L² norm O(|ε|^(N+1)) by true analytic response and uniform L^m norm O(1) because each coefficient now known in L^m. Interpolate to L^p, choose θ(N+1)≥2, conclude
    ||r_ε−1−ε s||_p=O(|ε|²).
All terms of orders 2,...,N are separately O(ε²) in L^p. This deduction uses only arbitrary finite moments and actual L² analyticity, no unproven complex L^p analyticity or a radius uniform with scale.

Now the same exact path product expansion is O(ε²) in every fixed L^p (use 2p moments of both factors), and the A parity cancellation yields full observed ||l_A−1||_p=O(ε²). Taking p=4 and inverse moment 2 in the KL inequality:
    **I_A(ε)=O_R(ε⁴).**
For B, simply use the L^4 first-order path expansion without evenness; l_B−1=O(ε) in L^4, inverse moment 2, giving I_B=O_R(ε²). Combining the strict actual lower coefficient,
    **I_B(ε)=Θ_R(ε²),  I_A(ε)/I_B(ε)=O_R(ε²).**
Neither a matching A lower g⁴ nor the fixed physical nonzero g=.02 or critical R-uniform amplitude/exponent is asserted. Earlier fixed-drive conditional R3 ordering [I_A up to45.446646,I_B from51.464739] μnat remains separate; the new theorem explains full-film suppression by physical symmetry in the true weak-drive limit, rather than substituting a weaker estimate of previously known fixed-g ordering.

Independent audit also rederived the stationary B contrast derivative directly under Girsanov, avoiding reliance on formal unbounded-generator conjugation. The score is s(X0)+M_h. Markov/Itô martingale identity for the two endpoint products gives the dynamic integral of <P_t f,V·grad P_{h−t}g>−<V·grad P_t f,P_{h−t}g>. Split V=j+grad s; the gradient term equals the integrated time derivative of E[s bar P_t f P_{h−t}g], canceling initial-density score exactly. Weighted divergence-free j leaves 2 J_h. Independent review of all A parity, moments, likelihood interpolation, exact O(ε⁴), and B numerical factor found no errors. This is a mathematical review, no new physical acquisition.
