# True same-arm low-history filter: all fixed conditional central moments from contraction and concavity

Original actual fixed-drive M1, one actual forward stationary sign arm. Mathematical split into retained low history L and safe high H of real dimension n=n_H, engineering noise sqrt2. Assume actual pointwise high drift contraction at fixed observed L,
    (y−z)·[b_H(L,y)−b_H(L,z)] ≤ −Λ |y−z|², Λ≥c R².
This is the same already proven safe thin outer-shell assumption (including its mass envelope, not arbitrary critical low sector). Every law below is the true same-sign posterior given full continuous low physical history ℒ_t, not a clamped Gibbs or Gaussian conditional. No new physics.

## 1. Concave infimum loss and true observation dissipation

For p=2k even integer, η>0, let f_z(H)=(|H−z|²+η)^(p/2), z=z_p,η(π)=argmin_z π f_z, V=π f_z. Strict positive Hessian in z (≥p η^(p/2−1)I) gives unique optimizer even for a degenerate posterior; f_z is a finite polynomial in H,z. The functional V(π)=inf_z π f_z is concave in posterior. True optimizer condition
    π[(|H−z|²+η)^(p/2−1)(H−z)]=0.
For fixed z the actual KS equation is
    dπ f_z=π L_H f_z dt + k_t(z)·dI,
    k_t(z)=Covπ(f_z,b_L)/sqrt2,
with actual independent engineering low/high noises and normalized low innovation I. Since the finitely many moment coefficients are semimartingales, z_t is a smooth function locally on their domain by implicit derivative and uniform positive Hessian. Put Hess_z H_z=∂²_z π f_z, G_z=∂_z k_t (dimension n×dimL). Differentiating ∂_z π f_z=0 in the martingale coefficient gives dz diffusion −H_z^-1 G_z. Itô-Wentzell envelope then exactly
    dV = [π L_H f_z − (1/2)Tr(G_z^T H_z^-1 G_z)]dt + k_t(z)·dI .
The ordinary gradient-in-z term vanishes, optimizer quadratic variation contributes +1/2, cross-innovation contributes −1 times same trace. Thus observation can only REDUCE this optimal convex loss, irrespective of actual non-Gaussian posterior or nonlinear b_L. This is stronger than blindly assuming high conditional law strongly log-concave, and does not use a future observed path.

For localized processes the finite-moment equations and stochastic implicit derivative are standard finite-dimensional Itô. Finite-R polynomial moments and conditional Jensen bound all source/gradient moments; z is bounded in each p-th conditional moment by comparing objective with z=0 and Jensen. For η>0 the inverse Hessian bound is deterministic, so local stochastic terms can be sent to finite horizon by square integrability, or Fatou on the nonnegative dissipative integrals. Full stationary infinite-past filter follows from two-sided true stationary process and monotone conditional expectations; all finite polynomial moments available at fixed R. No positivity or regularity of π density needed.

## 2. Actual high contraction pays every fixed central moment

Stationary drift of f_z: subtract b_H(L,z) inside optimizer condition, then use true same-L contraction. Write q=|H−z|²+η. Gradient_H f=p q^(p/2−1)(H−z); Δ_H f=p n q^(p/2−1)+p(p−2)|H−z|² q^(p/2−2)≤p(n+p−2)q^(p/2−1). Hence
    π L_H f_z ≤ −pΛ V + p(n+p−2+Λη) π q^(p/2−1)
             ≤ −pΛ V + p(n+p−2+Λη) V^(1−2/p).
At true stationary filter E V constant, use Jensen (concavity exponent):
    Λ E V + (1/(2p)) E Tr(G_z^T H_z^-1 G_z)
      ≤ (n+p−2+Λη) (E V)^(1−2/p).
Therefore
    **E V_p ≤ [(n+p−2)/Λ]^(p/2).**
Here V_p=inf_z π|H−z|^p, η↓0. Since V_p≤V_{p,η}, estimate directly; limit exists by uniform comparison and minimizing previous z. For p=2 this exactly recovers actual trace bound n/Λ with optimal z=m=πH. For conditional physical mean m, Jensen |m−z|^p≤π|H−z|^p and (a+b)^p≤2^(p−1)(a^p+b^p) give
    **E π|H−m|^p ≤ 2^p [(n+p−2)/Λ]^(p/2).**
This is true high posterior central moment, not full high amplitude. In physical ψ=H/√R, divide by R^(p/2). For fixed-proportional high n=O(R³), engineering moments scale O(R^(p/2)); for fixed-width safe outer band n=O(R²), engineering central moments O(1), physical O(R^-p/2). For mathematical buffer width R^ε, engineering O(R^(εp/2)); outer centered moments no assumption of actual conditioned mean small. This uses low HISTORY including actual filtering, not just instantaneous outside modes.

Observation gain also gets a real higher-center penalty: G_z=−p Covπ(q^(p/2−1)(H−z),b_L)/sqrt2 and H_z≤p(p−1)π q^(p/2−1) I. Therefore
    E ||Covπ(q^(p/2−1)(H−z),b_L)||HS² / [π q^(p/2−1)]
       ≤ 4(p−1)(n+p−2+Λη)(E V)^(1−2/p)
from the stationary inequality. Regularized formula valid η>0; taking η↓0 in the gain requires conditional minimizer convergence (unique except degenerate point posterior, use zero numerator on such event) and Fatou. This controls a genuine odd centered nonlinear hidden source, not every tensor covariance. For p2 exact trace/gain identity sharper constant with ΛEV retained. No sign or bound on anisotropic commutator inferred.

## 3. Bounded movie marks and weighted centered quadratic source

For bounded actual same-arm low-history mark u_t, |u|≤1, E u²≤Cp_B² (actual posterior mark under stated mixture conversion), let A_q=π|H−m|^q. Jensen plus previous all-p bound for pq even yields E A_q^k≤C_{q,k}(n/Λ)^(qk/2) for fixed k (absorb n+p constants). Hölder:
    E[u² A_q] ≤ C_{q,k} p_B^{2(1−1/k)} (n/Λ)^(q/2).
If p_B has independently known finite-power lower, this gives p_B² R^{o(1)} times scale in the standard quantified sense: for every ε>0 choose fixed k depending on lower power, not on path or R. If no such lower bound, retain p_B^(2−2/k), not claim subpower. Same for actual second bounded mark v with J_B². By paired Cauchy, E[|uv| A_q]≤C p_B J_B R^{o(1)}(n/Λ)^(q/2) under both lower bounds. Integrate any deterministic nonnegative normalized fast kernel, bounds stationary and uniform in time. No illicit simultaneous nested-time Doob assertion.

For fixed Fourier multiplication/charge matrix M_i with op≤C, define centered quadratic h_i^c=(H−m)^T M_i(H−m). Actual conditional variance ≤π(h_i^c)²≤C A_4. Thus for thin n=O(R²):
    E[u² Varπ(h_i^c/R)] ≤ C p_B² R^(-2+o(1)),
    E[|uv| Varπ(h_i^c/R)] ≤ C p_B J_B R^(-2+o(1)).
This is an actual centered physical thin-band directional composite payment, no Frobenius rank penalty. For analytical broad high blocks n=O(R³), physical scale lacks this reduction. For unresolved ordinary h_i=H^TM_iH, exact centered decomposition is
    h_i−πh_i=2 m^T M_i(H−m)+[h_i^c−π h_i^c].
The first term covariance depends on true mean m and anisotropic central covariance matrix. Our bound does NOT imply fixed-direction conditional covariance ≤Λ^-1; only trace plus all norm moments (for arbitrary drift pointwise Euclidean contraction). For thin band E||m||² can still be O(R) by full field energy, and scalar central trace O1 cannot exclude mean-direction concentration. In original noisy cut there is also covariance of low-history conditional means between histories, not paid.

## 4. Interaction with actual rare-energy and boundary results

The root true projected cubic rare-weighted energy controls actual Πψ³ in normalized fast time, not unprojected pointwise L6; can use Cauchy against A_q or above bounded marks when concrete residual includes no extra field factors. Existing nested analytic moved-boundary average controls real interface energies with mark weights, but cannot automatically bound fixed physical outer boundary mean. If selecting mathematical high thin buffer, must verify the actual same-L contraction under that split, and not transfer its small variance to broad-H or noisy-cut conditioning. Actual high conditional central norm estimates alone do not fix signed cross-leg or effective Jp: need anisotropic mean-direction bound, actual drift-gain covariance in reached directions, and between-history mean covariance. No new data or full Gate D result.

## 5. Explicit actual outer-shell contraction audit and exact scope

The assumption in this note is not merely positive kinetic stiffness. It is available from the recovered collaborator proof `recovery_archives/collab_signed/TIRG_Phase03_signed/shell/theorem.md` for the original physical g_R=±.02√(3/R), u_R=R/3. For any full φ and increment v supported within a sufficiently thin outer shell (1−δ0)R≤|k|≤R, set ψ=φ/√R, D=∂_space/R, r̃=r_R/R², ũ=1/3, g̃=±.02√3. The exact projected Jacobian form is
    R^-2 <v,Db(φ)v> = −9||Dv||²−r̃||v||²−ũ/2||ψ v||²+18g̃∫ v Dψ·Dv.
Original projection disappears when pairing with its supported v; do NOT project the product ψ v back to cutoff. The archived zero-set-compatible integration by parts and explicit rational scalar certificate yield
    |∫ v Dψ·Dv| ≤ (3.66+oδ(1)) ||ψ v|| ||v||.
This is the nontrivial ingredient (ordinary direct Young on Δφ would not prove it); oδ→0 uniform over R and arbitrary field amplitudes, respecting actual sharp cutoff and support. Completing the square in ||ψ v|| loses at most 18² g̃²/(2ũ)*(3.66+o(1))²=7.81231392+o(1). Kinetic 9||Dv||²≥9(1−δ)²||v||². Thus if r̃≥−1 the margin tends to 9−1−7.81231392=.18768608, choose sufficiently small fixed δ0 to get .1. More generally liminf r̃>−1.18768608 permits smaller margin. No explicit usable δ0 supplied, and no independent verification of the critical mass condition by this report.

For same L, segment H_z+θ(H_y−H_z) has increment v=H_y−H_z supported in that shell (or any subset), even though full φ along segment can be arbitrary. Integrating the Jacobian quadratic form along segment proves global pointwise contraction Λ=.1R² for b_H(L,·), both physical drive signs. This applies also to sufficiently thin fixed-width outer buffer for large R. It does NOT follow for arbitrary broad high or rectangular nested region solely from K_H+r>0; if analytic split not within proven outer shell must prove contraction independently or retain this report only as a conditional theorem. True conditional filter proof uses this actual dynamical contraction, not clamped reversibility.
