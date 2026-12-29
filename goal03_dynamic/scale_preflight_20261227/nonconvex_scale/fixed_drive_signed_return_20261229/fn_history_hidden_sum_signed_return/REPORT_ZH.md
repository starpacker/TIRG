# 原 fixed-drive M1 隐藏 b+c 腿：实际两功率生成元的 rank-one 自返回有号消项

原 M1 物理参数 g=.02(R/3)^−1/2 (带实际 drive sign), u=R/3,K_p=9|p|², sharp physical cutoff, 原 B geometry e=(0,1,0), b=(1,1,0), c=(1,2,0). R3 retains b−c, excludes b+c；R≥4 sum leg retained. No new physical integrations; actual nonreversible stationary law ρ at fixed drive, not weak passive expansion. This is a projected-generator result for the actual two-power channel, and a precise limitation concerning full B conditional five-frame third-conditional covariance.

## 1. 精确 hidden sum leg rank-one forcing

Use normalized complex Fourier X_p, S_p=|X_p|². Actual native drift

 b_p=−(K_p+r)X_p−(u/6)(Pφ³)_p −9g Σ_{l+m=p} (l·m) X_l X_m +H δ_{p0}.

Let k=b+c=(2,3,0), k·c=8,k·b=5, T=Re(X_k bar X_b bar X_c). For R≥4, the two ordered pairs (k,−c),(−c,k) in b_p at p=b give +18g(k·c)X_k bar X_c. Similarly for p=c. Ito L S_i=2+2Re(bar X_i b_i) in the normalized D=1 convention. Consequently exact contribution of this single actual hidden vertex group on the two powers:

 L S_b = 288g T + rest_b,
 L S_c = 180g T + rest_c.

This is physical charge accounting, no cutoff smoothing, no assumption about ρ. In particular **L(5 S_b−8 S_c)** has no direct bare active k=b+c leg. It need not be small: quartic terms and other hidden active triads remain. For difference leg d=b−c=(0,−1,0), let T_d=Re(X_d X_c bar X_b), coefficients (−36g d·c,+36g d·b)=(72g,−36g); B observes its conjugate e. Hence the two leg vectors (8,5) and (2,−1) are linearly independent (det−18). No single nonzero linear power combination cancels both simultaneously; the visible leg nevertheless removable separately by actual camera derivative method.

For any differentiable instant function f(S_b,S_c), the same isolated term equals 36g T (8∂_b+5∂_c)f. Thus it annihilates any function of 5 S_b−8 S_c at that instant. This exact directional null space is NOT invariant under the complete L: applying L first can create dependence on the other power and hidden coords. No claim of semigroup invariance.

## 2. 有号自返回消项：actual stationary generator, no reversibility needed

Let actual stationary real Hilbert L²(ρ), L be the full true generator and L† its stationary reverse, so b†=−b+2∇logρ at D=1. Center f_b=S_b−Eρ S_b,f_c=S_c−Eρ S_c, unchanged raw power signs. Let P orthogonal projection onto their two-dimensional span (plus constants if desired), Q=I−P. Because actual ρ full support at finite R, the two centered powers linearly independent. Set H=QT; denote c_b=288g,c_c=180g. Forward and reverse residual columns exactly

 F_i=QL f_i=c_i H+r_i,
 G_i=QL† f_i=−c_i H+r_i†.

Reverse sign of bare drift is exact; all score gradient, diffusion and remaining drift are in r_i†. This is not identifying reverse score with a Gaussian approximation. Assume f_i∈Dom L∩Dom L†, e.g. the existing actual finite-R quartic tail and log-score polynomial regime; if this norm not established, retain equality on a smooth localization core instead of claiming finite residual. For actual Q generator compression, if these domain norms finite, L−(PLQ+QLP) is a bounded finite-rank perturbation with block diagonal dissipative operators, hence yields true Q contraction semigroup; z>0 compression resolvent R_z=(z−QLQ)^−1 exists, ||R_z||≤1/z (standard maximal dissipativity: bounded perturbation generation then dissipativity). The exact Feshbach formula gives effective matrix in the power span,

 P(z−L)^−1P = [z−PLP−PLQ R_z QLP]^-1,
 Σ_ij(z)=〈f_i,PLQ R_z QLP f_j〉=〈G_i,R_z F_j〉.

No Markov approximation to visible powers. Expand antisymmetric memory; term −c_i c_j〈H,R_z H〉 cancels exactly between ij and ji for every z, even if QLQ nonselfadjoint. Define F_⊥=c_c r_b−c_b r_c=QL(c_c f_b−c_b f_c) and G_⊥=c_c r_b†−c_b r_c†=QL†(c_c f_b−c_b f_c). Then

 **Σ_bc−Σ_cb = 〈H,R_z F_⊥〉+〈G_⊥,R_z H〉 +〈r_b†,R_z r_c〉−〈r_c†,R_z r_b〉.**

Identical signed identity in time domain with R_z replaced by exp(t QLQ), all t≥0 (not h→0). This cancels the hidden sum-leg pure self-return including arbitrarily many hidden internal interactions inside R_z, because coefficient outer product rank-one. It does NOT cancel interference with other physical forces, true reverse log-score, or direct PLP. The latter contains actual current. The symmetric rank-one term remains in the effective generator denominator and may affect propagation magnitude.

In particular on a real orthonormal basis of the same two-dimensional span let M(z)=z−PLP−Σ(z). For z>0 real, its inverse antisymmetric entry equals (M_21−M_12)/det M, exact 2×2 identity. Dissipativity gives Re M≥zI: for v in P use lifted x=v+R_z QLP v with Q(z−L)x=0, so 〈v,Mv〉=〈x,(z−L)x〉≥z||x||²≥z||v||². Thus singular values of M≥z, |det M|≥z². This is actual resolvent stability; not a relative upper at original time h, and no frequency inversion estimate supplied. It locates the only relevant hidden b+c *mixed* source in the low direction F_⊥,G_⊥ (proportional to 5 S_b−8 S_c) and remainder cross, rather than ||H||² alone. E.g. |sum-leg mixed terms|≤z^-1||H||(||F_⊥||+||G_⊥||), or seek actual signed stronger estimate of the same pair; h-fixed time kernel exact above.

The raw coefficient null relation and diagonal cancellation also hold if P is a conditional projection on visible instant B state (f_i measurable) provided its compressed resolvent is rigorously defined on appropriate form domain. For conditional P, Q removes E[T|B] exactly; no assertion E[T|B]=0. The explicit deterministic source from observed b,c into X_k is also P-measurable and removed by Q when computing Q L X_k, but other cubic/noise/current terms remain. Do not assume conditional Markov closure or a high-shell gap on k (fixed low charge as R grows).

## 3. 接 user's five-frame conditional covariance：不能直接推广瞬时 rank-one

Current exact label-posterior identity in collaborator task uses labels s,ε, U_t=E_t s,V_t=E_t sε, K_t=E_t[(s−U)(sε−V)(X−E_tX)] with X the actual noise-free movie; D^O is the prediction innovation. True finite h control is ∫ E[D^O K_t]=E[α k(L,M)(QO)LM] after weighted projection excluding stationary differences. Here QO is collaborator's α-weighted path projection, NOT Q of this Hilbert generator proof. Need keep separate.

Our exact diagonal cancellation is stronger than paying bare hidden high norm for a *linear two-power projected generator*. For a propagated arbitrary movie likelihood/power functional, the sum-leg action is 36g T [8∂_b+5∂_c]f, whose directional derivative is now a nonconstant conditional factor. At distinct observation cuts or labels these factors need not be proportional (observer propagation and Doob drift add their own source). Even if both physical arms use same T, diagonal memory product of two distinct state-dependent factors is not the scalar outer product above. Thus the actual K_t cross term cannot be set to zero merely from this rank-one identity. Legitimate route: at each fixed same-schedule conditional cut, isolate the common scalar linear low mode direction 5 S_b−8 S_c and pay the conditional prediction gradient residual outside that aligned subspace, including transfer through actual reverse/Doob score and low feedback. Existing visible-leg derivative bound pays only d=b−c; high-shell gap does not price k. Exact source-pair variance/tangent norm for this mixed channel needed under actual posterior weighting, not unconditional Gibbs nor Gaussian calculation. User's target entire critical family Jp dominance remains unproved.

This is a genuine source-specific signed cancellation in actual fixed-drive projected dynamics, not a proof of conditional K_t or Gate D. No new observations or dynamics.
