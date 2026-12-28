# True physical high Gibbs: normalized three-point composite susceptibility locality on sufficiently thin safe shell

Mathematics-only. Actual nonGaussian high conditional μ at low x=0, scaled ψ=y/√R, V=R³, N=dim H, n=N/V, U=V[<ψ,H0ψ>/2+ũ∫ψ⁴/24], H0=(K+r)/R²≥c>0, ũ=u/R positive bounded. H symmetric sharp outer shell, fixed low external charges. Assume the stronger safe-shell criterion for a fixed p>3 (e.g. p=4),

    k_p=ũ(2p−1)n/(2c²)≤k0<1

uniformly. This can hold for sufficiently thin outer shell at physical ũ=1/3 and safe outer stiffness. Does NOT cover entire high band, actual low effective measure or active model. No physical samples.

## 1. General quadratic/cubic source Schatten-p closure

Normalized composites Z_a=∫e_a ψ², O_a=∫e_a ψ K'ψ, C_a=∫e_a ψ³, K'=K/R². Work real/imag separately, or complexification with bilinear covariance and transpose (not Hermitian transpose) in cumulant. For F one of these, let Φ_F solve −L_ψ Φ_F=V(F−EF), w_F=∇Φ_F=D^-1∇F, W_F=∇w_F symmetric, D=(−L+Hess U)/V. Quadratic w odd; cubic w even but mean0 as coefficient vector: translation covariance of source with low charge a implies its expectation supported at charge a, which lies outside H. Therefore all linear evaluation w_F(x) mean0.

Differentiated tensor equation D2 W_F = Hess F−ũ P M_{ψ w_F}P. Root's Schatten Trotter/Feynman-Kac contraction for tensor D2 gives

    M_p=(E Tr|W_F|^p/V)^(1/p)
       ≤ (E Tr|Hess F|^p/V)^(1/p)/(2c) + ũ n^(1/p)||ψ w_F||_p/(2c).

For quadratic Hess bounded op, normalized source O(1). For cubic Hess=6P M_{e_a ψ}P, normalized Schatten p source O(1): Schatten compression Jensen/ideal inequality bounds Tr|P M_f P|^p≤N∫|f|^p for p≥2 (factorization with |f|, trace Jensen; real/imag), pointwise ψ moments from high strong convex concentration. The actual scalar multiplication Poisson IBP and p-Poincare argument already proved by root yields

    ||ψ w_F||_{Lp(μ×space)}≤(2p−1)n^(1−1/p) M_p/c.

Indeed source mean0 is the only use of oddness in that argument; cubic mean0 just proved. Hence M_p, spatial ||w_F||p, ||ψw_F||p all uniformly bounded by absorbing k_p. Boundary evaluation vector for any thin Fourier set rank b has norm²=b; same p-Poincare and trace Jensen yields

    ||P_B w_F||p + ||ψ P_B w_F||p ≤ C (b/V)^(1/2−1/p).

This pays all Poisson gradient boundary components for these sources. Finite R smoothness/domain by positive conditional convexity and polynomial flow derivatives/localization. No uncontrolled uniform derivative constants used.

## 2. Strong shift convergence, including differentiated Poisson gradient

S_a=P M_{e_a}P, Q=I−P. For base F0 and charge family F_a above, ∇F_a−S_a∇F0 small in L²: exact zero for Z, O(1/R) for O from K' commutator; C defect 3P M_a Qψ² is O((b/V)^1/2) because boundary nonzero charges of ψ² each actual Var≤C/V by BL, b=O(R²). The exact resolvent difference

    D(w_a−S_a w0) = (∇F_a−S_a∇F0) − [D,S_a]w0.

Kinetic commutator O(R^-1), scalar generator commutes. Interaction [D,S_a]=(ũ/2)[P Mψ²P,S_a] with exact boundary form P M_a Q Mψ²P−P Mψ² Q M_aP. Second term small in L² by Hölder ||ψ² Q M_a w0||2≤||ψ||_{4p/(p−2)}² ||boundary w0||p=o(1), via above p-bound and ψ concentration.

First term only needs boundary Fourier coefficients of ψ² w0 (Q modes that enter H after shift, O(R²) of them, nonzero charges). This is not just assumed: for nonzero k in this set, H_k=∫e_{−k} ψ² w0 has mean0 by translation invariance (w0 transforms as field, including cubic F0). Its gradient

    ∇ H_k = 2P M_{e_{−k}} ψ w0 + W0^T P M_{e_{−k}} ψ².

For all b boundary charges at once, BL gives E||P_B(ψ²w0)||²≤(cV)^−1 E||P_B∇(ψ²w0)||_HS². First derivative term is ≤C b E∫ψ²w0². For second set A=P_B M_{ψ²} P_H, q by 1/2=1/q+1/p. Schatten Hölder and expectation Hölder:

    E||A W0||_HS² ≤ (E||A||_{S_q}^q)^{2/q}(E||W0||_{S_p}^p)^{2/p}
                     ≤ C b^{2/q} V^{2/p}.

Indeed AA*≤P_B M_{ψ⁴}P_B and trace Jensen gives Tr(AA*)^{q/2}≤b∫|ψ|^{2q}; actual ψ moments uniform. Thus boundary norm² ≤ C[b/V+(b/V)^(1−2/p)]→0 for any p>2. This sharper rank estimate avoids using W operator norm. It was suggested by the root independently and checked here. Thus *strong* [D,S_a]w0=o(1) in true L², not only particular bilinear form. Consequently

    ||w_a−S_a w0||_D=o(1),
    V^-1 E||W_a−S_a W0||_F²=o(1).

S_a w0 is phase shifted w0 minus leaked boundary; the latter spatial Lp small. Interpolation L² and uniform Lp gives w_a−e_a w0=o(1) spatial Lq0 for every 2≤q0<p; choose q0 with 1/q0+2/p<1 when p>3. Normalized matrix Schatten interpolation with uniform S_p gives W_a−S_a W0=o(1) in S3 (or any exponent<p). As W_a and W0 symmetric in real basis complexification and S_a^T=S_a, transposition also gives W_a−W0 S_a=o(1) in S3. Therefore can commute fixed shifts through these particular Poisson Hessians in normalized S3; no global operator locality assumed. More than one observable type (Z,O,C) same proof individually. Exact sharp cutoff kept.

## 3. Symmetric exact normalized third cumulant formula

For any smooth normalized F,G,C, let actual w_i=D^-1∇i, W_i=∇w_i. Differentiate HS covariance in potential direction U+VtC. This gives

    V² cum(F,G,C)=E[Hess F(w_G,w_C)+Hess C(w_G,w_F)]
                  +E[∇F·W_Gw_C+∇C·W_G w_F].

Contract tensor equation for W_G with w_F⊗w_C, integrate true Gibbs by parts, use product rule for −L/V as in mass proof. Result exact symmetric identity

    V² cum(F,G,C)=Σ_cyclic E[Hess F(w_G,w_C)]
       −ũ E∫ψ w_F w_G w_C + (2/V) E Tr(W_F W_G W_C).

The trace orientation from tensor contraction is immaterial since W_i symmetric, Tr cycle invariant and transpose reverses. No Gaussian expansion. This includes physical interactions in all w,W; for polynomial cubic perturbations small neighborhood can be stabilized by existing quartic and finite R strong convexity. Uniform spatial Lp (p>3), actual ψ moments of every fixed order, and normalized Schatten3 already bound each term for F=O or Z, G,C cubic; Hess quadratic bounded, Hess cubic multiplication ψ times phase. Thus normalized true high three-point susceptibility bounded on this shell.

## 4. Actual locality of this susceptibility

For fixed charges a,b,d with a+b+d=0, compare symmetric formula to zero charges with same observable types. All w_a≈e_a w0 spatial Lq0 with 1/q0+2/p<1; phase products cancel. For cubic Hess of C_a explicit 6P M_{e_aψ}P, local scalar integral and phase sum0, error o(1) by Hölder. For quadratic O_a Hess =P(M_a K'+K'M_a)P; moved through shifted w using K' bounded on slightly enlarged band and [K',M_b]=O(1/R), source charge fixed. Thus all Hess bilinear terms converge in difference, and quartic ψ product likewise.

Trace term normalized: replace W_{F,a} by S_a W_F0, etc., errors o(1) by normalized S3 Hölder in matrices and expectation. Commute S_b,S_d past W_F0,W_G0 using symmetric shift estimate (available for each type and each fixed shift), errors again o(1). S_a S_b S_d−I on H is boundary finite-rank O(R²) since total charge0; its normalized Schatten q norm→0 for finite q. Choose 1/q+3/p=1 to bound remaining trace difference with uniform normalized S_p. Operator norms shifts≤1. Thus

    V² [cum(O_a,C_b,C_d)−cum(O0,C0,C0)]→0

(and replacing O by Z), exact physical conditional Gibbs on sufficiently thin safe high shell. Combined with prior 2pt result this pays extracted M+N quadratic gradient tensor locality at actual physical scaling for that shell, both normalized susceptibilities retained. It does not pay χ_rem Poisson source curvature, full high band after conditional shell elimination, actual finite-h memory or active stationary difference. No claim fixed-drive critical Jp or Gate D. No new samples.
