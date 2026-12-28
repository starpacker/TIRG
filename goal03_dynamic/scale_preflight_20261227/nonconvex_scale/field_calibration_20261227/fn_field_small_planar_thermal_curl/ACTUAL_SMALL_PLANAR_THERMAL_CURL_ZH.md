# 真相互作用薄高壳的非零低背景 thermal curl：small planar amplitude 的 uniform 扩展

独立审核 tirg_low_high_schur_thermal_curl/REPORT_ZH.md 与 tirg_actual_thin_shell_thermal_curl/REPORT_ZH.md：真实 clamped passive instantaneous Schur anti-curl signs、x=0 Witten trial 2/a covariance、thermal Hess 系数 −ũ/4 与 ũ²/72 均正确。这里把真正非高斯条件 Gibbs 的局部 tensor cancellation 延伸至一类 **非零低背景**，不是 actual active full conditional transfer，也不是 full fixed-h Q dynamics。零新增物理积分。

## 0. Precise physical setting

V=R³, normalized ψ (here high y), U(x,y)=½〈y,A y〉+ũ∫(x+y)^4/24 + terms independent y. Exact original physical sphere, H outer safe thin shell, c≤A≤C, ||A−aI||≤δ_K, a≥c, n=N_H/V≈R^-1/2, δ_K=O(n). ũ≥0 bounded (original 1/3). Shell chosen mathematical decomposition only.
Let actual fixed low background x have Fourier support in a fixed finite planar set in xy, ||x||∞≤C√n. External real fixed low test directions e_i,e_j,e_k likewise planar and finite charges. For all sufficiently large R, pure x³, e_j x², e_j e_k x have support outside H, hence their projection to H exactly zero. This is a subclass of low backgrounds, does not assume arbitrary true low field satisfies it. Gibbs ν_x(dy)∝exp[-V U(x,y)]dy has Hess≥c independent x. Translation in z remains exact; its field mean and source-covariant Poisson vector means therefore supported in high planar shell. Count N_parallel=O(R² n+R)=O(R^{3/2})=O(n^-3) by elementary annular lattice count.

## 1. Actual conditional field mean and fixed L6

By strong convexity, centered y at each spatial point has subGaussian moments O(√n), variance ≤n/c. Denote m=Eν_x y, z=y−m, v(s)=E z²≤Cn, t_3(s)=E z³≤Cn^{3/2}. Exact Gibbs mean equation
 A m+(ũ/6)P_H[(x+m)^3+3(x+m)v+t_3]=0.
P_H x³=0; pair with m, using pointwise m[(x+m)^3−x³]≥m⁴/4, gives
 c||m||₂²+(ũ/24)||m||₄⁴
 ≤C[n||m||₂²+(n||x||₂+n^{3/2})||m||₂].
For thin n absorb first RHS (ũ bounded), hence
 **||m||₂≤C n(||x||∞+√n)=O(n^{3/2}).**
Planar count (not full 3D count) now implies ||m||_p≤C N_parallel^{1/2−1/p}||m||₂ by L²→∞ and interpolation. In particular ||m||∞=O(1), ||m||₄=O(n^{3/4}), ||m||₆=O(√n). Centered y fluctuations all p pointwise O(√n); therefore
 E||y||₆⁶=O(n³), E||M_i y||₆⁶=O(n³), M_i=P_H e_i P_H.
For second conclusion, centered evaluation vector of M_i has length≤C√N_H (bounded e_i), hence conditional BL at each spatial point; mean M_i m remains planar, L²≤C||m||₂, same Nikolskii. These are spatial+probability Lp, not field sup.

## 2. Quadratic covariance off zero, leading fully symmetric tensor

For Z_i=∫e_i y², true Witten vector w_i=∇(−L_phys^ν)^−1 Z_i solves D_1 w_i=2M_i y. Trial a^-1 M_i y. Exact
 D_1(M_i y)=(M_i A + A M_i)y+(ũ/6)M_i P_H (x+y)^3+(ũ/2)P_H((x+y)^2 M_i y).
The linear source error O(δ_K √n) and last two terms L²(ν×space) O(n^{3/2}) by just established L6 and x bound. Hence coercive inverse
 ||w_i−a^-1 M_i y||_{L²(ν)}≤C(δ_K+n)√n=O(n^{3/2}).
In particular mean vector ||Ew_i||₂=O(n^{3/2}), important below.
Real fixed directions i,j:
 V Covν(Z_i,Z_j)=E〈w_i,2M_j y〉=(2/a)E〈M_i y,M_j y〉+O(n²).
M_i y=P_H e_i y. The difference of inner product from ∫ e_i e_j y² is exactly −〈(I−P_H)e_i y,(I−P_H)e_j y〉. Each lost boundary amplitude expected squared norm≤C(R^-1+n³): BL centered covariance matrix≤(Vc)^−1I, fixed-charge boundary rank O(R²), plus full mean power O(n³). Product Cauchy therefore O(R^-1+n³), rather than sqrt(n/R). Translation invariance in xy not assumed. Thus
 **V Covν(Z_i,Z_j)=(2/a)E∫ e_i e_j y²+O(n²+R^-1).**
Also Z_{jk}=∫ e_j e_k y² allowed fixed product direction (finite charges).

## 3. Actual cubic mean gradient source small via synchronous comparison

We need third cumulant with F=Z_i, G=U_j=∂_j U, C=U_k. Let g_j=∇_H U_j=(ũ/2)P_H[e_j(x+y)^2]. Pure e_j x² excluded. At x=0 true ν_0 translation invariant, E y_0² constant and mean zero, hence Eg_j(0)=0. To estimate Eg_j(x) quantitatively, couple clamped strongly convex passive processes y_x,y_0 by same Brownian noise in normalized physical time (mathematical exact stationary coupling, no simulation). Uniform monotonic drift, frozen x, gives
 RMS||y_x−y_0||₂ ≤ c^-1 ||b_x(y_0)−b_0(y_0)||_{L²(ν_0)}.
Force difference pure x³ projected out, remaining 3x y_0² +3x² y_0: L² bound O(M n+M²√n)=O(n^{3/2}), M=||x||∞. Such stationary coupling exists by strong contraction/tightness; inequality follows distance Gronwall (or energy Young).
For centered z_x=y_x−m,z_0=y_0, RMS coupled L² difference same O(n^{3/2}). Pointwise variances bounded Cn, thus
 ||E z_x²−E z_0²||_{L²(space)}
 ≤ C√n (E||z_x−z_0||₂²)^1/2=O(n²).
E y_x²=E z_x²+m²; ||m²||₂≤O(n^{3/2}), ||x m||₂=O(n²), constant E y0² projected out after fixed low e_j. Therefore
 **||Eg_j||₂=O(n^{3/2}).**
This estimate does not assume translation in xy at x≠0; planar mean property enough.

## 4. Nonzero mean Witten Schatten bootstrap (p=3,4)

Use actual safe-shell Witten equation and notation M_p=(E Tr|∇_y w|^p/V)^{1/p}; Z_p=V^-1/2||∇_y w(s)||_{L^p(ν×space)}≤ n^(1/2−1/p)M_p. Set w̄=Eν w, \tilde w=w−w̄. True strong-convex Lp Poincare applied pointwise centered gives
 ||\tilde w||_p≤C n^(1/2−1/p) M_p.
For field f=x+y with centered y−m, earlier linear multiplication inequality applies to centered linear functional (its Poisson gradient bound unchanged). Since ||x+m||∞=O(1), get X_p=||f w||_p≤C Y_p+C√n Z_p, Y_p=||w||_p. This is weaker than zero-background X_p/√n but sufficient.
Tensor Witten differentiated equation now source ∇g−ũ P_H M_{f w}P_H; left/right positive Hessian gives contraction e^-2ct, compression trace Jensen gives
 M_p≤G_p/(2c)+C n^(1/p) X_p.
For quadratic g=∇Z_i, G_p=O(n^(1/p)); for U_j, Hess U_j has low multiplier ũ e_j f and G_p≤C n^(1/p)||f||_p=O(n^(1/p+1/2)) for p=3,4 by §1.

### Quadratic source

Already ||w̄||₂=O(n^{3/2}); source equivariance in z (x and e_i planar) implies w̄ planar; thus Y_p≤C (n^(1/2−1/p) M_p +n^(3/p)), for p=3,4. Plugging X_p bound into M_p bootstrap, absorb C√n M_p; get M_p=O(n^(1/p)), Y_p=O(√n), both p.

### Cubic source U_j

Mean equation of exact D_1 w=g:
 [A+(ũ/2)P_H M_{E f²}P_H] w̄
 = E g − (ũ/2)P_H E[(f²−E f²) \tilde w].
Left ≥cI. Pointwise Var(f²)≤C[n(x+m)²+n²]≤Cn because centered y subGaussian and ||x+m||∞=O(1). Cauchy pointwise then space L²:
 ||w̄||₂≤C(n^{3/2}+√n||\tilde w||_{L²})≤C(n^{3/2}+n^(1−1/p)M_p).
Equivariant mean again planar, N_parallel=O(n^-3), so
 p=3: Y_3≤C(n+n^(1/6) M_3),
 p=4: Y_4≤C(n^{3/4}+M_4).
Weighted multiplication X_p≤C Y_p+C√n Z_p. Thus bootstrap absorbs C n^1/2 M3 and C n^1/4 M4, respectively, at thin n. With G3=O(n^5/6), G4=O(n^3/4):
 **M3_C=O(n^5/6), Y3_C=O(n); M4_C=O(n^3/4), Y4_C=O(n^3/4).**
Finite R actual smooth form/Poisson identities and tails legitimize gradients/traces before uniform estimates; no assumption w pointwise mean zero used.

## 5. True nonzero-background third cumulant closure and thermal curl

Use true symmetric cumulant identity (normalized V):
 V² cum(F,G,C)=Σcyc E[Hess F(w_G,w_C)]−ũ E∫ f w_F w_G w_C +(2/V)E Tr(W_F W_G W_C).
For F=Z_i, G=U_j,C=U_k, Hess F bounded, Hess U_j multiplier ũ e_j f, U''' multiplier ũ f (not y alone). Price first quadratic Hess via Y3_C²=O(n²); the two cubic Hess using ||f||3 Y3_Q Y3_C=O(√n √n n)=O(n²); U''' term via ||f||4 Y4_Q Y4_C²=O(n^{5/2}); trace by M3_Q M3_C²=O(n²). Thus
 **V² cumν_x(Z_i,U_j,U_k)=O(n²)**
throughout prescribed small planar backgrounds. No Gaussian substitution, x=0 parity not needed.

E_i=Z_i/2 purely high. Exact ∂_{jk} W_i(x), W_i=Eν_x E_i:
 −V Cov(E_i,U_jk)+V²cum(E_i,U_j,U_k).
Here U_jk=const+(ũ/2)∫e_j e_k(x+y)²; cross x y projection zero by support; covariance constant terms zero, leaving quadratic covariance from §2. Therefore
 **∂_{jk} W_i(x)=−(ũ/(2a)) Eν_x∫ e_i e_j e_k y²+O(n²+R^-1)**.
Leading tensor fully symmetric in i,j,k at each x, even though conditional law not translation invariant in xy. Thus
 ∂_k(∂_i W_j−∂_j W_i)(x)=O(n²+R^-1)
uniform along any straight small planar background segment with these fixed support directions. At zero background curl itself zero (high inversion); integration over fixed-dimensional x gives
 **∂_i W_j(x)−∂_j W_i(x)=O((n²+R^-1)||x||)**
for ||x||∞≤C√n. This is actual nonzero small-background thermal curl bound, relative O(R^-1/2) vs natural n||x|| scale when n≈R^-1/2. Through exact clamped passive instantaneous cross identity, leading conditional anti-Schur cancels throughout this class.

## 6. Scope limitations

Planar support and shrinking amplitude essential to this proof (mean mode count and mean Lp estimates); do not infer true full low field satisfies either. Other low modes fixed zero, derivative directions in same finite planar class. No actual active conditional equality to ν_x. Full Q=−Q L Q includes low derivatives and time memory; root's true R* transport and residual G/d current remain. Sequential shell elimination changes conditional potential and effective interactions; no indefinite RG bootstrap from this theorem. Thus this is a rigorous local nonzero-background partial, not Gate D, fixed h mixed movie sign, or full pure J² elimination.

No physical integrations.
