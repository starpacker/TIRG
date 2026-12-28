# 原实际 A 在 R3 可见条件概率流非零：true tail 次阶平面 circulation exact obstruction

范围：实际固定物理 g,H,r,u>0 的 continuous finite Fourier Galerkin，R3，原 A 三复模、原噪声和观测数。使用 root true stationary log-tail Kato barrier 及前述 conditional Laplace（不是 Gaussian or readout-only p）；无新增物理采样、确认、Phase04。给 actual A 可见条件流非零（充分短帧距实际方向可辨）；R4/5、固定 h=.004 及统一 RG 指数仍未证。

## 1. Why unknown O(t) stationary tail remains insufficient in generic direction

From actual tail logρ(X)=−U4(X)−U2(X)+χ3(X)+χ2(X)+O(||X||), fix visible te, hidden y. Unique quartic minimizer x_*(e)=e+y_*(e), G_h=0, H_hh>0. True conditional y=t y*+z, z→z0=H_hh^-1 d_h in all Lp, d=∇χ3 at x*. Actual marginal
 logρ_O(te)=−t⁴Q(x*)+t³χ3(x*)+t²[χ2−U2+½d_h·H_hh^-1d_h]+O(t).
A camera fixed by internal R, x* fixed by uniqueness; χ3 odd under R, visible B2_o and d_o zero at x*. Thus t² conditional current term vanishes. General next t conditional drift needs t² H_oh(E z−z0) to o(t), which the O(t) remainder cannot guarantee. It is important NOT to infer ∇logρ derivatives or 1/t hidden shift from this sandwich.

## 2. Exact hidden-flat visible two-plane in actual R3

Original A cosine modes a=(1,0,0), b=(1,1,0), c=(1,2,0), cos/sin normalization E_q=√2 cos(q·r); choose visible e=s E_b+t0 E_c with all other modes0 (t0 not large amplitude t). For R3 every hidden Fourier component of P e³ vanishes: triple all positive x=3,y≥3 outside sphere; same sign combinations with two positives one negative have y=1,2 or 2b−c=a visible, 2c−b=(1,3,0) outside |k|>3; conjugates same. No nonplanar/imaginary Fourier term generated. Thus G_h(e)=0 **on whole plane**, x_*(e)=e and H_ho w=0 for any tangent w on plane. This exact property evades generic hidden mean error and remains true for arbitrary cosine amplitudes/signs. In R4/5 2c−b retained hidden, so do not extend plane argument.

Suppose actual projected conditional current c_A(x)=0 identically (or a.e.). True conditional b_o(x)=E[b_o|x] continuous for x compact using actual smooth density and polynomial tail domination; marginal logρ_O weak gradient=b_o then C¹, equality everywhere. This justifies restriction to codimension4 slice; we do NOT restrict a distributional limit to a submanifold without this assumption.

On slice, χ3(e)=0,d_o=0 by internal R. Uniform conditional concentration z→z0=H_hh^-1 d_h. For any slice tangent w, H_ho w=0 exactly, so
 〈w,b_cond(te)〉=−t³〈w,G(e)〉
   +t〈w,DB2(e) z0−½D²G(e)[z0,z0]−∇U2(e)〉+o(t).
Here physical B2_o(e)=0 by R parity, H_oh hidden error identically drops in this tangential direction, and t³ cubic Taylor remainder O(1) via bounded z moments. No next hidden shift assumption.

Uniform log tail on slice implies
 [logρ_O(te)+t⁴Q(e)]/t² → χ2(e)−U2(e)+½ d_h·H_hh^-1 d_h.
By actual projected null assumption, tangential gradient of left equals above drift divided by t plus t² G term, converges uniformly (true conditional moments) or distributions *within slice* to coefficient. Since D²G(e)[z,z]·w=zᵀ(DH_hh(e)[w]) z by quartic third derivative symmetry, must have exact one-form equality on slice:
 **β_T(e)[w]=〈w,DB2(e) z0〉−½ z0ᵀ DH_hh(e)[w] z0 = d_T Φ(e)[w],**
 Φ(e)=χ2(e)+½ d_h·H_hh^-1d_h.
This is a necessary condition for actual A projected current identically zero. Φ homogeneous degree2; d_TΦ degree1. Physical χ3 C³ and χ2 C² on annuli already proven. No derivatives of O(t) log tail invoked.

Under spatial translation chosen to flip E_b and fix E_c (b,c independent lattice, solve phase conditions), physical operators and quartic transport equivariant; Φ(s,1) even in s. If β=dΦ, b-component β_b(s,1)=∂sΦ(s,1)=L s+o(s). Euler homogeneity β_c(s,1)=2Φ(s,1)−sβ_b(s,1)=2Φ(0,1)+o(s²), because Φ(s,1)=Φ(0,1)+Ls²/2+o(s²). Therefore **s² Taylor coefficient of β_c(s,1) must be zero**. We can compute this coefficient using χ3 only, eliminating unknown χ2 and no need numerical integration of full loop.

## 3. Exact transport third-derivative calculation at pure E_c ray

At e=E_c, 3c outside R3, true quartic G(e)=α e, α=u/4; H=D²Q(e)=u/2 P E_c²P. Use unit g=u=1 for algebra; general z0 scales g/u and one-form β scales g²/u. Real cosine Fourier dictionaries exact rational+√2. Planar inversion and internal R symmetry: R-even cosine modes x odd comprise6 (a,b,c with y signs and (3,0)); R-odd cosine modes x even comprise9 including zero. Nonplanar and sine excluded by translation/inversion invariance for d; H, C and T needed in these blocks. H couples ±2c; H E_b=u E_b/2 (no retained ±2c shift).

Let d=∇χ3(e), C=D²χ3(e), T=D³χ3(e). Transport G·d=B·G differentiating once with χ3 homogeneous3:
 (H+2α I)d=HB+α DBᵀ e.
Twice:
 H C+C H+α C = α D²B·e + sym(DB·H)+(B−d)·D²G.
For C, only odd-even block required and H>0. All exact. For third derivative in directions (i,b,b), radial D⁴χ3 term is zero because third derivative homogeneous degree0. This does NOT assume χ3 C⁴: rigorously expand G(e+δ)=α(e+δ)+(H−α I)δ+O(δ²), use α(e+δ)·∇χ3(e+δ)=3αχ3(e+δ) exact Euler; remaining factor vanishes at δ0 so order3 Taylor only requires χ3 C³. Comparing cubic coefficient yields
 (H+2 H_b I) T_bb = R_bb
where H_b=u/2, and
 R_i = (B−d)·D³G[i,b,b] + DB i·D²G[b,b] +2 DB b·D²G[i,b]
       +2 D²B[i,b]·H b +D²B[b,b]·H i
       −2 Cb·D²G[i,b] −Ci·D²G[b,b].
D²G[i,j]=u P e i j; D³G[i,j,k]=u P i j k; D²B[i,j]=2gP∇i·∇j. All coefficients by exact Fourier integration. H positivity guarantees unique Sylvester/vector solve.

Now set e(s)=E_c+s E_b. Odd hidden Hess H(s)=H0+s H1+s² H2, H1=D H[b], H2=½D²H[b,b]. Hidden d(s)=d+s Cb+s² Tbb/2+o(s²). Hence
 z0(s)=z0+s z1+s² z2+o(s²),
 z0=H0^-1 d,
 z1=H0^-1(Cb−H1 z0),
 z2=H0^-1(Tbb/2−H1 z1−H2 z0).
β_c(s,1)=B0 z(s)+s B1 z(s)−½ z(s)^T(T0+s T1) z(s), B0=e_c^T DB(e), B1=e_c^T D²B[b,·], T0=DH[e_c], T1=D²H[b,e_c]. Its s² coefficient exactly
 B0 z2+B1 z1−z0ᵀ T0 z2−½ z1ᵀ T0 z1−z0ᵀ T1 z1.

Exact code result (unit g=u=1):
 d only zero-mode 45/2;
 Cb only (0,−1,0) cosine 126√2/5;
 Tbb has (-2,-2,0) cos249√2/7,(0,-2,0) cos−78√2/35,zero −3/5;
 z0 zero-mode45;
 z1 (0,−1,0) cos27√2/5;
 z2 (-2,-2,0) cos536√2/35,(0,-2,0) cos−107√2/7,zero −282/5.
 β_c(s,1)=−2025/2 + **(54216/25) s²**+o(s²).
Nonzero 2168.64 coefficient times physical g²/u contradicts necessary zero. Thus actual A conditional projected current c_A is strictly nonzero at R3 for physical g≠0. It is genuinely actual finite-drive stationary result; no Gaussian weak-response transfer or artificial p readout. Coefficient check by independent deterministic actual quartic ODE (nominal only) at s=.1/.05/.025 trends 2135.4851/2160.3564/2166.5694 toward exact2168.64. Full closed-loop ODE quadrature nominal +259.018; not used for proof. Exact polynomial coefficient suffices, no certified ODE integration needed.

## 4. Original actual noisy A short-gap consequence and limits

Same Gaussian detector argument as actual B prior report: finite signed current measure ρ_O c_A nonzero; Gaussian convolution on observed coordinates injective. For n=5 at h=0, C=Σ(i−2)Y_i and \bar Y mean, independent C covariance10Γ. Exact weak contrast derivative pairs with bounded reversal-odd test f(ξ·\bar Y) sin(η·C) (f=sin/cos) via 20 exp(−10 ηᵀΓη/2) η·E[c_A(O) f(ξ·\bar Y)], nonzero for suitable ξ,η. Actual finite-R drift/Fisher moments allow weak derivative on bounded smooth factors. Pinsker gives liminf I_A(h)/h²>0 for sufficiently short gaps (mathematical family). This establishes both original A/B visible conditional nonzero and actual sufficiently-short-window positivity at R3. It does not quantify threshold or original h=.004; large-tail nonzero may be extremely rare, no uniform scale. R4/5 slice hidden flatness fails and requires different proof. No θ or Gate D claim.
