# True stationary log-tail global Lipschitz remainder and actual A projected next-order graph obstruction R3–6

范围：原实际有限 Fourier Galerkin 固定物理 g,H,r,u>0、原 A/B camera, no physical acquisitions, confirmation or Phase04. Root actual Kato tail sandwich and prior homogeneous transport χ3 C³,χ2 C² away origin. New global tail remainder regularity and conditional hidden next mean, and exact A nonzero projected current R3–6. This is actual nonperturbative stationary finite-R result, not frozen .004 finite lag or θ.

## 1. True log-tail remainder is globally Lipschitz, no χ1 transport needed

Use smooth compact splice of V=U−χ3−χ2 (C² globally, homogeneous outside; χ3 C³ there). Root Kato gives R(X)=logρ(X)+V(X)=O(1+||X||). True stationary equation
 ΔR+|∇R|²+a·∇R+r=0, a=−(2∇V+b), r=L*e^-V/e^-V.
a=−G+O(t²), DG=Hess Q≥c_R t² I, Da=−DG+O(t), so for all x,y:
 (a(x)−a(y))·(x−y)≤[C−c(|x|²+|y|²)]|x−y|²,
 a(x)·x≤C−c|x|⁴.
First follows integral Hess on segment, ∫||y+s(x−y)||² ds≥(|x|²+|y|²)/6, absorb O(t) in t². Constants finite R, no uniform claim. Root exact degree5/4 cancellation in r leaves finite sum homogeneous C¹ terms of degree≤3 (derivatives available χ3 C³,χ2 C²) and Δχ3 degree1, plus only bounded Δχ2 remainder (C⁰ suffices). Thus split r=r_lip+r_b, with
 |r_lip(x)−r_lip(y)|≤C(1+|x|²+|y|²)|x−y|, |r_b|≤C_b.
On compact splice all claimed regularity preserved; if H first-degree term included U no change.

Elementary doubling proof (avoid assuming ∇R known):
Choose S0 fixed large so when S=|x|²+|y|²≥S0, drift difference ≤−c1 S |x−y|² and source growth ≤C1 S |x−y|. Take large L≥4 C1/c1 and ≥local Lipschitz R on ball sqrt(S0) (exists finite R, value not measured), and also L enough to absorb bounded 2C_b for distance≥1. Choose K>e C_b and concave increasing φ(s)=Ls+K(1−e^(−s)), φ'≥L and φ''=−K e^−s. If R(x)−R(y)−φ(|x−y|)>δ>0 some pair, maximize
 R(x)−R(y)−φ(|x−y|)−ε(|x|²+|y|²)
for ε→0+. Max attained by R linear growth, ≥δ/2, x≠y. Write s=|x−y|, n=(x−y)/s, p_x=φ'n+2εx,p_y=φ'n−2εy. Hessian max test in transverse simultaneous directions plus anti-synchronous n direction gives
 ΔR(x)−ΔR(y)≤4φ''+4Nε.
Subtract HJ equations:
 0=ΔR(x)−ΔR(y)+|p_x|²−|p_y|²+a(x)·p_x−a(y)·p_y+r(x)−r(y).
For S≥S0, drift difference φ' n·(a(x)−a(y)) and r_lip produce ≤−c2 L S s; if s≥1, choose L to absorb 2C_b, if s<1 then 4φ''≤−4K/e absorbs 2C_b. Remaining ε error bounded
 ε[4(L+K)(|x|+|y|)+4ε S+4N+4C−2c(|x|⁴+|y|⁴)].
If maximizing pair unbounded along subsequence, bracket negative eventually for fixed L,K and ε≤1. If bounded along subsequence, compact case S≤S0 excluded by local Lipschitz choice; otherwise positive gap≥δ/2 implies s bounded below on this compact using ordinary local Lipschitz, negative main term dominates ε→0. No circular radius depending on L. Contradiction in all cases. Hence R(x)−R(y)≤φ(|x−y|)≤(L+K)|x−y|, swap for absolute. This is genuine global log-remainder Lipschitz at fixed cutoff, independent of numerical derivative evaluation; L finite but uncontrolled as R increases. It does not identify new χ1 homogeneous term or pointwise asymptotic derivative; it suffices for conditional fluctuations at scale1/t.

## 2. Exact conditional hidden next mean from strengthened remainder

Visible te, unique quartic minimizer x_*(e)=e+y_*(e), G_h=0. H_hh=D²Q|_H>0, d=∇χ3, z0=H_hh^-1 d_h. True conditional X=t x_*+z0+η/t (η hidden). At bounded η, subtract logρ at η=0:
 log ratio = −½ηᵀ H_hh η + η·l_h +o(1),
 l_h=(∇χ2−∇U2)_h+C_hh z0−½ D²G_h[z0,z0], C=D²χ3.
Expansion exact: t² linear cancels H z0=d_h; next t contribution from χ2/U2 first derivative, χ3 Hess, quartic third derivative; Lipschitz R diff ≤C||η||/t. Uniform compact visible e away0.

All η tails dominated: Hess V=Hess Q+lower O(||X||)≥c t² I along whole fixed-visible affine hidden domain for large t, since visible norm≥ct. At base X=t x*+z0, ∇_h V=−t l_h+O(1). Taylor lower plus Lipschitz remainder bounds log ratio≤C||η||−c||η||² globally, constants uniform compact e. Denominator lower from bounded η region; dominated convergence in all moments yields η→Gaussian with mean z1=H_hh^-1 l_h, cov H_hh^-1. Thus true conditional hidden mean
 E[X_h|X_o=te]=t y_*+z0+z1/t+o(1/t)
and moments adequate for drift expansion. This is the earlier missing term, now derived from real stationary PDE, not assumed by differentiating O(t) scalar remainder.

Marginal tail coefficient still
 logρ_O(te)=−t⁴ Q(x*)+t³χ3(x*)+t²Φ2(e)+O(t),
 Φ2=χ2(x*)−U2(x*)+½d_h·H_hh^-1d_h.
For A, R-even visible implies x* fixed by R, d_o=B2_o=0 and z0 odd, H_oh z0=0. So actual conditional drift expansion:
 b_cond,o(te)=−t³G_o(x*)+
 t[−H_oh z1+DB2_oh z0−½D²G_o[z0,z0]−∇U2_o]+o(t).
No O(t²) contribution. Define conditional actual c_A=b_cond−∇logρ_O in weak sense. Uniform tail coefficient and distributional derivatives imply t^-1 c_A(te) → V1,o(e) in distributions, where exact cancellation using graph derivative J_h=−H_hh^-1 H_ho gives
 V1,o(e)=(DB2−C)_{oh} z0−(∇χ2)_o.
Prior t² A parity zero, this next-order is physical genuine asymmetry × drive. We can avoid needing χ2 Hess/third at general graph using equivalent scalar potential obstruction next.

## 3. General visible graph one-form exact condition if actual A current zero

Suppose c_A≡0 a.e. True conditional drift continuous by tail domination on compact visible region (ρ smooth positive); then marginal logρ_O is C¹ with that gradient. Let J_w=w+J_h(w)=D_e x_* w. Uniform convergence of [logρ_O(te)+t⁴ Q(x*)]/t² to Φ2 (χ3(x*)=0) and computed drift, even without differentiating O(t), imply coefficient exact gradient. Add d_e U2(x*) to both sides. Get one-form
 β_e(w)=〈w,DB2 z0〉+〈J_h(w),(∇χ2)_h+C_hh z0〉−½ J_w·D²G[z0,z0]
  = d_e [χ2(x*)+½d_h·H_hh^-1 d_h].
Derive directly using −w H_oh z1=J_h(w)·H_hh z1 and z1 formula, hidden U2 derivative cancels. This is exact necessary condition for actual A conditional null. RHS potential homogeneous degree2, even under translation that flips b and fixes c; on cosine b,c plane e=s E_b+t0 E_c, same argument as R3 requires s² coefficient of β_c(s,1) vanish. This time graph generally nontrivial; no hidden-flat assumption.

At pure c=e_c of original A, 3c outside all R3/4/5/6 spheres, quartic ray G(e)=α e, α=u/4. Param e(s)=e_c+s e_b, actual graph X_*(s)=e_c+s J_b+s² x2/2+o(s²), x2 purely hidden. True
 J_b=e_b−H_hh^-1 H_hb, x2_h=−H_hh^-1 P_h D²G[J_b,J_b].
Graph smooth by strict quartic Hess >0. Homogeneity graph derivative along visible c at s satisfies J_c(s)=X_*(s)−s X_*'(s)=e_c−s² x2/2+o(s²); hidden part starts order s². Hence β_c(s) second-order coefficient involves ∇χ2_h only at pure c (no χ2 C³). Also D H(X_*)[J_c]=D H(e)[c]+s D²H[J_b,c]+o(s²), because x2 second-order terms +½D²H[x2,c]−½DH[e][x2] cancel by quartic homogeneity. Thus next-order curl check can be exact with existing transport C³/C² regularity.

## 4. Exact algebra for general graph R3–6

At pure ray, χ3 gradient d and cross Hess C from same exact Sylvester as B report:
 (H+2αI)d=HB+αDB^T e.
 HC+CH+αC = αe·D²B + sym(DB·H)+(B−d)·D²G.
Third derivative T solve symmetric 3-index
 (H⊗I⊗I+I⊗H⊗I+I⊗I⊗H)T= derivative RHS below,
 R_ijk=(B−d)·D³G[i,j,k]+Σcyc DB i·D²G[j,k]+Σcyc D²B[i,j]·H k−Σcyc C i·D²G[j,k].
Proof same as local R3 Taylor: formally radial D⁴ term zero by χ3 degree3, made valid C³ via subtract α X from G and using exact Euler G·∇χ3=3αχ3+(G−αX)·∇χ3, with factor vanishing at pure ray. H positive definite, Sylvester invertible. Need only T_{odd,j,k} with j,k in invariant H block of b. 

χ2 gradient e2 at pure ray from G·∇χ2=f2=||d||²−B·d:
 (H+α I)e2 = C(2d−B)−DB^T d.
χ2 C² enough. At A R-even configurations, d,z0 in R-odd and all those modes hidden. e_c,J_b,x2 in R-even. Let d(s)=d0+s d1+s² d2 with d1=C J_b, d2=(T[J_b,J_b]+C x2)/2 (odd components). H(s)=H0+s H1+s² H2 with H1=DH[J_b], H2=(D²H[J_b,J_b]+DH[x2])/2. Then
 z0=H0^-1d0, z1=H0^-1(d1−H1z0), z2=H0^-1(d2−H1z1−H2z0)
(these z1,z2 are Taylor coefficients of conditional z0(e(s)), NOT the next hidden mean z1 of Section2). Define B0=e_c^T DB(e), B1=e_c^T D²B[J_b,·], B2=.5 e_c^T D²B[x2,·], T0=DH[e_c], T1=D²H[J_b,e_c]. The s² coefficient of β_c:
 B0 z2+B1 z1+B2 z0−z0ᵀT0 z2−.5 z1ᵀT0 z1−z0ᵀT1 z1−.5 x2_h·(e2_h+C_hh z0).
No χ2 third derivative. All exact physical Fourier basis cosine/constant dictionaries; R symmetry, spatial inversion and z-translation remove sine/nonplanar support, hidden even graph excluded actual visible a,b,c. H block shifts±2c, sparse exact Sylvester solves by blocks. Verify G(e)=αe and stationary hidden graph equations; e2 computed via exact transport. Unit u=g=1 coefficient multiply g²/u for physical parameters (H∝u,d∝g,z0∝g/u,χ2∝g²/u).

|R|exact beta_c s² coefficient unit g²/u|value|
|3|54216/25|2168.64|
|4|182622087/19600|9317.453418367348|
|5|−733805649/13175|−55696.823453510435|
|6|−226760023287/3822025|−59329.81162786743|
All nonzero, β_c1 exact0 as expected. R3 reproduces earlier simpler exact slice. R4 Jb=b−½cos(1,3), x2=0. R5 same Jb, x2_h=−cos(3,4)+¾cos(1,4). R6 Jb two hidden -1/2 and x2_h from exact graph. Last hidden correction term happens zero at all four R (verified, not assumed). Exact coefficient nonzero contradicts even homogeneous-2 potential. Thus actual A conditional projected current c_A nonzero R3/4/5/6 for physical g≠0 if original true stationary ρ exists (proved). Pure c no longer quartic ray R≥7, don't extrapolate.

## 5. Actual A and B visible direction nonzero in sufficiently short gap; no gate yet

Our prior actual B conditional current tail leading t² nonzero R3–6; now actual A conditional current exact t-next distribution controlled and nonzero all same finite cutoffs. For both, actual Gaussian-noise conditional current convolution injective; original five-frame small gap bounded odd witness with mean and centered time contrast has nonzero derivative, hence liminf I(h)/h²>0 under weak semigroup derivative with actual moments. This is genuine actual fixed-drive stationary result, not weak g and not Gaussian. But proof works by extreme visible amplitude asymptotics, possibly exponentially rare; lower magnitude unquantified and sufficiently-short h range not numerical. No h=.004 acceptance. Actual common dynamic scale and true fixed-drive RG Jp amplitude/exponent remain unresolved; finite R nonzero cannot stand in for θ difference.

No physical acquisitions or confirmation. Exact math code and complete signed coefficient ledger preserved.
