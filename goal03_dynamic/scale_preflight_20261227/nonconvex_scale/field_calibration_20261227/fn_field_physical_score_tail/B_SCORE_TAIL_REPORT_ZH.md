# 实际 physical mass/field score 的真高幅尾与 B camera 有号物理中性重叠（R3–6）

真实 fixed-drive continuous Galerkin、原 camera/noise、原 mass/field physical perturbation；不采数据、不打开确认集。利用 actual finite-R response domain 和 stationary true tail log-Lipschitz。**实际非Gaussian finite-R physical score leading tail、B 原 camera 的局部有号静态物理重叠，不是全场积分、A mixed current projection、finite-gap Jp sign 或 uniform Wilson exponent。**

## 1. Actual nonGaussian physical parameter score tail

取实际 smooth positive invariant ρ, L=−A+T, T=v·∇，L†=−A−T。Gradient physical potential U_dir (field X_f 线性；mass −M_f=−½∫ fφ² 二次) 的 exact stationary score s satisfies (A+T)s=A U_dir, Eρs=0，真实 H¹/weighted H¹ domain 已证明。设 q=s−U_dir（centering 常数可加入），则
 **−L† q=−T U_dir = −v·∇U_dir.**
已有 true logtail logρ=−U4−U2+χ3+χ2+W, W global Lipschitz finite R；v=O_R(1+||X||²), b†=2∇logρ−b=−∇U4+O_R(1+||X||²). Euler 与 Jensen 给
 b†·X ≤−u||X||⁴/6+O_R(1+||X||³).

记 t=||X||。对 B_m=√(1+t²)，−L† B_m=−Δ B_m−b†·X/√(1+t²)≥c_R t³ outside large fixed ball。对 B_H=log(1+t²)，−L† B_H≥c_R t²。mass source |TU_dir|≤C_R(1+t³)，field source≤C_R(1+t²). Choose barrier multiplier C_R large strictly absorbs source plus 1 outside ball. Compact boundary choose D_R dominating q（elliptic local regularity）. 不假定 q pointwise polynomial growth；weighted H¹ 已支付。

Rigorous exterior comparison: u=q−C_R B−D_R, u≤0 compact, L†u≥1 exterior. Kato for positive part L†u_+≥1_{u>0}L†u≥1_{u>0}. Against stationary ρ χ_M cutoff tending1, ∫ρ χ_M L†u_+ = ∫ρ u_+ Lχ_M→0 by u_+∈L²ρ, true drift polynomial, true all radial moments; nonnegative distribution must vanish, hence no positive set. Similarly −q. Equivalently positive part weighted energy via true skew cutoff cancellation. Therefore actual:
 **s_mass(X)=−M_f(X)+O_R(1+t)**,
 **s_field(X)=X_f+O_R(log(2+t²))**.
Not just formal OU score, not passive thermodynamic replacement. Constants finite R only. Arbitrary fixed physical compensation H′ gives s_±=−M_f±H′ X_f+O_R(t+1) on two partner laws (r variation same, physical H perturb changes opposite). Uniform mean compensation derivative finite if actual mean field susceptibility nonzero; leading quadratic unaffected for any fixed finite H′; no assertion m_H positive globally.

## 2. Actual partner score neutral composite and lower-degree d′ term

ρ_s=(ρ_++ρ_-)/2, d=(ρ_+−ρ_-)/(ρ_++ρ_-), a_w=1−d². s_s=½[(1+d)s_++(1−d)s_-], d′=a_w(s_+−s_-)/2. Exact tail:
 s_s=−M_f+d H′ X_f+O_R(t+1)=−M_f+O_R(t+1),
 d′=O_R(a_w(t+1)).
For normalized real cos/sin f at charge k, define neutral real composite P_k=(x_k s_{s,cos}+y_k s_{s,sin})/2 (equivalent Re[X_-k s_s^complex] under conjugate Fourier normalization). Actual physical mixed mass→spin neutral response uses both terms Eρ_s[d P_k]+Eρ_s[(x_k d′_cos+y_k d′_sin)/2]; second term degree≤2, leading neutral cubic from −½(x M_cos+y M_sin) cannot be canceled by any finite field calibration coefficient or d′ at large |X|. Actual A hidden triad incidence of four old triads therefore gives full-state neutral physical composite rank3 also at finite active drive (any nontrivial coefficient combo has nonzero homogeneous cubic, hence nonzero on open ray at large t; true positive ρ_s ⇒ Gram strictly positive). This alone is not actual observed A weighted-current rank.

## 3. Exact B mass-minimizer tangent R3–6

Use old B cos basis a=(1,0,0), b=(1,1,0) (conjugate equivalent), c=(2,1,0), e_p=√2 cos(p·x). Pure high e_c is exact quartic minimizer on visible affine graph for R3–6 (3c outside sphere, ∇U4(e_c)=u e_c/4). Hidden Hessian H=(u/2) multiplication/project e_c², e_c²=1+cos(2c). Define quartic minimizer graph x̄(e), J_b=D_b x̄(e_c). It equals e_b plus hidden Schur tangent in b±2c block. R3: b−2c=−(3,1) absent ⇒ J_b=e_b. R4/5: one neighbor hidden c+a=(3,1) with offdiag 1/2 ⇒ coeff −1/2. R6: additionally b+2c=(5,3) hidden also −1/2, disconnected from first except via fixed visible b; no other modes. Likewise J_a.

M_a=½∫e_a φ². e_c e_a=(e_b+e_{c+a})/√2. Thus exactly D_b M_a(x̄(e_c))=1/√2 R3, 1/(2√2) R4–6. D_a M_b same. Diagonal D_a M_a,D_b M_b=0. B_MASS_TANGENT_EXACT.json independent Fourier exact matrix solution verified against original PHYSICAL_B_STATIC_PARITY_TAIL.json Ja,Jb. Actual u cancels from tangent; physical g positive.

Choose e=e_c+ε(e_a+e_b), small fixed ε>0. Any two-mode subspace (a,c) or (b,c) admits physical spatial translation flipping both visible nonzero modes; by unique quartic minimizer equivariance under translation and global inversion, χ3(x̄)=0 on each such two-mode line, and M_a(x̄)=0 on (a,c) line (square invariant but f_a flipped). Thus M_a(x̄(e))=(D_b M_a) ε+o(ε)>0, e_a=ε. Root true χ3 effective Hess cross (unit g) previously exact nonzero:
 R3 27√2/10; R4 −2151√2/70; R5 −981√2/20; R6 6093√2/68.
Since pure lines zero, χ3(x̄(e))=g H_ab ε²+o(ε²), signs +,−,−,+. Leading actual physical tail no arbitrary trajectory selection.

## 4. Actual B signed local conditional physical overlap

For fixed above e and t→∞, true partner conditional X=t x̄(e)+O(1) in all fixed moments (previous actual quartic Laplace conditional theorem). Thus
 E[s_s,cos a|B=t e]/t²→−M_a(x̄(e)).
Partner tail logratio logρ_+/ρ_−=2χ3(X)+O_R(t) and χ3(t x̄+O(1))=t³χ3(x̄)+O_R(t²) imply d(X)→signχ3(x̄) in conditional probability, uniformly integrable (|d|≤1, polynomial conditional moment bounds). Actual physical P_a at e pure cos satisfies P_a/t³→−ε M_a(x̄)/2 in conditional moments. Hence true
 **lim_{t→∞} t^-3 Eρ_s[d P_a | original B camera=t e]**
 **=−½ sign[χ3(x̄(e))] ε M_a(x̄(e)) ≠0.**
Signs R3 −, R4 +, R5 +, R6 − (exact g positive). d′ X contribution O_R(t²) conditional, so combined actual calibrated neutral response tail has same leading coefficient. This is genuine *local signed physical mass–spin score overlap* in actual B observer, independent of active weak expansion or Gaussian source, not global unconditional integral (opposite regions may cancel). By positivity continuity choose bounded indicator in sufficiently large local tail region, or smooth compact supported witness, giving nonzero stationary signed measure. Gaussian detector injectivity makes that signed measure nonzero after original noise; no uniform quantitative coefficient or Jp arrow inferred.

## 5. A leading mass tail obstruction and remaining next order

Original A camera all waves flip simultaneously under spatial translation by π along x; global inversion also flips. Unique quartic minimizer realizes sign relation on entire field: T x̄(e)=−x̄(e). For every original A camera nonzero charge k, f_k flips under T but x̄² invariant, so M_k(x̄(e))=0 exactly all e. Therefore conditional mass-score t² leading term vanishes, neutral composite t³ leading vanishes; actual tail leading of A physical mass probe must go to t order in score (hidden ξ0 shift and reverse-Poisson correction q_1 same degree; cannot discard q). This is exact geometry obstruction, not theorem actual A projection zero. Future q_1 tail transport and calibrated next-order cancellation/overlap needed (separate from actual weighted Jp current span). No critical exponent or Gate D claim.
