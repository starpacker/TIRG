# 实际 FieldStrang numerical kernel 的均匀矩 Lyapunov：不要把连续收缩误传给离散
R3 independent conjugate-field finite Galerkin，实际 SplitChain/FieldStrang：tamed active explicit midpoint half、passive implicit stochastic trapezoid with exact diagonal OU/Gaussian preimage、tolerance h^4。以下数学分析，不运行任何实际物理路径；此处 h 指**数值微步**，原电影 sampling .004 不变。

## 1. 真实 passive preimage identity
令 q=K+m_ref>0, a=e^(−q h), β=(1−a)/(2q), noise ζ covariance (1−a²)/q，D(x)=(m_ref−r)x−uP(x³)/6+H e0（真实 passive drift b_pass=−qx+D）。定义 U_h=x−βD(x), V_h=a x+βD(x), M_h=[β(1+a)]^−1 diagonal, scaled Lyapunov W_h(x)=1+h||U_h(x)||_(M_h)². Passive exact root y solves U_h(y)=V_h(x)+ζ.
真实代数
 ||U_h(x)||²_M−||V_h(x)||²_M=2〈x, qx−D(x)〉=2〈x,∇U_pass(x)〉,
 E||ζ||²_M=2N. 
Hence exact passive E W_h(y)=W_h(x)+2hN−2h〈x,∇U_pass(x)〉. For p≥1, conditional Gaussian polynomial noncentral norm expansion gives
 E W_h(y)^p≤ W_pre^p+C_p h(1+W_pre^{p−1}),
 W_pre=1+h||V_h(x)||²_M=W_h(x)−2h〈x,∇U_pass(x)〉,
 since hM_h uniformly bounded, Gaussian noise moments O(h^{k/2}) and odd-in-noise cross terms cancel. Constants fixed R, small h≤h0. Outside compact 〈x,∇U_pass〉≥c Z² (real Q=∫φ⁴≥Z², H lower term), so W_pre≥1 and W_pre^p≤ W_h^p−2h〈x,∇U_pass〉W_h^{p−1}. Inside compact the h-increment bounded by C h.

## 2. Uniform two-sided growth and active half-step
For fixed R, q finite and h small, β≍hI and h M_h≍I exactly uniform. Inner product
 〈β^-1 U_h(y),y〉 =〈y,(β^-1−(m_ref−r)) y〉+(u/6)Q_y−H y0
 ≥ (c/h)||y||²+(u/6)||y||⁴−|H| ||y||.
Cauchy and β^-1 norm≤C/h imply ||U_h(y)||≥c'||y||+c' h||y||³−C' h. Conversely upper by true D growth. Add1 in W_h to absorb constants ⇒
 **W_h(x) ≍ (1+Z)(1+hZ)² uniformly h≤h0.**
Differentiating U_h, true ||D'||≤C(1+Z) ⇒ ||∇W_h||≤C sqrt(1+Z)(1+hZ)².
Actual active_tame B_h(x)=β_active(x)/[1+h²(1+Z)²]; actual β_active quadratic, |B_h|≤C(1+Z)/[1+h²(1+Z)²]. Therefore explicit midpoint half-step x'−x bounded by constant and also
 ||x'−x||≤C h(1+Z)/(1+h²(1+Z)²),
 since intermediate midpoint displacement bounded and 1+Z stays comparable. On this line segment,
 |W_h(x')−W_h(x)|≤ C h(1+Z)^{3/2} [(1+hZ)²/(1+h²(1+Z)²)] ≤ C' h(1+Z)^{3/2}.
Also W_h(x')≍W_h(x) by uniform bounded displacement and growth equivalence. Thus for fixed p≥1
 **|W_h(x')^p−W_h(x)^p|≤C_p h(1+Z)^{3/2} W_h(x)^{p−1}.**
Active terms are subquartic vs real passive Z² dissipation. No pointwise discrete global contraction assumed.

## 3. Full split with implicit tolerance
Let x'=first actual active half, y=passive implicit result, y'=last half. Actual code enforces Euclidean implicit residual <h^4 (or 1e−12 floor for extremely small h; for theorem h in practical range floor≤C h^4, below that floor fixed needs separate treatment). Write U_h(y)=V_h(x')+ζ+e, ||e||≤C h⁴; e may depend on ζ, do not assume independence. Extra scaled W_h error ≤C h⁴(1+||V_h(x')||+||ζ||)+C h⁸, hence power increase controlled by C_p h⁴(1+W_h(x')^{p−1/2}) after conditional Gaussian moments. This is absorbable into h c Z² W_h^{p−1}, since sqrt(W_h)≤C sqrt(1+Z)(1+hZ) and h≤h0 (at large Z compare Z^.5+hZ^1.5 vs Z²; inside compact C_p h).

Also U_h coercivity and ||V_h(x')||≤C(1+||x'||+h||x'||³) imply deterministic ||y||≤C(1+||x'||+||ζ||) (if norm y exceeds C max, increasing cubic lower contradicts upper). Therefore E[(1+Z_y)^1.5 W_h(y)^{p−1}|x']≤C_p(1+Z_x')^1.5 W_h(x')^{p−1}, using uniform Gaussian moments and growth. Thus last active half cost same subquartic order. First active displacement bounded ⇒ W_h(x') comparable W_h(x), Z_x'^2≥c Z_x²−C. Combining exact passive drift and both active increments:
 **Q_h W_h^p(x) ≤ W_h^p(x)+h C_p−h c_p (1+Z)² W_h(x)^{p−1}**,
 with constants depending on fixed R and p, uniform small practical h. This is a strong Foster-Lyapunov bound for actual split and high-order polynomial moments. For mathematical h→0 order claim must use exact root or tolerance C h^4 maintained, not fixed absolute floor.

Q_h is Feller even if deterministic solver stopping makes root map piecewise discontinuous: passive Gaussian preimage law depends TV-continuously on its continuous mean, measurable deterministic solve/last active pushforward preserves that property. Thus time-average tightness gives numerical invariant existence (no claim exact global contraction/uniqueness). Ground Lyapunov iteration yields finite-time control E W_h^p(X_n)≤E W_h^p(X_init)+C_p n h, and Cesàro limits of cost term yield stationary polynomial moments through E Z^(p+1) uniform (construct invariant via tightness or invariant moment localization). These are existence/theoretical uniform bounds, not yet useful sharp numerical constants.

## 4. Why this matters but not Gate D
With true continuous R3 contraction and polynomially controlled semigroup derivatives, previously derived local weak order2 of exact trapezoid + midpoint split can now plausibly yield O(h²) stationary weak discrepancy using true invariant telescoping. Need explicit local weak defect constants for actual smooth detector test, solver residual, initial moment distributions/time budget; not computed here. Numerical kernel may not contract globally (uniform mode huge scalar trapezoid maps x→approximately−x). Therefore no claim that actual old numerical burn6 equals true stationary or that actual .004 KL lower/upper already certified. No new physical acquisitions; pending R3 limited pilot remains pending authorization.
