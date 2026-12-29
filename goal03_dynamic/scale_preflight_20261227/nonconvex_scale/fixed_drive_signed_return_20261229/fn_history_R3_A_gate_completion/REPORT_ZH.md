# 原固定 g=.02、h=.004 A 中帧 D3：离散势函数补全、c 腿精确保留方式、真实 detector 接触项

原零场 R3 r=u=1,H=0,g=.02，原 A 三模 a=(1,0,0), b=(1,1,0), c=(1,2,0)，原独立圆 Gaussian exposures，四 charge 标签 a,c,−b,−b。只用已保护原 archive 与精确数学。没有新物理积分、没有改原观测或验收。既有全域 c T=[9.1726983420694e−6,1.5121371965365576e−5]，D5 projection dominance，D3 projected C_D>4.1205727977e−7 不改。D3 总 T_D 仍未定号。

## 1. Exact average-vector-field 部分及单腿门控恒等式

令 x,y 是两帧实际观测（或同一 stationary latent process），Δ_i=y_i−x_i,M_i=(x_i+y_i)/2，P(x)=∏四腿 x_i，L_i=Δ_i∏_{j≠i}M_j。令 C_i 为 C3=Σ_{triples}Δ_jΔ_kΔ_l M_remaining 中所有含 i 的项之和，R_i=Σ_{j≠i}Δ_iΔ_j∏remaining M，Q4=∏Δ。对 multilinear neutral P 的 exact AVF discrete gradient contribution
    A_i^P=Δ_i∫₀¹ ∂_i P(x+tΔ)dt=L_i+C_i/12,
    Σ A_i^P=P(y)−P(x).
重复 −b 两标签依物理真实 b 两实坐标合并；这里 P holomorphic in labelled complex vars, all final expectations real.

设 G0=G(x),Gh=G(y),bar G=(G0+Gh)/2,δG=Gh−G0,bar P=(P(x)+P(y))/2。原中帧 gated c 中央差的两帧 stationary representation 为 W_i^G=Re E[G0 y_i∏_{j≠i}x_j−Gh x_i∏_{j≠i}y_j]。**单腿精确恒等式**
    W_i^G = Re E[2 barG A_i^P + barG C_i/3 + δG(R_i/2+Q4/8)].
推导：pointwise original term 与右表达式相差 −[Gh P(y)−G0 P(x)]，期望由真实平稳严格零。可直接符号核验，不要求小 h、不假设独立两帧。对四腿求和恢复前包 gate boundary identity。

令 A_i^G=∫₀¹∇_iG(x+tΔ)·Δ_i dt（真实两实坐标径向 gate 的导数，对重复 b 将其贡献平分），则 Σ A_i^G=δG。 exact discrete product rule（也可用 AVF GP）：
    B_i = barG A_i^P+barP A_i^G,
    ΣB_i=G(y)P(y)−G(x)P(x).
由此构造真实可测 corrected odd aggregate
    2 Re E B_i = W_i^G + Re E[2barP A_i^G−barG C_i/3−δG(R_i/2+Q4/8)],
    Σ_i 2Re E B_i=0.
B_i under endpoint swap changes sign. This is a corrected observable, not a certificate of original individual W_i^G. In particular the boundary A_i^G term is not simply common scalar mass or a null single-leg correction.

## 2. c-anchored discrete gradient：可以无代价消掉 cubic contact，但不自动消掉 gate flux

我们有 exact discrete gradient 的 gauge 自由度。对于 P 的每个 triple term，需把其系数 1/4 分给该 triple 三腿，余下 ΔP 的 L_i terms 不变。所有包含 c 的 triple 的整个系数 1/4 分给 c；不含 c 的 triple 各腿 1/12。这样
    A_c^⋆=L_c+C_c/4=A_c^P+C_c/6,
    Σ A_i^⋆=P(y)−P(x).
c anchored exact identity:
   **W_c^G=Re E[2barG A_c^⋆+δG(R_c/2+Q4/8)].**
Thus using barG A_i^⋆+barP A_i^G, c correction is only genuine gate flux and pair/quartic increment contact, not the cubic contact. For G=1, c anchored completion preserves the original c expected contrast EXACTLY (no sign fee), but other limbs correspond to different corrected observables; cannot infer their uncorrected physical arrows from total zero.

For varying G, c preservation cannot simultaneously be a universal pointwise local discrete gradient of GP. To cancel c contact algebraically one could allocate gate flux B_c^G=δG(R_c/4+Q4/16) and allocate all other product-gate remainder barP δG−B_c^G to another limb. Then c expected test is preserved exactly and aggregate zero, but this is merely redistribution, not genuine coordinate-local gradient. On a displacement changing only c with all other Δ=0, R_c=Q4=0 yet G changes and barP δG generally nonzero: any coordinate-local legitimate discrete gradient has other entries zero and must assign the entire potential increment to c. Thus one cannot use exact algebra to remove c boundary price and still assert original a/b current relations. This is a pointwise obstruction, not a proof of actual D3 sign failure.

For separable radial hard or smooth gate G=G_aG_bG_c, no continuous chord derivative needed. Put Δg_i=G_i(y_i)−G_i(x_i), m_i^g=(G_i(x_i)+G_i(y_i))/2, choose
   A_i^G=Δg_i [m_j^g m_k^g+Δg_jΔg_k/12],
   Σ A_i^G=δG.
This is AVF of the product in gate-value coordinates, exact and |A_i^G|≤|Δg_i| since bracket is ∫₀¹[(1−t)g_j0+tg_jh][(1−t)g_k0+tg_kh] dt∈[0,1]. Repeated b contribution split equally. Even if endpoints both outside full D3, intermediate product of mixed endpoint gate factors can be nonzero; do not call corrected statistic supported in a single middle D3 event. Hard gate discontinuity has no difficulty for this exact finite difference. Whole five-frame C3 is still a different event.

## 3. Actual detector conditional transfer: c can be preserved exactly, but common latent gate is not the same for a,b

Original observed Y=X+η, η independent circular complex Gaussian variance ν. For any nonnegative radial gate χ(|Y|²/V), and integer m≥0, exact
 E[Y^m χ(|Y|²/V)|X=x]=x^m g_m(|x|²),
 g_m(r)=e^(−r/ν) Σ_{n≥0}(r/ν)^n/n! ∫₀∞χ(ν u/V)e^(−u)u^(n+m)/(n+m)! du.
For conjugate powers replace x by conjugate. Derive expanding angular Gaussian e^{2 Re(z bar x)/ν}: surviving harmonics n+m,n combine, radial integral u gives stated factorial. Or use complex heat operator (x+ν∂_{bar x})^m times smoothed uncharged gate. g_m scalar is between zero and one, normalized to 1 for χ=1; for monotone radial χ it decreases with m and r (Poisson N and gamma shape monotone). Continuous at r=0 by series. This is exact on original noise, does not expose new states. The three mode factors separate by independent eta.

Because gate multiplies g_i (polynomial in other legs) only on one endpoint in original W_i^G, its exact latent gate is product g_m with m=(a,b,c) missing the leg. c has (1,2,0), a has (0,2,1), b has (1,1,1). The other endpoint's one analytic f_i is unbiased. Therefore noisy W_c^G equals latent W_c^{G_eff,c} exactly, all h, no need noisy OU increments in the c-contact part if the latent c-effective gate is used in the completion. But W_a and W_b transfer through THEIR OWN different effective gates. Choosing common G_eff,c and then imposing corrected aggregate on others adds explicit detector-gate discrepancy
 E[(G_eff,i−G_eff,c)(X0)g_i(X0)f_i(Xh)−(G_eff,i−G_eff,c)(Xh)g_i(Xh)f_i(X0)].
This term is not identically zero by stationarity or parity (same neutral charge and reversal odd). Thus ignoring different analytic powers silently changes physical test. At h→0 an *observed* pair has independent readout noise, so applying latent small-increment scaling directly to observed Δ is invalid. The exact transfer avoids that problem for c.

For hard threshold t=9V/ν, g_m−g_{m+1}=E[exp(−t)t^{N+m+1}/(N+m+1)!]; nonnegative. This is Poisson pmf at a random index, bounded by max Poisson(t) pmf≤1/√floor(t) (Stirling lower and peak index, t>1). Smooth nonincreasing D2→D3 gate is a mixture of thresholds ≥4V/ν, same bound at minimum. At original hard D3: per-mode differences at most [.031404,.031831,.034361] on (a,b,c); conservative analytic test (not physical signed error). True actual marginal moment and Cauchy price the a/b correction to common c latent gate at .000685794/.000458284 in raw antisym W units, still far above protected c lower 3.66907933682776e−8. Smooth gate bounds even larger. Hard threshold original archive upper reference variance≥exact used here; all tail/Poisson upper fees apply at larger threshold as well.

## 4. Actual quantitative absolute correction fees not paid

Use actual protected density radius σ=.4251917227372341, original noise variances from base/sensor.json, actual nonzero mode circular Gamma marginal comparator with Cauchy (not true Gaussian dynamics), actual forward OU variation-of-constants residual D_i L4 from prior certified density_history_filter/moments.json. Stationarity and Minkowski:
 ||M_i||4≤||Y_i||4;
 ||Δ_i||4 ≤ q_i h||X_i||4 + 2^(1/4)√(2h) + h||D_i||4 + 2^(1/4)√(2ν_i).
Future increment Brownian bound exact Gaussian; noise variance across independent exposures 2ν. Thus observed Δ4 caps (a,c,−b,−b) [.174746,.172342,.169779,.169779]. All moment arithmetic directed rational. P2 bound 2.498216e−5 via exact reference E|P|²=2VaVcVb², E|P|⁴=96Va²Vc²Vb⁴. Hard c gate crossing event contained in at least one endpoint c-tail. Real spatial cubic symmetry has 12 unoriented c modes; group average of independent centered radial indicator deviations under reference yields one-frame tail upper p+.425192√(p/12) with p=e^-9 (upper1.486954e−3). For smooth D2→D3 support changes use t=4. |2barP A_c^G|≤(|P0|+|Ph|)1_cross; stationary Cauchy gives:
    hard D3 c boundary |E| ≤.000545141;
    smooth gate c boundary |E| ≤.002642048.
Contacts (Hölder on four factors, no independence):
    AVF total |barG C_c/3+δG(R_c/2+Q4/8)|≤.006946040;
    c-anchored contact only |δG(R_c/2+Q4/8)|≤.005219645.
For exact latent transfer of original c gate, drop the independent exposure noise in latent Δ4; c-anchored contact upper becomes .003403987. This is smaller but still ~92,770× original full c W lower. The detector-contact leg differences in §3 also far exceed it. These are conservative upper prices, NOT actual correction magnitudes/lower bounds. D3 total signal not known; comparing full c lower already demonstrates failure of these absolute proof routes. No signed local D3 interval updated.

## 5. Scope and next useful requirement

Exact finite-gap coordinate completion and exact c-specific noisy→latent gate transfer are new. Ungated c anchored preserves c without fee; gated full c preservation while keeping genuine coordinate-local completion needs actual signed expectation of gate-flux + pair/quartic contacts (or known actual boundary flux matrix). Independent direction-selective gate posterior can evaluate these in principle, but no archived protected total/c-boundary or a,b finite gap rows were found. This is not a new assumption of D3 flow or J² vs Jp. No Gate D PASS. Reproduce algebra.py exact symbolic check; fees.py exact rational caps and source hashes (LEDGER.jsonl). No new physical runs or Git writes.
