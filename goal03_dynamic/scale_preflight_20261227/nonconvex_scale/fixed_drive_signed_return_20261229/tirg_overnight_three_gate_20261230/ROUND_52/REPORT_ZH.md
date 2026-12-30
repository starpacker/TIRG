# 夜间并行轮 52：原 R3 真实 mass 参数鲁棒性；严格 Chernoff 检测指数排序（包括原噪声 +20%）

**Gate D OPEN。** 0 新物理积分。本轮基于原真实 R3 固定物理驱动/帧距的已认证 cubic witness 和实际全局同步收缩，证明 **nonzero B cubic 在原动力学 mass 的显式邻域内持续**，并由有限 R compact-resolvent real analyticity 推到 generic mass；同时把 ROUND51 的 KL 排序真正提升为 **最优独立电影 Chernoff error-exponent 排序**，而不仅是 KL 大小。数学 mass / detector 扰动只为稳健性定理，不运行新物理协议、不改变原零场、冻结噪声/帧距或验收。原 archived conditional physical, mathematical and statistical premises 保留。

## 1/2. 原 R3 固定 g 下的小 mass 变动：actual stationary coupling

原 bridge [REPORT_ZH.md](https://github.com/starpacker/TIRG/blob/08633e79448ad0bb4375cd9f7e175d2e8c606450/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_field_R3_B_fixed_drive_bridge/REPORT_ZH.md) 的独立核验证实 engineering R3 r=u=1,g=.02,H=0, Db_sym≼−I (之前 weighted Bernstein 1026 certificate，positive stiffness margin .1792). Engineering diffusion dX=b_r dt+√2 dW, b_r=−(K+r)X−P X³/6+gP|DX|². 
令 r'=1+δ，保持所有其他物理参数。因仅增加 −δX，global contraction rate κ'≥1−|δ|>0 for |δ|<1. 采用同一数学 Brownian coupling of stationary full laws from −∞ (unique contractive stationary laws; no simulation):
  d||X'−X||/dt ≤−(1−|δ|)||X'−X||+|δ| ||X||.
Minkowski and pullback forgetting give for fixed p:
  **||X'−X||_{L^p(Ω;state norm)} ≤ |δ|/(1−|δ|) ||X||_{L^p}.**       (1)
Same each time, no moment independence across movie.

Actual original Gaussian density comparison σ<.426 gives E||X||²≤4.636002123466214, hence L² state norm<2.16. For L⁴ state norm, using N=123, comparison minimum precision 2.974, shift .824, Gaussian chi-square eighth moment ≤[(N+6)/2.974]^4 and Cauchy density transfer factor (1+σ²)^{1/8}, get ||X||_{L4}<8 (crude but explicit). Archived true per-complex-mode fourth-root norms for original a,b,c ≤(.407,.307,.203). Thus d2=2.16|δ|/(1−|δ|), d4=8|δ|/(1−|δ|). For any actual cubic leg W_i(h) at unchanged h=.004 engineering, telescope 3 factors each of its two terms and Hölder 2,4,4:
  |W_i(r')−W_i(1)|≤2 d2 [(m_a+d4)(m_b+d4)+(m_a+d4)(m_c+d4)+(m_b+d4)(m_c+d4)].
Actual complex mode norm bounded by full real Euclidean Fourier norm, no extra factors needed. This exact upper is independent of whether mode statistically coupled with others.

Directed rational arithmetic:
- For |δ|≤**2×10^-6**, each |ΔW_i|≤2.332116444×10^-6. Since original W_c≤−4.985072388×10^-6, **W_c(r')<−2.65295594×10^-6**. Original B cubic survives at fixed frozen .004 without changing g, noise or camera.
- For |δ|≤**5×10^-6**, each change≤5.831259444×10^-6. ROUND51 fixed rational witness λ from both protected rows, original λ·W≥Lfix=.000024702525… (rounding cost already paid). Thus λ·W(r')≥ Lfix−||λ||₁ change >9.7440×10^-6. Five-frame 24 orthogonal Gaussian cubic tests then give **true leading B weak-detector coefficient K_B(r')>4.00** throughout this physical r-neighborhood (original r=1 K_B>25.72). No claim the c-leg itself stays same sign at the larger radius; only combined cube.
Actual A lower degree≥4 by unchanged symmetry; this extends original fixed-lag detector-degree separation to an actual mass neighborhood. Positive conditional result at R3 still far from infinite-volume critical family; r=1 is not the deep negative mass at larger R.

## 1/2. Finite R actual cubic real analytic in all mass values, not merely positive contraction region

At fixed finite R (and original cutoff, nonzero g,u>0), actual b_r polynomial globally dissipative. Fix reference Gibbs μ_* with any r_* and U_*=(K+r_*) quadratic +positive quartic. ROUND17 sectorial form proof transforms L_{r_*} into Schrödinger plus lower-order active polynomial terms; common form domain controls H¹ and |X|³ u in L²(Lebesgue), hence **compact resolvent** by spatial Rellich (finite state dimension) and confining tail. Perturb mass by −(r−r_*)X·∇; after fixed transform, first-order coefficient O(|X|), zero-order O(|X|⁴), both relative form infinitesimally bounded versus ∥∇u∥²+∥|X|³u∥². Thus locally around any real r, analytic closed sectorial form family with common domain and compact resolvent.

Actual finite-dimensional nonexplosive elliptic diffusion has unique positive invariant density ρ_r and conservative Markov semigroup. Same ROUND17 Lyapunov cutoff gives Eρ_r exp(γ U_r)<∞ for each γ<1 (quartic dominant), local adjoint Harnack on radius (1+|X|)^−3 gives ρ_r≤C(1+|X|)^C exp(−γ U_r); choose γ>.5, then ρ_r/μ_*∈L²(μ_*). This pays true stationary functional in reference Hilbert. Kernel of generator consists constants: fixed L²(μ_*) function lies L¹(ρ_r) by Cauchy, actual irreducible stationary Markov semigroup ergodicity gives constant. 0 algebraically simple too: any generalized eigenfunction satisfying Lf=nonzero constant contradicts integration against bounded invariant functional. Compact resolvent isolates eigenvalue0. 
Riesz spectral projection P_r^0 analytic in mass for small neighborhood around any finite real r, and P_r^0 f=ell_r(f)·1 where ell_r normalized actual invariant expectation. Thus true stationary functional ell_r analytic. Sectorial contour semigroup P_h^r analytic in r and positive physical h, maps into form domain for h>0; multiplication by polynomial of degree≤2 bounded form domain→L² because |X|³ weight. Actual W_i(r,h)=ell_r[g_i P_h^r f_i−f_i P_h^r g_i] therefore real analytic locally in r and positive h, across arbitrary finite mass intervals. No uniform analytic radius or spectral gap as R→∞ asserted.

At actual fixed R3 h=.004, W_c(1)≠0 verified by prior bridge. Hence W_c(r) not identically zero on real line; its positive/negative mass zero set is isolated (each compact r interval finite), and **generic actual mass at this same R3 and frozen h has B cubic and d_B=3**, while d_A≥4. This does not prove particular negative mass value is not exceptional, or that genuine critical r_R avoids zeros; no choosing physical mass from desired arrow. For other finite R, generic (r,h) nonzero follows previous true small-h coefficient and joint analyticity, still not original frozen .004 at R4+. This is a real finite-box extension rather than proof of original criticality.

## 2. Exact physical parameter path distance; conditional KL ordering continuity

For r≈1 contraction κ≥1, invariant μ satisfies LSI constant 1/κ by contractive gradient estimate: Ent_μ(f²)=∫_0∞ E|∇P_t f²|²/(P_t f²)dt≤(2/κ)E|∇f|². For ν perturbed invariant and h=dν/dμ, exact relative stationary entropy balance:
  I(ν||μ)=∫ν(b'−b)·grad log h ≤ |δ| sqrt(Eν||X||² I),
hence I≤δ² Eν||X||² and D(ν||μ)≤δ² Eν||X||²/(2κ).
This balance justified by localization: finite-R positive stationary density local gradient estimate on above scaled balls gives |grad logρ|=O((1+|X|)^3), logρ=O((1+|X|)^4); true quartic exponential coercivity pays score and boundary terms. Nonreversible μ current not set0; invariant ∫μ Lh=0 yields reference entropy dissipation.

Engineering full continuous record duration T=.016 (four frozen gaps):
  **D(P_{r'}||P_1)≤δ² Eν||X||²(1/2+T/4)≤.504 δ² (2.16/(1−|δ|))².**        (2)
Exact Girsanov path chain with linear drift perturbation, initial perturbed stationary law paid. Detector data processing applies to either camera and any common added independent Gaussian noise. At |δ|=2e−6 bound <9.406e−12. At |δ|=5e−6 bound <5.879e−11.

Uniform finite-R true quartic tail in physical r-neighborhood: K_max=81, active energy a engineering g=.02. By IBP ∫X|DX|²=.5∫X² KX, hence g term≤.09√(QG)≤Q/12+.0243 G. Therefore <X,b_r>≤−.9757G−rZ−Q/12 with Q≥Z². LZ≤−Z²/6+2N for r≥0; L exp(Z²/96) has strictly negative drift beyond fixed threshold (Γ(Z)=4Z, highest coefficient negative), yield uniform exp(Z²/96) moment by Lyapunov cutoff for r≈1. This pays all whitened movie exp moments uniformly and ROUND46 Gaussian likelihood L² stability with (1). Thus actual same-box conditional KL gap at original r persists on an open r interval, including uniformly over compact added-noise t∈[1,1.20] with original strict gap from ROUND51. We do not quote a useful explicit KL mass radius because global exp costs are pessimistic. Instead below explicit physical mass radius for **optimal error exponent** via (2), without these huge detector constants.

## 3. Stronger ACTUAL Chernoff detection error-exponent ordering than KL ordering

This is a direct result about independent record optimal test, not infer Chernoff simply from IA<IB. For each camera true reversal pair P,Q=P∘Θ, let mixture m=(P+Q)/2, d=(p−q)/(p+q), ρ=∫√pq (Bhattacharyya), H²=1−ρ. Symmetric reversal means Chernoff min at 1/2 by log convexity and symmetry:
  ᶟ=−logρ.
Put x=atanh d. Symmetric KL I=E_m[d log((1+d)/(1−d))]=2 E_m[x tanh x].
Since x tanh x≥2(1−sech x) (x≥2 tanh(x/2), even sign),
  **I≥4 H²,  ᶟ≤−log(1−I/4)≤I/(4−I).**
Use actual original A conditional upper U=.000050166841455940633973. For B original actual antisymmetric O (ROUND51), μ=E_P O≥L=.000011508098131048195, E O²≤M(t) for uniform variance noise multiplier 1≤t≤1.20. Then E_m d O=μ, Cauchy E_m d²≥L²/M(t), and 1−sqrt(1−d²)≥d²/2. Thus
  **ᶟ_A≤U/(4−U), ᶟ_B≥H_B²≥L²/(2 M(t)).**
Both original conditional premises preserved; no bare lower of I_B used to infer Hellinger lower. Exact directed arithmetic:
| common variance multiplier t | C_A upper | C_B lower | strict C gap lower |
|---:|---:|---:|---:|
|1|.000012541867660456779|.000012682567851982819|1.407001915×10^-7|
|1.20|same|.00001254591556907697|4.047908620×10^-9|
M(t) increasing, so entire **original R3 t∈[1,1.20] strict optimal independent-movie Chernoff exponent C_A<C_B**. This orders asymptotic small-error detection sample costs (ratio tends C_B/C_A, lower bound >1.0112 at t=1). Not necessarily 20% target classification error, not continuous dependent records, not ξ scaling.

### Explicit finite N asymptotic error comparison (very conservative, not a practical operating point)

For reversal pair, tilted law T=√pq/ρ, log ratio ell=log(p/q) has symmetric law under T, mean0; independent N records yield exact optimal equal-prior Bayes error
  e_N=.5 ρ^N E_{T^N} exp(−|Σ ell|/2).
Under tilt var ell≤2 I/ρ: ρ E_T ell²=4 E_m[x² sech x]≤4 E_m[x tanh x]=2I (|x|≤|sinh x|). Hence for A
  e_A,N≥.5 exp(−N C_A^upper−.5 sqrt(N σ_A²)),
  σ_A²≤2U/(1−U/4)<.000100335,
by Jensen and Cauchy. For B e_B,N≤.5 exp(−N C_B^lower). Therefore e_B,N<e_A,N for **N>σ_A²/[4(C_B^lower−C_A^upper)²]**. Exact upper threshold ~1.26708×10^9 at original t=1 and ~1.53085×10^12 at worst t=1.20. Enormously conservative; proves a finite sample-number comparison in the sufficiently-small-target-error limit, does NOT settle usual operating δ=.2 or imply practical need for these many records. Independent ideal records only.

### Explicit physical mass robust Chernoff ordering

From (2), H(P_{r'},P_1)≤h_δ=sqrt(D/2); data processing under each actual detector, reversal preserves distance. Thus perturbed movie H distance to reverse differs by at most 2 h_δ. Original H_A≤sqrt(U/4), H_B≥sqrt(L²/[2M(t)]). Therefore if
  sqrt(L²/(2 M(t)))−sqrt(U/4)>4 h_δ,
strict perturbed Chernoff order follows (even without explicit KL continuity radius). Exact directed BigInt sqrt:
- original detector t=1 and all r' with |δ|≤**4×10^-6**, H-distance strict margin >2.4825×10^-6;
- uniformly common mathematical t∈[1,1.20] and |δ|≤**5×10^-8**, H-distance strict margin >3.7680×10^-7.
No parameter experiment changed; these are same actual interacting system perturbation theorems based on original conditional premises and genuine contractive mass transfer.

## Status / replay

`node certify.js` uses directed integer rational calculations for mass coupling, protected cubic, Chernoff, finite N threshold and Hellinger physical-mass neighborhood. Source physical results frozen and linked, no new data. 

**Gate D still OPEN:** now actual R3 fixed-drive/fixed-lag cubic, finite-box detector and physical mass robustness, and optimal independent detection exponent ordering all rigorously certified conditional on old actual premises. True zero-field fixed-drive ξ critical family (or rigorous exclusion), same-family A/B exponents at actual fixed detector, independently measured z, physical Jp vs J² dominance and singular EPR still unresolved. R3 positive mass contraction not negative-mass critical proof. No Phase04, no confirmation/opened trials, no physical integrations.
