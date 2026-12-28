# 真实 finite-drive conditional tail Laplace 与原 B 真可见条件流非零

范围：原实际 finite Fourier Galerkin 固定物理 g,H,r,u，原 noisy A/B camera；采用 root 已证 actual steady tail Kato bound，不替换实际 invariant law。No new physical acquisitions, confirmation, Phase04 or Gate D. 新定理是 actual B 条件概率流在 R3–6 非零，以及 mathematical sufficiently-short gap 方向响应，不是已证冻结 h=.004 或跨尺度统一 θ。

## 1. Independent audit: stationary tail barrier and nonperturbative parity identity

Root tail potential V=U−χ3−χ2，G=∇U4，B2=physical quadratic active force，G·∇χ3=B2·G，G·∇χ2=−(B2−∇χ3)·∇χ3。Stationary L* exp(−V)/exp(−V)=|∇V|²+b·∇V−ΔV−div b. Degree5,4 exact cancel, remainder O(||X||³) uniformly directions for fixed cutoff, provided prior χ3 C³/χ2 C² annular transport (previous root/agent derivation with quartic Hessian positive away zero). Radial derivative 2∇V+b has leading G, Euler Jensen gives ≥u t³/6. Subsolution fast exp(−V−Ct) L*>0, supersolution slow exp(−V+Ct) L*<0: correct signs. Kato convex positive-part distribution inequality for divergence diffusion (zeroth −div b multiplication term commutes) and exhaustion cutoff, integrable f+ bounded by true ρ polynomial moments or explicit quartic barrier, establish no boundary positive part without assuming tail ratio. Thus valid true
 logρ(X)=−U4(X)−U2(X)+χ3(X)+χ2(X)+O(||X||)
where physical H first degree included in remainder or U. Uniform directions finite R only. No derivative bound on O(t); later proof uses weak derivatives, not pointwise tail differentiation.

Parity exact identities also audited: ρ±,ρs,d, Js,Ja (normalized Vs,Va), d odd; δρs Vs=δρs Va=0, Vs=Psol(db1); Va=(1−d²)b1+dVs−∇d. Reference odd stationary drift construction from mixture of original forward/reverse drifts, finite energy + superposition and local smooth uniqueness correct with stationary initial law, not all-point uniform mixing. δ± formulas correct. Telescope chains select actual adjoint on left/forward right; R conjugacy ensures averaged physical contrast =2Σ〈Vs,Ws〉+〈Va,Wa〉, subtract pure odd reference sum exactly0. Does not force each individual signed gap to be zero. Fisher I_d regularized atanh argument valid; cross term d C·∇d/(1−d²) integrable by Cauchy from I_d,E_def. Drift squared avg=I_d+E_def. JS reference minimizer inequality and Gaussian density floor imply stated KL core multiplier 2B/tanh(B/2) plus tail (no KL triangle). All remain bounded by global parity hidden energy, not quantitative actual camera scaling. No algebraic error found within stated stationary/entropy/domain qualifications.

## 2. Conditional Laplace principle at large observed amplitude (true density)

Fix real observed linear subspace O (span original three complex modes), orthogonal hidden space H, unit normalized visible e varying in compact away0. For visible x_o=t e define unique quartic minimizer
 x_*(e)=e+y_*(e), y_*(e)∈H minimizing Q=U4 on affine subspace.
Existence coercivity Q≥u||X||⁴/24, strict convexity; true quartic Hessian ≥c_R||X||² I (finite-dimensional product of nonzero trigs not identically0 + compactness), hence H_hh=D²Q(x_*)|_H>0, G_h(x_*)=0; smooth graph by implicit function. Write hidden coordinate y=t y_*+z. Tail expansion for bounded z:
 logρ(t x_*+z)=−t⁴Q(x_*)+t³χ3(x_*)
 +t²[χ2(x_*)−U2(x_*)−½ z·H_hh z+χ3_h(x_*)·z]+O(t),
uniform compact e,z. Unique quadratic maximum z0=H_hh^-1 χ3_h(x_*).

To justify actual concentration not just formal saddle: strong quartic Hess ≥c||X||² along hidden segment (visible part fixed te) implies quartic excess Q(t x_*+z)−Q(t x_*)≥c'(t²||z||²+||z||⁴), uniform e compact. This follows Taylor integral Hess plus ∫(1-s)||t y_*+s z||²ds≥c''||z||² (min in y* explicit). χ3 difference growth ≤C(t²||z||+t||z||²+||z||³), χ2/U2 diff ≤C(t||z||+||z||²), tail remainder≤C(t+||z||) by root Kato. For large t absorb quadratic/cubic via quartic lower and retain −ct²||z||²−c||z||⁴+C t²||z||+Ct. Outside sufficiently large fixed ||z|| tail relative to conditional partition at z0 decays exponentially at speed t²; inside compact use unique quadratic maximum and uniform O(t). Therefore actual conditional z→z0 in every finite Lp, uniformly e compact. This proves conditional means and higher moments without unknown actual density derivatives or Gaussian approximation.

Marginal log tail:
 logρ_O(te)=−t⁴ Q(x_*)+t³χ3(x_*)+t²[χ2(x_*)−U2(x_*)+½χ3_h·H_hh^-1χ3_h]+O(t).
For lower integrate ball radius1/t at z0 (log volume O(log t)); upper max quadratic with O(t) plus exponentially controlled tails. Uniformity finite R. Can differentiate leading terms only in distributions, not directly differentiate O(t).

Actual conditional drift:
 E[b_o|x_o=te]=−t³G_o(x_*)+t²[B2_o(x_*)−H_oh z0]+o(t²),
since G homogeneous cubic, B2 quadratic, lower U2/H degree1/0, z moments converge. Derivative of quartic marginal Q(x_*) w.r.t visible e is G_o because G_h=0. Graph derivative dy_*/de=−H_hh^-1 H_ho. Consequently visible derivative χ3(x_*)=χ3_o−H_oh z0.

Let c_O(x)=E[v_o(X)|X_o=x], actual conditional stationary current velocity. In weak derivatives c_O=b_cond−∇_x logρ_O, true finite Fisher controls integrability (conditional score is marginal score). Set
 L_t(e)=[logρ_O(te)+t⁴Q(x_*(e))]/t³.
Then L_t→χ3(x_*) uniformly, hence distributional ∇_e L_t→∇_e χ3(x_*), no unknown tail derivative. Combining drift asymptotic yields actual
 t^-2 c_O(te) → Vtail_o(e):=B2_o(x_*)−χ3_o(x_*)   in distributions on visible compact-away0 domain.
Thus Vtail projected nonzero at some e rigorously implies actual c_O not identically zero. This is a genuine conditional stationary current result—not merely hidden v_p. Conversely possible cancellation of leading term still allows smaller current.

A internal R (field reversal×πe_x translation) fixes all A visible coordinates, unique quartic minimizer also R-fixed. B2, ∇χ3 transform R-odd, so their visible components vanish at x*. Hence Vtail_A=0 identically at t². Next t order needs more than present O(t) log tail: z concentration error merely o(1), O(t)-bounded remainder varying on t^-1/2 scale may shift hidden mean by O(t^-1/2), whose drift contribution t² H_oh z dominates t. No claimed quadratic order A from χ2 alone; need sharper tail derivative/conditional mean or actual weak signed PDE. χ2 matters but does not by itself determine next local correction.

## 3. Exact nonzero camera B tail projected curl for actual R3–6

B visible mode choices a=(1,0,0), b=(1,1,0), c=(2,1,0)=a+b (cos signs immaterial), use real orthonormal cosine basis E_k=√2 cos(k·r). At e=E_c (visible pure highest ray), 3c outside all R3,4,5,6, so actual quartic G(e)=αe, α=u/4; hidden minimizer x_*(e)=e. This is exact for original projected quartic, not continuum. Let H=D²Q(e)=(u/2)P E_c² P, B=B2. Differentiating transport G·∇χ3=B·G with homogeneity χ3 degree3 gives actual d=∇χ3(e):
 (H+2α I)d=H B(e)+α DB(e)^T e.
Then Hess C=D²χ3(e) obeys Sylvester
 H C+C H+α C = Rhs,
 Rhs(v,w)=α〈e,D²B(v,w)〉+〈DB v,Hw〉+〈DB w,Hv〉+〈B(e)−d,D²G(v,w)〉.
D²G(v,w)=u P E_c v w; D²B(v,w)=2g P ∇v·∇w. Derivation uses C(e)e=2d, D³χ3[e,v,w]=C[v,w] by homogeneity; prior C³ valid. H>0, unique solution. H Fourier blocks couple only shifts ±2c. Thus for directions a,b, small disjoint real cosine blocks suffice; no sine coupling by spatial inversion. d only zero/2c block. Graph tangent J_a=e_a−H_hh^-1 H_ha (similarly J_b); projected Vtail curl derivative
 ∂_a(Vtail)_b−∂_b(Vtail)_a
 =e_b^T(DB−C)J_a−e_a^T(DB−C)J_b.
For R3 hidden coupling absent, Hess symmetry alone leaves bare physical curl. For R4/5/6 explicit hiddens must be included; exact rational and sqrt2 algebra below. u cancels, g overall linear.

Exact script uses actual K=9|k|² and cosine/constant Fourier dictionaries. Verifies G(e)=αe on full mode basis, d source only fixed Z block, exact Sylvester residual0, actual graph tangent hidden H equation0. Results:
|R|a cos block|b cos block|unit g projected curl|
|3|(-1,0)|(-1,-1)|−9√2|
|4|(-3,-2),(-1,0)|(-3,-1),(-1,-1)|−54√2/5|
|5|same|same|−54√2/5|
|6|(-5,-2),(-3,-2),(-1,0)|(-5,-3),(-3,-1),(-1,-1)|−117√2/10|
Cosine representative canonical signs omitted z=0. R4/5 graph coefficient hidden -1/2 each; R6 two hidden coefficients -1/2 each; all retained. R3/4 d zero-mode=45/2 unit g, R5/6 d2c=45√2/2 and zero-mode0. Full coefficient ledger in JSON. Bare physical curl of DB alone −9√2 all R (orientation e_a,e_b fixed). All four projected curl exact nonzero for physical g≠0. Thus Vtail_o cannot vanish identically in B visible domain, and §2 proves actual **conditional projected stationary probability current** c_B nonzero for R3–6, not just full hidden coordinate current. No assumption that actual Gaussian p matching transfers. R≥7 pure c no longer quartic ray due retained 3c; no uniform extrapolation.

## 4. Actual original noisy B five-frame short-gap consequence (not frozen .004)

Given true stationary current c_B(O)≠0 at finite R, finite signed measure ρ_O c_B has nonzero Fourier transform. Under independent Gaussian detector noise Γ>0 (original gains invertible, absorb them into O), convolution of finite signed measure is injective, so camera-smoothed current nonzero. For n=5 identical detector noise frames at h=0, let Ȳ=Σ_i Y_i/n and C=Σ_i (i−2)Y_i; at h=0 C independent of (O,Ȳ), Cov C=S2 Γ,S2=10. Actual stationary small-gap forward-minus-reverse density derivative D has
 D(y)/p0(y)=2 E[c_B(O)|Ȳ]^T Γ^-1 C
(from exact generator product rule and divρ v=0). Bounded smooth characteristic conditional kernels allow weak derivative at0 with actual drift/Fisher moments; no DQM required merely for witness response. Choose bounded reversal odd F(Y)=f(ξ·Ȳ) sin(η·C), f=cos or sin. Then exact weak derivative forward-minus-reverse expectation
 Δ'_h E F|0 = 2 S2 exp(−S2 ηᵀΓη/2) η·E[c_B(O) f(ξ·Ȳ)].
Last factor Fourier transform of actual current measure times exp(−ξᵀΓξ/(2n)); some ξ,η yield nonzero. Thus Pinsker gives liminf_{h→0} I_B(h)/h²>0 (actual finite-drive actual invariant, finite R3–6), regardless DQM. This proves there is a nonzero actual visible direction for sufficiently short engineering gaps, but threshold unquantified; cannot assert original h=.004 included, and no camera change authorized or performed. Actual finite-gap current could suffer time cancellation; uniform critical θ not obtained. A t² leading tail conditional current cancellation leaves actual A next term unknown.

## Scope and next proof

This is substantial qualitative strengthening over previous actual full low coordinate v_p nonzero: original B conditional observable current nonzero at finite R3–6 and exact true-tail mathematical route, no Gaussian substitution. Tail constants may grow huge with R, and witness may reside in extremely rare visible tail; do not infer useful population KL size, time-normalized critical exponent, or A p/J dominated movie. Next need quantitative typical-state conditional signed projection or actual finite-h lower, and uniform R extension beyond pure c ray; no new physical states collected.
