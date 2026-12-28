# 真实校准 parity-density 的被动双 Poisson 和 A mixed current 可计算证书

范围：真实 finite R 相互作用连续稳态、独立校准 r,H、原 A/B detector；不用新物理数据、不动原 .004、不混原 MH。以下为 actual stationary equations 的精确结果，不是用被动替代真实主动。R→∞ uniform 尚未证。此页先封存数学，再另做旧无序样本 nominal residual（不调 frozen W）。

## 1. 用已知实际被动 Gibbs 而不是未知实际主动 Hessian
令 μ0∝exp(−U) 为实际 r,u 的 even passive density，δ0 F=μ0^-1 div(μ0 F)（positive divergence convention），A0=−L0=−δ0∇，Eμ0 ∇f·∇g=<f,A0g>。原真实 b±=−∇U±b1，b1=gβ_phys+H e0；两条 stationary density ρ± 仅 R 共轭。令 a=ρ_s/μ0=(ρ_++ρ_-)/(2μ0), c=(ρ_+−ρ_-)/(2μ0)=a d。
a even≥0, Eμ0 a=1；c odd centered，|c|≤a；真实 fixed finite R log-tail expansion 和 Lipschitz remainder 给 a,c,∇a,∇c∈L^q(μ0) any finite q（quartic weight dominates e^{O(t³)}，非 uniform R）。

Sum/subtract true FP:
 A0 c=−δ0(a b1), A0(a−1)=−δ0(c b1).
Weak form <∇c,∇f>=<a b1,∇f>，a 同理。符号来自实际 currents:
 μ0^-1 J_+=(a+c)b1−∇(a+c), J_- =−(a−c)b1−∇(a−c).
因此
 aVs=c b1−∇a, aVa=a b1−∇c;
 aVs=Psol^μ0(c b1), aVa=Psol^μ0(a b1).
二者 μ0-div-free。已知 actual passive Hodge 足以给全部 true signed camera current numerator，不需未知 ρ_s Hodge。ρ_s 只出现在分母/coalescent observation law 以及实际 moment expectation。对于 original A visible detector dual W，
 <Vs,W>ρ_s=<c,b1·Psol^μ0 W>μ0 = Eρ_s[b1·∇A0^-1(b1·Psol^μ0 W)].
后式需要 ℓ∈L²μ0 或 bounded odd truncations convergence；针对 polynomial trial 下文不涉及未知 true Hodge regularity。Odd ℓ mean zero，不漏 centered inverse。

## 2. 实际 physical magnetic 与 thermal calibration 的双约束
b1=gβ_phys+H e0。对给定实际 a 定义 u=A0^-1[−δ0(aβ_phys)], h=A0^-1[−δ0(ae0)]，均 odd centered。c=g u+H h。physical mean M=Eρ+ X0=<c,X0>。D=<h,X0>=Eρ_s ∂0A0^-1 X0，若 D≠0，则
 H=(M−g<u,X0>)/D,
 c=g(u−κ h)+(M/D)h, κ=<u,X0>/D.
At a=1, h=X0 and D=Varμ0 X0 strictly positive. Actual D 不从 calibration automatic 假定；可由 |D−Varμ0 X0|≤||a−1||_2 ||∂0A0^-1 X0||_2 和已证 passive gap 给 sufficient lower。If D not priced, use denominator-free polynomial residual below。

原 calibration target ξ/L=.28，q_t=1+(2π·.28)^2。令 F_raw=X0²−q_t*(mean_{K=9}|X_k|²)；F_T=F_raw−Eμ0 F_raw even centered. 真 physical S0=Varρ+ X0, S1=mean shell variance (translation nonzero modes mean0)。R-even observable expectations ρ± identical，故
 T=Eρ_s F_T=M²+(S0−q_t S1)−Eμ0 F_raw.
这是实际 thermal constraint，不能把 finite burn/finite step 名义 ξ 作为 true exact zero，也不把 F_T 当 Ising primary。由 a equation φ_T=b1·∇A0^-1F_T odd, <c,φ_T>=T.
故 independent field+mass matching 对 actual odd density c 给 two exact linear constraints（rank 不自动保证）。
若 D≠0，ℓ⊥=ℓ−(<h,ℓ>/D)X0 kills exact H-source，φ_T⊥ similarly；T⊥=T−(<h,φ_T>/D)M。对 βcoef 任意，r=ℓ⊥−βcoef φ_T⊥，
 <c,ℓ>= (<h,ℓ>/D)M+βcoef T⊥+g Eρ_s[β_phys·∇A0^-1r].
Hidden kernel 受实际 b1 forcing 和两 calibration moments 共同限制，而不假定 B static projection injective。

## 3. Actual passive hidden residual 的 gap 与 signed high response
取 L 保留全部 Fourier K≤45（含 A/B 及低隐藏通道），Q=I−E_{μ0}[·|X_L]。真实 conditional high Gibbs Hess≥η_L=min_{K>45}(K+r)，因为 quartic Hess PSD。在 conditional high centered subspace，variational supremum over f gives ||A0^-1/2 Qe||≤η_L^-1/2||Qe||；不需 Dirichlet cross-block independence。低 residual 用 true passive global gap λ0。因此任意 centered e:
 ||A0^-1/2 e||≤λ0^-1/2||P_L e||+η_L^-1/2||Q_L e||.
可用逐级 Fourier cutoff martingale differences 的 telescope 进一步分块，不将 Q 均一低估为高阶 gap。全场 linear functional residual ≤|g| ||aβ_phys||_μ0 此式，但 a-weighted norm 可能随 R 增长。实际 signed gradient alternative:
 ∇c=a(b1−V_a),
 ||Q_L c||≤η_L^-1/2 ||a(gβ_phys,H−V_a,H)||_μ0.
Field H e0 无 high component，保留 high source−actual solenoidal cancellation。若高 cutoff ∼R, r≥−cR²，η∼R²，则 high inverse prefactor∼R^-1; g_R∼R^-1/2 gives first bound R^-3/2 times source/residual norms；绝非 overall scale 已证。低 hidden block 仍需真实 matching。

本目录重新执行 parent 原 exact rational two-scale certificate，但 r,u 改为实际 binary64 exact fractions（R3–5，u=float(R/3)，geometry exact integer sphere），全部256 intervals/tail、2×2 eigen enclosure 原方法，避免 decimal-r/binary-r 混用。结果 global λ0 lower 2.636144106782/1.855045435551/.756762654202 与原 rounding 相同。K≤45 block 57个 real Fourier degrees，high counts66/200/458，η_L lower (exact JSON rational) 55.4523611275675/53.9216080313527/52.0184051684753。相对于用 global gap 给 high residual 的 L²→energy fee 改善 sqrt(η/λ) =4.5864/5.3914/8.2908（比较两个已证 lower，非 actual inverse norm 比）。全局 λ0是被动 gap；不能替代主动 generator、也不能给 high coefficient 编造新尺度。

## 4. 最强可算证书：完全消除全场 aβ norm（无需 global active density comparator）
任取 smooth W（original A R-even），以及被动 Hodge trial φ。设 r_φ=−δ0 W−A0 φ=−δ0(W−∇φ), centered 由 integration by parts。Psol W=W−∇φ−∇A0^-1r_φ。
由 a equation，<c b1,∇A0^-1r_φ>=<a,r_φ>=Eρ_s r_φ，故被动 Hodge approximation error 不必取绝对，严格真实 signed even correction：
 N_A=<Vs,W>ρ_s=<c,b1·(W−∇φ)>μ0−Eρ_s r_φ.

取 thermal trial ψ_T，r_T=F_T−A0ψ_T even centered，<c,b1·∇ψ_T>=T−Eρ_s r_T。再任取 odd ψ、α、βcoef，定义
 r_ψ=b1·(W−∇φ)−A0ψ−α X0−βcoef b1·∇ψ_T
 odd centered by exact parity. 则精确
 N_A=α M+βcoef T+Eρ_s[b1·∇ψ−r_φ−βcoef r_T]+Eρ_s[d r_ψ].
最后未知 parity function 的残差严格有 |Eρ_s d r_ψ|≤Eρ_s|r_ψ|≤(Eρ_s r_ψ²)^1/2.
这是 denominator-free actual calibrated double residual；没有用 ||aβ||、未知 active Hessian 或 whole-field exponential tail。Hodge residual 与 thermal residual 严格有号，不能取绝对丢掉抵消。W polynomial、trials polynomial 时所有可见净项和残差均 true stationary moment integrals。若 ψ high-only, ∂0ψ=0 exact field neutrality；一般可减 X0·Eρ_s ∂0ψ，使 field inner product zero，同时更新 rψ。不需要先估 D>0。Optimization 可在另一研究根固定 ψ,α,βcoef 之后独立评估；切勿同一实际根挑 W/调噪声。
此式亦适用于 exact dual detector W (bounded smooth convolution vector)，然而此时需非多项式 approximation 严格 price。任意 chosen W witness 对 exact short-gap norm 给 lower via Cauchy；full upper 要所有 unit detector tests 同时有统一式。只有当 actual signed net term 的 lower 超过 residual upper，才能 strict nonzero/scale bound。旧无序 empirical moment 只提供 nominal enclosure; true stationary continuous expectation 仍需 rigorous bounding。

## 5. 高条件 Poisson 的进一步 signed cancellation
对 high residual e，选择 conditional high passive trial ψ_H（μ0 high coordinates given low），A_H=−δ_{μ0,H}∇H。Exact:
 <c,e>μ0 = Eρ_s[(gβ_H−V_a,H)·∇Hψ_H]+Eρ_s[d(e−A_Hψ_H)]
 = g Eρ_s[β_H·∇Hψ_H]+Eρ_s[V_a,L·∇Lψ_H]+Eρ_s[d residual].
后者因为 V_a true δρs solenoidal，partial high pairing 可移到 low，完全消去 high current 与 density-ratio L² norm。若 ψ_H 只依赖高模，low coupling 自动0；一般必须保留其 signed cost。该式是针对实际 conditional high source 的 exact projection interface，price 仅 true moments、low current、high residual；没有从 passive high Hess 自动推 active high response small。

未付账：原 .004 fixed true movie、真实 3D E/σ Wilson coefficient、uniform actual moment/error scale、A 全 test norm lower/upper。下一单独 nominal diagnostic 只用旧六无序 roots、frozen A W、cross-root trial optimization；本数学证书不依赖该数据。Gate D NOT PASS。
