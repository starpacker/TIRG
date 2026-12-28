# 真实 R3 frozen A polynomial：稀疏 stationary moment / SOS 型严格可行证书

**范围**：真实独立校准 R3, actual binary64 r=1.4523611275675177,u=1,g=.02,H=−2.2997887474011196；真实 continuous Galerkin projector，123 real Fourier degrees，全保留 hidden modes。原 frozen A neutral closure f=X_aX_c,h=X_-b² (a=(1,0,0),b=(1,1,0),c=(1,2,0))。不挑 W、不用任何经验均值/代理、无新增物理样本、不打开确认、原 .004 不动。目标是 true short-current polynomial pairing N_A=<v,W>ρ。下文给真实总体的严格**宽区间**，不是符号认证。

## 1. Exact full polynomial and sparse scale preflight
Reality X_-k=conj X_k，actual drift
 b_k=−(Kk+r)X_k +g Σ_(q+l=k) (Kq+Kl−Kk)/2 Xq Xl −u/6 Σ_(p+q+l=k)XpXqXl +H δk0.
所有 sums 均 exact original R=3 sphere，Kk=9|k|²。对任意 monomial ψ，用 full generator Lψ=b·∇ψ+Δψ；complex Fourier convention diffusion cross contraction 2 per unordered pair k,−k（zero repeated 同样）。所有 stationary Eρ Lψ=0 由真实有限 R moments 与 localization 支持；不是 weak g 或 equilibrium substitution。

Target P=Re(f Lh)，因为 ∇f·∇h=0, Δh=0, 原 v=b−∇logρ，E v·(f∇h)=E P。Complex expectation 在 true cubic reflection invariant；对 neutral monomial 应用 full48 cube signed permutations 的 orbit equivalence，真实归一状态唯一且 homogeneous, isotropic generator commute，stationary expected orbit 同值。All polynomial coefficients exact Fraction。

规模：
- raw P 1073 monomials，neutral symmetry representatives583，degree4/5/6。
- 从 target 每个 raw monomial 所有 pair/triple reverse contractions（保持实际 Fourier sphere）生成656 distinct trial representatives：degree4 610、degree3 35、degree2 10、degree1 1；不提前删 hidden legs。
- 固定 source weighted-overlap rank top16 degree4/top8 degree3；加 exact fh、零模和全部 quadratic shell reps，总35 stationarity trials。每个 Lψ 生成真实 drift 的所有隐藏三元组，不截断。
- union support36,381 neutral symmetry representatives，其中 degree6 28,581，degree5 6,952，degree4 782。显示少量低 degree trials 已产生大量 hidden terms。
- dense real SOS degree6 Gram basis all monomials degree≤3 为325,500维，symmetric entries>5.29e10（float64约424GB；full dense matrix约848GB）。利用 translation charge block 后仍2663 blocks, max neutral block1242, symmetric entries78,344,575（约627MB，仅 Gram not constraints）；再做 cubic symmetry 不消除实际 polynomial constraints。当前环境没有 conic SDP solver (cvxpy/scs/clarabel unavailable)，不安装新工具或伪造优化证明。此处采取可严格核验的稀疏 AM-GM/SOS 型 feasible dual。

## 2. 真 radial moment bounds（无需经验量）
Z=||X||²=∫φ²，Q=∫φ⁴≥Z²，D_K=||∇φ||²。
Physical active radial coupling exact integration:
 〈X,gβ〉=−g/2∫φ² Δφ≤D_K/4+g² Kmax Q/4.
定义 c_q=u/6−g² Kmax/4>0 (binary exact)。由于 R3 r>0, |H|sqrt Z≤r Z/2 + H²/(2r)（平方非负）。
Stationarity L Z^p 后除 2p：
 c_q E[Z^(p−1)Q]+(r/2) E Z^p +(3/4) E[Z^(p−1) D_K]
 ≤ (N+2(p−1)+H²/(2r)) E Z^(p−1) = A_p E Z^(p−1).
由 Q≥Z² 得严格 recursive M2=A1/c_q; M1=upper sqrt M2; M3=A2 M1/c_q；G_p=(4/3)A_p M_(p−1) upper E Z^(p−1)D_K。全部 Fraction 加向外有理 sqrt：
 M1≤28.05676524684486, M2≤787.1820761165612, M3≤22439.662454366957;
 G1≤166.42778382606588,G2≤4744.243302018827,G3≤135207.2728016358.
这些常数保守，未从名义静态根缩小。

## 3. Sparse actual polynomial feasible dual
对 complex neutral monomial t，split indices into two words degree floor(d/2),ceil(d/2)，modulus 等于两 amplitude monomial 的 geometric mean。每个 amplitude word A=∏|X|²，original radial Z^p 中对应 positive coefficient c_A（nonzero conjugate pairs supply weight2）。在 cube orbit of A of size n_A 中其 expectation 同值，因此
 E A ≤ M_p/(n_A c_A),
 and if K-average>0, E A≤G_p/(n_A c_A Kaverage).
选择 all finite split pairs 的最强 Cauchy upper sqrt(bound_A bound_B)，用 upward rational sqrt。这个是严格 positive monomial/Cauchy certificate，可视为 sparse AM-GM / diagonal-SOS 型，没有假装求出了 dense global SDP。若 monomial conjugate-balanced 且零模功率偶，则 interval[0,upper]（nonnegative）；否则[-upper,+upper]；constant interval[1,1]。对每个 coefficient signed 加权，可算真期待区间。

选择 Lψ multipliers：用 exact rational piecewise-linear coordinate minimization 分别优化 upper 和 negative lower。每个 coordinate 是 weighted median plus linear tilt（term intervals mid/halfwidth），站立 feasible interval保证倾斜不 unbounded。全部 residual identity re-expanded independently and exact dictionary equality asserted。仅 source/rigorous moments 使用，不从既有实际数据训练。保留所有35 trial support与 coefficient outcomes；4 sweeps cap, 两侧第二 sweep 无改善。不是 claim global optimal。结果：
 raw target bound [−8697.490191645,+8677.928954261];
 sparse optimized interval [−8124.839530130,+8127.230348032].
实际唯一有用 multiplier=½L(fh)，其它候选最小点0 because hidden leakage cost. 可检验的 strict feasible dual，约6.5%改善但显然远不足以判断 signed mixed current。

## 4. 更强的 aggregate orbit block certificate — 约20倍收紧
仍 same frozen W，通过 exact stationary L(fh) 选择 η=2(Kb+r)/(Ka+Kc+2Kb+4r). Subtract η L(fh)，真实 harmonic drift terms 点态严格抵消（φ derivative complex conjugate contractions都不存在）。剩余 Wsol 三项在 k=-b,a,c，degree3 words；field constant H e0 不在这些 k，但已保留原 actual full drift 与 stationary H effects in moments。对于任何 original field:
  |β_k|≤D_K  (|9 q·l|≤sqrt(Kq Kl)，Cauchy; actual all projected pairs).
  |(Pφ³)_k|≤∫|φ³|≤sqrt(ZQ).
Full cube orbit average 中每个 W word amplitude square 根据上节正 radial coefficient，average |word|² ≤ Z³/(n_A c_A)。Cauchy 给 weighted sum average |W_i|≤C Z^(3/2)，C=.0973497521397916 upper exact rational JSON. 故
 |N_A|≤|g| C E[D_K Z^(3/2)] + (u/6) C E[Z² sqrt Q].
严格 retained radial identity E[Z² Q]≤A3 M2/c_q；by Cauchy E[D_K Z^(3/2)]≤sqrt(G2 G3), E[Z² sqrt Q]≤sqrt(M2 E Z² Q).
实际 unit physical constants gives active fee≤49.31151536568265, quartic fee≤364.0373195431408.
**最终数学严格区间 [-413.3488349088235,+413.3488349088235]**（exact rational endpoints in JSON, displayed decimal rounding only). 这是约20× narrower than sparse monomial certificate，且无需 huge density ratio、未知 active Hessian 或经验 moment fitting。仍远大于旧 nominal signal around1e−5，不能认证 true frozen W sign。Quartic hidden convolution response dominates 88%，精确指出瓶颈不是小 active term 或 finite sample optimization。

## 5. 判决
实际 full R3 stationary polynomial certificate 严格存在且可复核；无须未知 PSD solver。其 interval does not exclude zero。Current sparse basis high-degree hidden leakage and coarse radial bounds prevent sharp cancellation. To proceed, true low-charge conditional/moment constraints or rigorous sparse non-diagonal PSD/SOS blocks must dramatically narrow quartic contribution; no claim impossibility of full SOS hierarchy. Finite R actual short-gap nonzero conditional current elsewhere does not imply this particular fixed W positive. Gate D NOT PASS, no new physical data.
