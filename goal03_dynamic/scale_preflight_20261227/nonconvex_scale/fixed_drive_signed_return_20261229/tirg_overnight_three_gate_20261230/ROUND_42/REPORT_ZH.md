# 夜间并行轮 42：真实低波热背景不可消失；全 low block 及原五帧 posterior 的严格创新下界

**Gate D OPEN。** 0 新物理积分、原 cutoff / fixed drive / cameras、确认集均不变。本轮解决 ROUND41 小背景路线的一个实质障碍：固定比例 low cube 的实际低热背景不可能趋于零。它不是临界性反证，而是精确定量否定把该背景忽略后的证明策略。本轮还把真实方向 Fisher 由 ROUND31 的未知常数压到显式随波数的 1.30+9k，并推到任意高场条件及真实固定电影的末帧创新。

## 1. 真 stationary directional Fisher 数值界

沿原 3D M1（V=R^3）令 k=physical wave number squared∈[0,1]，e 为规范 real cos/sin Fourier direction（含零模）。b=−9K X+tX−P X³/18+aP|DX|²，t=−τ∈[0,.234]，a<.31177。真实平移、cubic group symmetry（唯一有限 R 正稳态）给 E X²=z、E X⁴=Q、E DX=E X²DX=0、E DX⊗DX=(G/3)I。ROUND12/41 actual z<7.71,Q<59.38,A_grad<4.81,n<4.189。Radial stationarity + Q≥z²:
  9G≤n+.234 z−z²/18+a sqrt(A_grad G)
     ≤4.189+4.5(.234)²+.31177 sqrt(4.81 G).
在 G=.55 右侧 <4.95，差随 G≥.55 严格增，故实际 G<.55。完全不取高 clamped reference。

C_e=−E<e,Db e>=9k−t+z/6，令 λ=9k−t。
由 P orthogonal contraction，直接展开未投影 Db e=−λ e−X² e/6+2a DX·De：
  B_e=E||Db e||² ≤ λ²+λ z/3+Q/36+4a²G k/3.
所有 active/linear/cubic cross terms 的 expectation 消失源于实际 translation，不需要局域 Gaussian。对零模 De=0 同式。
写 Cmax=9k+1.285。用 λ²≤(9k)²+.234²，λz/3≤23.13k，Q/36<1.285²，4a²G/3<.072；
  B_e ≤ Cmax²+.055+.072k < (Cmax+.03)².
最后不等式直接比较 .06 Cmax+.0009≥.078+.54k。

ROUND31 真 martingale terminal score identity（不是 Gaussian proxy）对任意 T：
 −s_e(X_T)=E[sqrt(V/2) ∫(θ'e−θ Db e)dW|X_T].
选 θ(t)=sinh(bt)/sinh(bT)，b=Cmax+.03，θ(0)=0 θ(T)=1。Itô isometry：
  E s_e²/V ≤ .5∫[θ'²+2 C_e θ'θ+B_e θ²]
              ≤ .5(Cmax+b coth(bT)).
T→∞ gives **E s_e²/V ≤ 9k+1.300** eventual R。有限 T 同时有
  E s_e²/V ≤ 9k+1.300+δ_T,
  δ_T=10.315/(exp(2.63 T)−1).
这里用 b≤10.315，b≥1.315。与全谱 trace bound 28.02 V² compatible，不把 total Fisher 当每模。平移群使 score covariance 在 real Fourier basis 对角（同一 conjugate real pair 的 rotational covariance 为 scalar），于是 matrix F≤V diag(1.30+9k).

## 1. 任意隐藏条件下的 thermal background 底噪

取任意实 Fourier 子块 U，H 为补块（或者 U 外的任意可测信息），conditional score in U when conditioning full H is original P_U s. 设 Z=U−E(U|H)，conditional IBP gives E[Z (P_U s)^T]=−I；Cauchy matrix (Schur complement of joint covariance)：
  **E Cov(U|H) ≽ [E(P_U s)(P_U s)^T]^{-1}
                ≽ (1/V) diag[(1.30+9k_j)^{-1}].**
可测 H 若更少信息则由 total covariance inequality 同样成立。无需 mode independence、条件 Gaussian 或假设 clamped law 跟踪实际 law。每个 Fourier mode 即使其余整个原真实场已知，仍有该不可预测 innovation variance。

对 ROUND41 固定数学 low cube L_β（|k_i/R|≤β，β≤.30），移除 q，Z 为其实际 nonzero low field。d_R/V→8 β³，mean physical k (squared magnitude)→β²。Jensen：
  liminf E||Z||₂² ≥ 8β³/(1.30+9β²).
甚至 E||Z−E(Z|H)||² 同一个 lower（H=全部 high Fourier field 以及 q）：
| β | strict liminf lower second moment |
|---:|---:|
|.218|.04797|
|.22|.04908|
|.224|.05133|
|.23|.05480|
|.24|.06081|
|.25|.06711|
|.26|.07367|
|.28|.08756|
|.30|.10236|
且 E||Z||₄⁴≥(E||Z||₂²)²。此下界适用于真实任意 τ_R in original window，无条件于临界性。举例 β=.218 即使高场提供最优预测，非零低背景 RMS 仍 ≥.2190；β=.30 ≥.3199（数值略向下舍入）。

**对 ROUND41 的实质修正**：固定 β 正号 high reference 的充分条件 E||Z||₄⁴→0 本身在原有噪声下不可能，即便 m→0、Var q→0 也不行。故此前 conditional entropy obstruction 是逻辑上有效的 implication，却不构成真实临界轨迹反证，不能继续将小 β 固定比例理解成消失 background。β_R→0 可避开这一底噪，但原 common metric uniform high contraction 需要固定非零 physical lower wavenumber in t>0 window：甚至 passive deterministic X=0 derivative t−9k 在 k<t/9 的高方向正，不能把原 pathwise contraction 证明直接外推至 β_R→0。真正必须控制**有限低背景对高 clamped odd/even generation field 的作用**，或另证 random conditional coercivity，而非再做 q→0 的无背景渐近。

## 1/3. 整个真实 soft block 的 hidden force budget，去掉逐模独立假定

令 U 任意真实 Fourier block，g=E[b_U|U]，r=b_U−g，s_m=E[s_U|U]，h=s_U−s_m；marginal current j_m=g−s_m/V stationary divergencefree。E j_m·s_m=0 via marginal stationarity integration by parts (finite-R tails). 真 full IBP:
  E b_U·s_U=Σ_{j∈U} C_j,
  E g·s_m=I_m/V, I_m=E||s_m||².
因此
  E r·h=Σ C_j−I_m/V,
  E||h||²=I_U−I_m, I_U=E||s_U||².
Cauchy gives exact block bound
  D_U=V E||r||² ≥ (Σ C_j−I_m/V)² / [(I_U−I_m)/V].
用本轮 I_U/V≤Σ(1.30+9k_j)。若真实 regular slow block 已另证 I_m/(dV)→0 且 max k_j→0，ROUND12/27 true restoration Λ=z/6−t≥.098，则 liminf D_U/d≥.098²/1.30>.00738. 这不需要 block 内条件 score/force 统计独立，不把边际 scalar regularity 假设偷换成 full-block regularity。均摊每软方向至少 positive hidden force risk；仍非 current EPR 本身，且真正临界 block regularity、conditional hidden field 尚需证明。

## 2/3. 原真实五帧终端的条件 Fisher 与 posterior innovation 下界

上述 terminal identity 可以对**此前整个真实历史**作条件：取 t0 为倒数第二帧时刻，T 为最后一段真实 physical gap；过去（含所有先前真实 latent states/observations）作为 initial sigma-field。对 terminal test g(x,past)，同一 backward commutator 和 martingale covariance在每个过去条件下成立，联合 score 是 conditional density X_T|past 的终端方向 score。将 conditional Jensen 再对真实 past 平均，stationarity 让 B_e,C_e 完全相同，故 Fisher trace/directional bound 依然是 V(1.30+9k+δ_T)，并不依赖混合时间或 Markov camera 假设（conditional law of X_T | past 由完整原过程确定）。

在末帧同时观测原 Gaussian readout Y=M X_T+N, N~N(0,Σ_N) independent。给定任意 complement H_T 和过去，posterior score along U =
  terminal conditional score + M_U^T Σ_N^{-1}(Y−M X_T).
后项条件于 actual X_T,past mean0，所以 joint Fisher 精确加 M_U^TΣ_N^{-1} M_U。终端条件的 score matrix 亦因全历史联合平移对称的 expectation 在 real Fourier basis 对角（若过去含 arbitrary non-equivariant partial observations，可先给出全部真实历史，后再 data processing）。从相同 Schur/Cramer–Rao argument：
  **E Cov(U_T | H_T,past,Y) ≽
   [V diag(1.30+9k_j+δ_T)+ M_U^TΣ_N^{-1} M_U]^{-1}.**
原 h engineering .004 对应 physical T=.004(R/3)²（κ=R/3，若以 R-based rescaling 记 gap 相应常数变换；只用 T→∞）。对 raw camera normalizations M∼sqrt R, frozen independent noise precision O(1)，terminal readout Fisher O(R)≪V=R³；首非零波数 k∼R^-2，故每 soft mode terminal posterior variance floor ≥(1.30+o(1))^-1 R^-3。即使所有以往的完整 latent frames 与同一终端 hidden complement 都作为 oracle 仍如此；实际原 noisy movie 更不能突破它。若另证 normal critical S∼R^(-1−η)，则 standardized residual floor order R^(-2+η)，排除过快的 latent reconstruction 假设。它支持独立 clock/hidden-memory audit，**不是** KL arrow lower、相机 A/B 次序或 θ proof；末帧的 innovation 不等于 time-reversal asymmetry。

**结论**：本轮 actual low-background floor 和 full posterior bound 是原模型的统一非代理证明。第一关不能用固定 cube 消失背景走捷径；第二/三关 actual same-family full movie sign、independent z 与 J²/Jp competition 未关闭。Gate D OPEN，不启动 Phase04；零新 integration。
