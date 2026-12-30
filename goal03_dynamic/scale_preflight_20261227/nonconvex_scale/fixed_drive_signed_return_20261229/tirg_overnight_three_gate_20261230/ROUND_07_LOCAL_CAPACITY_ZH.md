# 实际 localized noise-channel capacity：从有限局域到增长局域数目的严格信息上界

**Gate D OPEN。** 这是 ROUND06 的实质强化：不需要 fixed-bin slow slice entropy 常数的次序极限即可直接约束任意真实初态标签；可量化需要增长多少局域探头，同时将有限 UV 背景正交的奇异 EPR 下界拓展至缓慢增长的局部观测数。无新物理积分。

## 1. 任意实际初态标签的直接 MI 上界（无需先离散化）

令实际原稳态开始于 t=−t0（固定 t0>0），任意初态可测标签 Z_start（甚至整个初态），随后 Y 为固定数量的 ROUND06 真实局域观测。对每一个条件初态分布 μ_z，路径 shift Φ 从 0 开始，控制能量 conditional 上界
 D((μ_z)_δ||μ_z) ≤ (V/4) E[∫||u_δ||² | Z_start=z]。
真实 conditional 初态可能任意非平稳；shift theorem 在相同 conditional 初态启动，停止控制能量即可，不借用 conditional stationary。在标签上平均后，**右边恢复真实原平稳的无条件能量**，≤C_L，与 R 无关。无须逐个条件标签成本一致，无须 f mass 下界。

κ 为 d 维单位 cube 的均匀 shift distribution，μ_z*κ density≤2^(−d)。由 KL 第二参数凸性和翻转 shift：
```
E_z D(μ_z || μ_z*κ)
 <= E_{z,δ} D(μ_z || (μ_z)_δ)
 = E_{z,δ} D((μ_z)_(-δ) || μ_z) <= C .
```
因此 E_z h(Y|z)≥ d log 2−C（有限熵通过 bounded shift convolution；有界二阶矩确保 entropy upper），而原无条件 h(Y)≤C_d。得到 **I(Z_start; Y)≤C_d'**，对任意真实初态标签、非离散标签亦成立。没有 small shrinking-bin 误用、没有逐标签常数依赖。此法直接给出固定有限局域观测在后续有限物理窗对整个初态所能携带的信息有限；若含 t_start 同时刻观测则该 shift 不成立，须保留固定正时间间隔。

ROUND04 的真实慢标签 Z(0) 与 Z_start 在概率中接近，故任意仅固定有限下游局域观测且正概率解析 Z(0) 的 estimator 也解析 Z_start；实际正规无原子边缘的 uniform small-ball 使二元 KL 下界发散，与上述直接 MI 上界矛盾。这一证明甚至不依赖 zero-mode slice translation 或逐 bin slow moment cap。

## 2. 空间增长测量数 d_R 的线性容量上界

取同一种 high-annulus 局域线性探头（例如 P_H X(x)），位置 x_j 是物理环面上任意固定最小间距 L0 的 deterministic 集合，d_R 个，可随 R 增长。用固定光滑正谱窗 W 支撑在真实 H 内，物理核 K_R Schwartz periodicization；其 (Gram) G_ij=K_R(x_i−x_j)，对角一致下界>0。固定足够大 L0，因 packing bound 与 Schwartz 衰减，off-diagonal 每行绝对和≤对角一半，与 d_R 和 R 无关。于是 Gram inverse 的 ell∞ 与 ell² norm 一致（Neumann series 与 real symmetric）。给任一 shift δ∈[-1,1]^d，令 Φ=Σ (G^-1 δ)_j K_R(x−x_j)。则 L_i(Φ)=δ_i，Schwartz translate summation 给 uniform ||Φ||∞、||DΦ||∞、||KΦ||∞；Parseval 与 Gram upper（W²≤C W，物理 κ≤1）给 normalized
 ||Φ||²+||DΦ||²+||KΦ||² <= C||δ||²/V <= C d_R/V。
相同固定 ramp（或固定有限多个时刻重复 probes）下，原真实控制能量 V E∫||u||²≤C d_R（只需 actual X^4 与 DX² 点态均值，即未条件化的平稳 Q,G）。于是平均 conditional shift KL≤C d_R。原每个 local probe 无条件二阶矩 ≤C，h(Y)≤Σ h(Y_i)≤C' d_R；cube 卷积的 log volume =d_R log2。由第1节直接
```
I(Z_start;Y_R) <= C_* d_R .
```
C_* 不随 R、测量位置的数量、初态标签分辨率改变。若 fixed true critical normalized soft label 有实际 uniform density cap，且 estimator 用这些 probes 对 Z_start 以至少 p>0 概率精度 δ_R→0，二元事件 KL lower ≥p log(1/(Cδ_R))−log2，故
 d_R >= c_p log(1/δ_R)−C_p。
特别若真实 Abel clock 给多项式 slowness（开始前固定时间的 label error O(R^-r) in L²），且 ROUND04 decoder 有多项式精度，那么能替代两个全局隐藏 averages 的上述 local probe 数据必须至少增长为 Ω(log R)。若没有小球速率，仍需要 d_R→∞。不能把此下界夸张成需要体积级探头；actual hidden source 是全球统计，仍可能满足该必要条件，不排除原临界点。

## 3. Gate 3：缓慢增长的局部 UV 背景正交后保留 soft EPR 幂指数

对 Z_e=ψ_e/sqrt(S_e)，实际规范分布若具统一 density cap 和固定 bounded interval 正质量，φ=tanh Z_e，则在该 interval 内 φ 小球 ≤C δ；对任意 bounded Y predictor g，error D=E(φ−g(Y))²。若 D 很小，取 δ=D^(1/4)，Markov 给在上述 interval 内解码成功概率≥p0/2，且 product event ≤Cδ（inverse tanh 在该 interval Lipschitz）。binary KL ⇒ I(Z_e;Y)≥(p0/8)log(1/D)−C。结合第2节 earlier soft label 初态信息上界得
 E Var(tanh Z_start |Y) ≥ c exp(−C d_R)。
若实际真实 soft slowness 在固定物理 pre-window 具有多项式 L² rate，而 d_R=o(log R)，则 conditional expectation 是 L² contraction，Z_start→Z_e(0) 的 L² 差 o(R^-s)，故 tanh Z_e(0) 的 conditional estimation error 仍 ≥R^-o(1)。这是 finite local count 的真正扩展，不用整个 high annulus conditioning。

沿 ROUND06 的 exact curl-work orthogonal projection，Y 为上述 instantaneous linear high-annulus probes，soft e 不在它们测量空间。∇_H p(Y) score bound 与 d 无关（≤E||s_H||²），conditional covariance D_e≥sqrt(S_e) E Var(tanh Z_e|Y)。故
 J_perp^Y ≥ R^-o(1) χ_e/R²，
若 independently proved χ_e=R^(2−eta_stat+o1), T_corr=R^(z+o1)，correlation-time 贡献 ≥R^(z−eta_stat−o1)，正交**所有这些 slowly-growing local UV probes 可测向量**。不能换成 arbitrary full H-only function；若 d_R≈V，上界无助。也没有把这一子空间 EPR 当作全部 singular EPR。

Gate2 的实际固定帧 A/B 仍需真实系数；上界说明有限局域噪声观测与真正宏观 force decoder 的信息预算不同，不能将有限相机时间箭头等同恢复力的全部隐藏信息。仍无实际真临界存在/排除和实际跨尺度指数证明；原模型、原协议不变。