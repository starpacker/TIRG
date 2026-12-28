# 原 A/B 可见概率流的 score-free 有界五帧见证与有限 lag 余项
真实 actual R3–5、原相机 gain/noise，全部旧已获准无序静态全场。没有新物理样本、没有恢复电影顺序、没有打开确认集。目标判断实际可见短时阶，不把静态代理等同原 h=.004。

## 1. 完整有噪五帧 first derivative 的实际 transverse characteristic
O=CX 为冻结 real standardized camera coordinate, Γ 独立 detector noise covariance, Y_i=O(X_ih)+N_i。令 Ȳ=ΣY_i/5, R_Y=Σ(i−2)Y_i，S2=10。stationary 短时 h=0 的 forward−reverse derivative 对 bounded reversal-odd T=sin(ℓ·R_Y) f(Ȳ) 满足
 d_h Δ E T|0 = 20 exp(−10ℓᵀΓℓ/2) ℓ·E[c(O) f(O+N_(Γ/5))],
 c(O)=E[DO v|O].
这是所有五帧的 exact first temporal derivative，不是单帧 movie KL。可由已证明 multi-frame density derivative 或 bounded smooth product differentiation+stationary IBP 得出；at h=0，R_Y 与 Ȳ 独立，Gaussian truncated moment E[R_Y sin(ℓR_Y)]=10Γℓ exp(−10ℓΓℓ/2)。

若 underlying Fourier k 与 ℓ satisfy ℓᵀ CCᵀ k=0，则
 E[(ℓ·Cv)e^(ik·O)] = E[(ℓ·Cb)e^(ik·O)]
严格 score-free（stationary weighted IBP，diffusion term iℓᵀCCᵀ k=0）。对本次冻结 menu，ℓ沿某 mode 的 cos/sin coordinate，f 完全独立该 mode，故自动满足。f 的噪声 attenuation 由有限 Fourier coefficients 乘 exp(kᵀΓ k/10) 正好逆补偿，绝对系数和 B 归一确保 |T|≤1；ℓ_i=1/sqrt(10Γ_i), λ=.75（只用原 closure geometry/source-only λ，未按实际旧根挑频率）。
A n=(1,2,1)，仅 a/c 单腿 endpoints；B n=(−1,1,1)，三 endpoints。W_x=Re∏ other z_j^λ^(|n_j|), W_y=−sign(n_i)Im product，z_j^λ=sin λx_j+i sign(n_j)sin λ y_j。所有 W bounded，score-free. Freeze exact term menu file before loading old field files。

## 2. 真实无序旧根的名义诊断（不是严格总体 CI）
完整 48 cubic symmetry orbits +36 translations，均为严格同总体期望的对称平均，不增加真实 camera budget。对各 endpoint 的 raw E b·W，加入两项 exact stationary zero controls（L of bounded λ closure 与 L of raw polynomial closure），在另一根 fine 上只拟合 centered variance，冻结 held root coarse/fine。No response selection. 下表为实际 forward−reverse first derivative per unit engineering h（fine），非 h=.004 的符号：
| R | B root0 三项 | B root1 三项 |
|---|---|---|
|3| .546,.649,−.813 | .568,.547,−1.032 |
|4| .577,.657,−1.057 | .464,.701,−1.119 |
|5| .477,.589,−.685 | .411,.565,−.937 |
18/18 B nominal 方向一致，17/18 超过各自 2 nominal chain SE；held variance reduction 28.57–132.48× (含 A 36.2–78.69×)。A 两 endpoints 则不同根符号翻转：例如 R5 root0 −.0035,+.2526；root1 +.0157,−.3177。全部 12 项保留，**实际 A first temporal order 未排零**，B 也未由旧数据严格给出总体数值下界。但另有独立 actual tail-projection theorem 原 B R3–6 projected stationary current strictly nonzero，故 B 的 h→0 weak noisy score 非零已具真正数学证据；没有把这份名义 static 误认成严格 frozen movie。

## 3. 原 h=.004 的前向唯一二阶余项：无需 actual reverse score
对于 bounded character product integrated detector noise，P_h 为真实 forward semigroup，在真实 stationary L²(ρ) contraction。F(h)=〈M0 P_h M1 ... P_h M4〉, |M_i|≤1。令 G_r=∏_(j=r+1)^4 M_j. 右侧 identity 替换 telescope 得 F(h)-F(0)=Σ_r μ M0 P_h...M_r(P_h−I)G_r。对 G_r 用 exact Duhamel Taylor ||(P_h−I−hL)G_r||₂≤h²||L²G_r||₂/2; 对剩余 prefix 与 identity 差，再做 telescope（右 factor 是 product ×L G_r）。得到严格
 |F(h)−F(0)−hF′(0)|≤h²[½Σ_r||L² G_r||₂ +Σ_(s<r)||L((∏_(j=s+1)^r M_j) L G_r)||₂].
只需实际 forward generator 局部 polynomial moments，不计算未知 reverse score、actual LSI 或传播拟合。前后 contrast 对两原序/倒序直接相加，sin/cos 有限 coefficients 原样。
对于 linear chars M_a, M_b（吸收 detector 正常数），真实 camera coordinate generator diffusion D=CC^T, low b, low Jacobian J,
 L(M_a L M_b)=M_(a+b) [u_(a+b) u_b+i b_freq·L b−2 b_freqᵀ J D(a_freq+b_freq)],
 u_k=i k·b−kᵀD k.
真实 L b=Db b+Δ_config b，native full Fourier quartic/active derivative与 trace 全保留，完全可从旧静态状态计算。

**负结果：** 在原固定 B endpoint2 (index1) 上试 exact forward-only norm expression，标称 h=.004 时 first-order signal 约 .002–.003，但 nominal 二阶余项上界使用原最佳短时 ℓ ~355–360（太大，bound 本身可 >2）；若仅把 ℓ 固定缩小至 .25×，first derivative 乘 .39950，名义 remainder ~3.8–4.0，也远大于信号。两证书都没有 actual population moment fee，因此不能据此 PASS。说明必须使用 signed cancellation 或 exact OU reference 把普通漂移与 detector phase 的大项先消去，不能靠粗 Taylor bound 延伸 frozen lag。

可能的后续：用同 detector 的 exact Gaussian OU reference Q, B=L−L_G。P_h−Q_h=∫P_(h−s) B Q_s ds; second Duhamel 展开仅剩 B Q_t B Q_s 的双 residual（left actual contraction），Q_s char exact, Q_u(poly×char) exact Gaussian calculus。完整 movie 产品 telescope 同理。它避免本轮大量纯 OU generator powers，但仍需有号真实 stationary 与非Gaussian propagation residual，不宣称已有数值闭合。

复算 static_transverse_characteristic_witness.py 及 menu/结果 JSON；static_transverse_remainder_probe.py/JSON。未采任何新数据，Gate D NOT PASS。
