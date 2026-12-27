# R5 真正定场有限活动：联合 score、forward 修正、gradient-tail Duhamel 与零和径向见证
2026-12-28 上海。原独立校准共轭场的真实连续平稳 R5 物理模型；真实 H、g、u、原固定工程帧距 .004、原三模 B 相机及已知 Gaussian detector 噪声。只对原批准的旧无序静态细步幅全场复算（训练 stride12 每根52；最终 stride4 每根152，SHA256 保持原收据），无新物理 acquisition、无确认集、与原离散 MH startup 不混用。

## 1. 三种修正首次在同一个独立 held 计算中联合
使用已在另一根旧静态数据冻结的 actual score reference r_d=j_t−δ_ref S_d，不再借用 passive weak-response 引导；两根 dense held norm .148890,.154726。已有 bounded OU correction u(t)=u0(t)+k(t)w，w 仅在另一真实静态根最小化 forward residual，按真实 L 计算。对于 forward error e，L² contraction E2≤∫||r_u||；其 sup 由原 Gaussian observable sup 和 correction k sup|w| 精确控制。使用 gradient-tail Duhamel 对同一 trial 逐个固定 gap 定价。实际物理 drift 含全部隐藏自由度。
对 time-integrated camera current W 的 gauge，**同一个 held trial** 的向量目标 W 在另一根静态数据上选低模 antisym/gradient 系数，再在 held root 复算真实残余（拒绝把另一根不同 trial 的系数用作同一证书）。只拟合向量残余 norm²，不按箭头符号训练。
R5 原三个单独 radial–closure pair：corrected held propagation error 第一根 (.00004989,.00005594,.00007728)，第二根 (.00004878,.00006587,.00007658)。相比原实际 noisy OU score price [.000548,.000774]，联合后约下降 8–13 倍。真实 current error 仍分别约 (.00008416,.00006481,.00007530)、(.00017678,.00008331,.00017350)。故单个 pair 尚未在 R5 获得正下界，特别是第二根高阶静态余量。

## 2. 固定联合 radial contrast 而非事后挑一个显著关系
定义唯一零和对照
    f_α(y)=−0.5 f_1(y)−0.5 f_2(y)+f_3(y), α=(−1/2,−1/2,1),
与原 B closure c(y) 构成实际带噪两帧差
    d_α(t)=E[f_α(Y0)c(Y1)−c(Y0)f_α(Y1)].
这是对第三模与前两模共同径向涨落的数学对照；只在开发数据上探索，不是新验收门槛、不因结果改变相机/噪声/时间/物理。α 在两个根、所有候选估计及跨尺度复核保持固定。不同单 pair 的向量误差不应加绝对值；把 W_α=Σα_i W_i 当单一向量，独立拟合联合通量 residual、以同一 α 线性传播和算分布真实 gradient tail，使负项抵消合法保留。梯度 sup 用 combined radial polynomial 的实际解析 envelope，forward error sup 用 combined observable 而不是三项粗相加。观测四阶矩为实际独立探测器的 tilted Gaussian noncentral moment 多项式展开；不把隐藏态四阶当成 detector 四阶。
对固定两帧 witness，通过 Hellinger + data-processing 得到
    I_movie≥d_α²/[4 sqrt(E f_α,obs^4 E c_obs^4)].
只有当下式的真实总体、连续误差被严格认证时才是严格 KL 下界。当前全部为 old static plug-in，time integration Gauss-Legendre nominal；2 chain SE 是**敏感性分析，不是置信界**。

## 3. R5 两独立根结果（单位 nat / 工程 gap）
|方案|根|有符号 d trial|actual current error|实际 propagation error|nominal KL 下界 μnat|再减 2SE μnat|
|---|---:|---:|---:|---:|---:|---:|---:|
|exact noisy OU|0|0.00018266128|6.6109631e-05|0.0001085824|0.000269111|0|
|exact noisy OU|1|0.00021048944|8.8016162e-05|0.00010762513|0.00118437|0|
|score-orthogonal extra gauge|0|-0.0001182354|5.4628288e-05|0.0001085824|0|0|
|score-orthogonal extra gauge|1|-1.4621069e-05|6.735452e-05|0.00010762513|0|0|
|bounded corrected joint|0|0.0001847853|6.7188614e-05|7.7541292e-05|0.00679858|0.00389092|
|bounded corrected joint|1|0.00021245375|8.9472099e-05|8.1060617e-05|0.00944079|0.00176221|

**第一次在 R5 真实有限驱动、真实 detector 噪声和原固定 gap 下获得同一个 joint witness 的两根名义正 KL 下界，且 corrected 方案两根减去 2SE 后仍有余量。** 这只证明当前路径数值可行，不证明真实总体，不证明 A/B 方向指数不同。新增 exact score-orthogonal gauge 的备选虽然降低 vector error，却使 point 与 chain SE 变坏，所以完整保留负结果，不作事后挑估计器的严格认证。

## 4. 到 Gate D 的差距
本结论是实际 B 的 two-frame witness（完整电影 KL 至少为其信息，但真实下界未完成）。完整五帧概率的分母与 A upper 尚未获得严格跨尺度分离。下一步应该在更高阶矩/总体界、直接 likelihood telescoping 与实际分母误差中推进；不能用这个开发 witness 代替确认集。原 discrete MH 第三模 covariance 与 negative contribution 的账本保持独立，协作归档未出现更新。

## 5. 跨尺度固定同一 α 复核（不改变物理或 gate）
|R|两独立根 score residual|两根 d|两根 nominal lower μnat|两根减 2SE μnat|
|---:|---|---|---|---|
|3|[0.028952, 0.021529]|[0.00025504, 0.00023864]|[0.30582, 0.291465]|[0.271393, 0.23551]|
|4|[0.074498, 0.053734]|[0.00021687, 0.00021841]|[0.112, 0.128079]|[0.085523, 0.110514]|
|5|[0.14889, 0.154726]|[0.00018479, 0.00021245]|[0.006799, 0.009441]|[0.003891, 0.001762]|

上述仅为同一 joint witness 的 nominal information **下界**，不能将其尺度斜率直接当作 I_B 临界指数。需要真实总体和 A/B 同协议完整电影双侧界。

## 6. 全电影 A upper 的候选精确路径式（尚未解决初态）
在工程 D=1，取相机 A 不可见的 affine orthogonal involution R：以零模 μ 为中心，Y→−TπY，Tπ 是 x 方向半周期 translation。A 三模 p_x 均奇，故 C_A R X=C_A X；B 第三模 p_x 偶不满足。完整前向路径 law P 与 hidden R applied reversed law R P^Θ 的 observation A 边缘分别是真 forward/reverse。因 data processing，
    I_A ≤ KL(P || R P^Θ).
对 b_R(x)=R_linear b(Rx)，若路径绝对连续、相关矩有限，使用真实 path Stratonovich action 并在真实 ρ 取稳态均值可直接得到
    KL(P||R P^Θ)=KL(ρ||Rρ)+T [Eρ |b+b_R|²/4 + Eρ div b_R].
这舍弃未知 reverse score，只留下真实显式 drift moment 与真实初态 endpoint KL；R=identity 时恢复 T Eρ|j|²。不能把 KL(ρ||Rρ) 丢掉、不能以被动 Gaussian R-invariance 替代真实有限 H,g 的 ρ。若 R 是可证明的实际稳态对称性，初态项消失；当前真实有限场不具有已证明的该对称性。下一步需处理条件 hidden endpoint 或使用真正的观测分母且保持同一原物理协议。
