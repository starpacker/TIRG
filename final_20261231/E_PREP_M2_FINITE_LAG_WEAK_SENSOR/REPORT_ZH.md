# E 解析准备 02 — 原 M2 在有限物理帧距的严格弱传感恢复，显式可达检测

接 E_PREP_M2_CAMERA_FISHER；同一真实 interacting O(2) 格点，g 固定、λ 只改变读出。正式 Phase04 仍未启动。目标是将短时 h² 领先系数提升成一段**严格正的有限 h 窗口**，再对任意固定 h 得精确弱 λ 领先阶（依赖真实条件均值），避免非一致双极限。

## 1. 任意固定有限时间网格的弱 λ 精确系数

令 Y 为全部 even sensor 的真实含噪历史，V 为全部 latent odd sensor 的无噪历史向量。允许相机读出 (Y, λ V+Z)，Z 独立固定协方差 Σ_v 正定，高斯逐帧；白化后以下可设 Σ_v=I。M2 的反射真实全历史映射给 Q_λ=P_{−λ}，而 Y 的边缘不随 λ 或时间方向改变。对固定 Y=y，以 p(V|y) 为原 forward 的真实条件律（不作 Markov 近似），相对标准 Gaussian φ 的奇通道密度为
    r_λ(z|y)=E[exp(λ z·V−λ²||V||²/2)|Y=y].
在 λ=0，r_±=1，∂_λ r_±|0=±z·m(y)，m(y)=E[V|Y=y]。有限格点真实 Gibbs 四次尾使任意有限时数的 E exp(c||V||²) 对任意固定 c 有限（Hölder 使用稳态边缘），故对几乎所有 y 也有条件有限平方指数矩。对固定 y 以 Jensen 给
    r_±≥exp(∓|λ z·m|−λ² E||V||²/2)
的公共下包；高斯完成平方、Taylor 和条件平方指数矩给 r_± 及其前两 λ 导数在足够小 λ 下由 C_y poly(|z|) exp(ε||z||²) 控制（ε任取小正数，取小 λ）。因此可在 Gaussian z 积分内严格二阶展开 KL，得条件 leading 2||m(y)||²。以上只需固定 y，不能将其常数直接统一。

跨 y 的支配改用精确 KL 凸性：同一条件 latent V 下两个假设的 Gaussian 均值分别 ±λV，故
    0≤ KL(P_λ(.|y)||P_{−λ}(.|y)) ≤ 2 λ² E[||V||²|Y=y].
其除以 λ² 的上包可积。由 dominated convergence，恢复一般 Σ_v，
    lim_{λ→0} I(Y,λV+Z)/λ²
       = 2 E || E[V|Y] ||²_{Σ_v^−1}.               (1)
这是原真完整多帧 noisy marginal KL，不只是 covariance witness，也没有取 h→0。条件均值是实际偶历史对隐藏奇历史的预测，而不只是当下 even observable；同一时刻反射使 E[V|U]=0，但非零时滞可恢复 conditional information。若 m≡0，弱线性传感项确实退化，须更高阶分析，不保证任意时间网格可见。

## 2. 非高斯真有限帧距窗口的显式可见证书

选单位实空间向量 w 为 B 的本征向量 β≠0，U=w·φ1，V=w·φ2。取 F(t)=E[U_0 V_t−V_0 U_t]。真 Gibbs 分部和 O(2) 给
    F(0)=0,   F'(0)=2gT_b β.
生成元 L 与真实 adjoint L*=S−A 作用于 U,V，
    ||LU||²=||L*U||²=||LV||²=||L*V||²
       =(Γ²+g²β²) T_b E H_{UU} =: M,
其中 E H_U H_V=0，E H_U²=T_b E H_{UU}=E H_V²；M>0。由 |<L*U,P_t L V>|≤M，|F''(t)|≤2M，对任意 h>0
    |F(h)−2gT_bβ h|≤M h².
所以在 0<h≤|g|T_b|β|/M，|F(h)|≥|g|T_b|β|h 且方向符号固定。它是适用于真正任意 quartic interaction 的**显式 finite-lag 窗**，不需要知道三阶轨迹矩。

与上一轮同资源 allowed 读出两帧，独立 Gaussian 噪声，反序奇 witness
    W=Y_U(0)Y_V(h)−Y_V(0)Y_U(h)
有 E_P W=λ F(h)，E_Q W=−E_P W。联合二矩 M_2≤4 sqrt(E Y_U^4 E Y_V^4)；这些是原真实非高斯静态矩。使用反序混合 r 的 KL 恒等式及 Cauchy，
    I_C(h,λ)≥2(E_P W)²/M_2
               ≥2λ² (g T_b β h)²/M_2.             (2)
同时用反射 latent coupling/conditional Gaussian KL，
    I_C(h,λ)≤ 4 λ² s²/σ_v²
（两帧奇传感相同噪声方差、s²=E V²）。对任意固定 h 在以上正窗口和 |λ|≤1，M_2 有统一有限上包，因而严格 I=Θ(λ²)。特别证明 (1) 的系数不为零：若实际 odd-history conditional mean m≡0，任何 Y measurable 线性 V witness 的均值（含上式 W）都为零，和 F(h)≠0 矛盾。

## 3. 同资源独立重启的检测成本上下界

以 N 个独立同一未知方向的两帧电影，按 λ gβ 的已知符号判 mean(W)。两方向均由 Chebyshev 给错误率 ≤M_2/[N(λF(h))²]。因此独立 20% 检测可达 N≤ceil(5 M_2/(λ² F(h)²))。任意判别器若达 20%，Pinsker 要求 N I≥2(.6)²=.72，结合上界有 N≥.18σ_v²/(λ² s²)。所以在固定真正 h 窗内，
    N_0.2 = Θ(λ^−2)
且给了显式上下常数，不只靠短时 CLT。forbidden 同通道、同 noise、同 gain、同空间 footprint 的重复 even sensor 全历史 KL=0，错误永远1/2。二者共同体现了固定驱动实际相互作用系统中的观测选择，而非增减 SNR 资源或更换动力学。

未规定原冻结数值格点参数时不宣称其固定实际 h 一定在上述窗口，不对 R→∞ 给统一常数，不声称真实非零临界 θ 或 M2 相同固定点的两个有限指数。原 Phase01 页记录 16 项校准、M2 Gibbs/短滞后检验已过；旧 zip 为 Page 引用，目前 Git 仅存页摘要，未独立重放该包。因此此为严格 analytic recovery+detectability 证据，不冒充新 Phase04 数值确认。