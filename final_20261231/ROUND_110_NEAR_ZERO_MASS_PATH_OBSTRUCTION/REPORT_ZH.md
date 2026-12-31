# R110 — R109 的真实负质量邻域扩展：对标准临界有限尺寸路径的条件排除

原零外场 F=0、固定 a=.18√3、物理 V=R³、尖球截断。0 新积分/确认集/协议变更。R109 已证明裸 τ=0 真正完整三维 susceptibility χ_R≤C R^(3/2)√log R。本轮检查当**原物理裸质量从负侧趋零**而非深固定负质量时该结论的稳健范围。明确区分结果与深负 τ 候选。

令 τ_R=−a_R，0≤a_R≤.234；这里 a_R 是负裸质量的绝对值，驱动 a=.18√3 仍固定。u_t=∇P_t q，e(t)=E||u_t||_G²，H_T=∫_0^T E||u_t||²dt。实际共同 metric 给

    e'(t) ≤ 2 a_R e(t)−c 𝒟(t),
    ||u_t(x)||_G≤exp(a_R t),

其中 𝒟 是 R109 的四项真实耗散（空间梯度、||Xu||²、||u∇X||²、D state 梯度）。积分而非假定 e 单调：

    ∫_0^T 𝒟(t)dt ≤ C (1+a_R H_T)=C B_T.

完整 backward process U_s=u_(T−s)(X_s) 仍真实满足 dU=−Db^T U ds+√(2D)grad_X U dW。与 R109 唯一差别是 energy budget B_T 与点态 ||U_s||²≤C exp(2a_R T)。原冻结 profile 的实际式 (1) 对全 τ 窗都成立。

负质量增加 drift 中 a_R U 项，平方积分 a_R² H_T≤.234 a_R H_T≤C B_T。指数尾分割选

    L = A log(e+V+T)+A a_R T

使 V T exp(2a_R T−cL)≤1≤B_T（A 固定足够大）。原 R109 全向量短时变化上界、条件冻结 profile 下界因此原样支付，所有能量 e0 替换为 B_T，误差因上述 cutoff 受控。取 h=(V L)^(-1/2)，综合得到实际 finite-time inequality

    H_T ≤ C sqrt[V (log(e+V+T)+a_R T)] (1+a_R H_T).         (A)

不假设平衡、高模夹持、临界指数，常数统一 R≥60, τ∈[-.234,0]。在近零质量可吸收区

    C a_R sqrt[V (log(e+V+T)+a_R T)] ≤ 1/2,

便有 H_T≤2C sqrt[V (log(e+V+T)+a_R T)]。

## 预注册标准标度的必要排除

令同一真实稳态路径声称 χ_R=V Var_μ(q)∼c R^(2−η)，0≤η<.5，并独立证明其 physical predictive relaxation 有 polynomial clock：存在 T_R≤C R^z 使 Var_μ(P_(T_R)q)≤(1−c_*)Var_μ q，c_*>0 固定。这里采用**预测方差弛豫**的明确数学版本；普通单条相关函数 decay 不经证明不能替代该条件（非平衡生成元可非正规）。

真实有限时方差恒等式

    χ_R−V Var_μ(P_T q)=2 H_T

使上述 clock 蕴含 H_(T_R)≥(c_*/2)χ_R。

若 a_R≤C R^-α 且 α>max{3/2,(3+z)/3,z−1+2η}，则吸收项趋零，且 (A) 右侧控制 H_(T_R) 为

    O(R^(3/2) sqrt(log R + R^(max(0,z−α)))) = o(R^(2−η)).

与上述标准临界族相矛盾。例如 z=2、η∈[0,.5) 且 a_R=O(R^-2)，在该 predictive clock 假设下 H_(T_R)=O(R^1.5√log R)，故这类零外场、裸零质量附近有限尺寸调整不能给通常三维关联体积的 susceptibility。这里不是预设 z=2；只是条件示例，原 z 仍须独立证明。

若 a_R 固定约 .234，(A) 的正反馈项无法吸收；此时不能推出任何相同的 upper bound，也不能把 τ=0 边界排除扩大为深负质量无临界性。必须获得实际随机质量超过深负裸质量的统一修正、或真正有效场不为零的证据。至此，R109 的 full tangent 方法覆盖裸零质量并延及一类明确的近零质量路径，但**原深负临界候选未判定**。

Gate D INCONCLUSIVE / NOT PASSED；没启动 Phase04。保留原同盒严格 I_A<I_B。
