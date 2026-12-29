# 未裁剪高 pair / 全 dressed return 的真实稀有权幅值：识别 Jp 可支付的归一化项

此前 clipped high pair 的 active conditional-mean stability 和稀有 path-Fisher 有额外 g_phys/参考均值信息。对于某些实际 source ledger 的**未裁剪归一化标量幅值**，另有更直接的全物理径向证明，不要求 clip 或 active conditional LSI。它不是完整 Jp 证明：只有已匹配到目标物理归一化、真实 B posterior 与 reached J 的行才能用。

原物理 ψ=X/√R，固定主动符号真实 stationary path P，原 movie Y。使用 Agent3 true active maximal energy 尾（scale/bridge.md）：
    P(sup_{t∈[0,T]} A_t>z)≤(1+TR²) exp(CR³−z/2),
    A≈R³+R³∫ψ⁴.
对任意实际电影/隐藏路径的 W∈[0,1]，E W=h，定义 Q=W P/h。积分尾给所有固定 m≥1
    E_P[W sup_{t≤T}(1+∫ψ_t⁴)^m]≤C_{m,T} h [1+B/R³]^m,
    B=1+log((1+R)/h).
这是 rare weighting 而非把无条件径向矩乘 h。T 固定 engineering 窗，未将 R 当独立 ξ。

## 1. full physical pair 的归一化绝对幅值

沿用数学矩形低块（tirg_actual_safe_box_active_low_moments）：实际低 l=P_box ψ，||l||₄≤C||ψ||₄，真实被动条件均方 bar f(l)=E_{μ_H|l} ψ² 满足
    ||bar f(l)||₂²≤E_{μ_H|l}∫ψ⁴≤C(1+∫l⁴).
不要求 active 条件等于该 reference。令 f₀=ψ²−bar f(l)，对任何真实 bounded L² multiplier/算子 T（此处甚至可依赖实际 high field，只需 op bound 点态统一），低差频 δ 的 pair
    C_δ=∫ e^(-iδx) f₀ T f₀
点态 |C_δ|≤C||f₀||₂²≤C(1+∫ψ⁴).
所以
    **E_P W sup_t |C_δ(t)|² ≤ C h (1+B/R³)².**           (1)
若随外壳行变化的 T 全部 uniform bound，则 normalized O(R²) 行平均仍有同价，不假定行独立。实际条件均值 E_P[C|L,Y] 在固定 cut 下由 Jensen 得同样的时积分 rare bound（W(Y) 条件可测）；不能据此推 conditional variance 相对于 reference 或 conditional means 为零。此式也适用于未中心 f 的简单双 transfer，并不包含任意额外 Fourier 微分因子。

## 2. true full dressed return 归一化迹的幅值

原 safe positive stiffness H=a+αM_f（f=ψ²），对互不重叠 outer band O（|O|=O(R²)）和实际 broad I，假设 H 在 O∪I 上安全正定。正 Schur complement 给真实点态
    0≤D:=P_O H P_I H_II^-1 P_I H P_O≤H_OO.
故任意 |T|op≤C 的 signed test
    R^-2 |Tr(TD)|≤C R^-2 Tr H_OO≤C(1+∫ψ²).
相对移动两个 I 的完整 dressed return trace difference 由两项三角同样有界（若 I overlap O，则先按各自合法 Schur 划分；不能直接套 disjoint 公式）。因此真实 movie rare norm 同样 O(h(1+B/R³)²) 或更小。这个绝对幅值不排除 Agent3 的相对移位反例，即 normalized feedback 可以非零且符号未知；它只说明不会因内域维数叠加额外体积幂。

## 3. 与 actual p_B J_B 的精确 Cauchy 条件

若具体 source ledger 的一项已经严格写为真实同一概率空间上 E[q_B C Θ]，其中 q_B 是原 B 五帧目标后验/方向 mark 而非 hidden proxy，|q_B|≤1，E q_B²=p_B²；C 是上述已证明**物理归一化**的 full pair/return 标量；Θ 是真实 reached direction，||Θ||₂=J（或已校准相应 J_B），则直接由 (1) 取 W=q_B²，
    |E q_B C Θ| ≤ sqrt(E q_B² C²) ||Θ||₂
                ≤ C p_B J (1+B/R³).
相关性允许任意，不需要将两臂误作独立；也不要求真实高 pair 未裁剪条件熵转移。任意 normalized deterministic fast time kernel 同样对 path supremum 使用这一价。若对主动单臂使用混合 arm 定义的 p_B，则需密度≤2的明确转换，常数无关指数。

这给实际主线一个明确的归一化检查：**一旦真正的 signed term 被识别为这种 C×Θ，pJ 幅值已经付清。** 不能把所有 Schwinger–Dyson/score/hidden feedback 直接称作此类；有额外 R 的高微分、未中心化的 source、真正条件 posterior 差、相对裁剪的符号与独立 J_B nondegeneracy 仍须逐项证明。尤其同阶偶 J² 竞争需要选择规则/消去而非绝对值幅值上端。Gate D 未通过，无新增物理积分。
