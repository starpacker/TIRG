# F 独立机制 01 — 冻结 adaptive vision-cone Ising 的真实反向扫描：严格局部与广延协议箭头下界

本项是原 roadmap M3 候选的独立**解析**检查（不是正式 Phase05 复现；D 未通过）。严格使用冻结 primary source：Akritidis et al., [Fate of the Ising universality class under nonreciprocal interactions, arXiv:2606.06981v2](https://arxiv.org/html/2606.06981v2)，Eq.(1),(2) 及 lattice MC 更新描述。原 adaptive cone 为 σ_i(x+y)/√2，λ=.1，typewriter sequential Glauber，所有 J_ij 在 pre-update configuration 计算并保持于本更新。这里按预注册反转更新顺序。无新物理轨迹、无 M3 规模扫描、无确认集。所测为指定协议的 path KL，**没有局域热力学细致平衡假设，不称实际热耗散**。

## 1. 真单站更新环的严格 affinity

令 K=βJ≥0，x=2(K+λ/2)n，y=λ d，其中 n=Σ_{NN}σ_j，d=σ_E+σ_N−σ_W−σ_S。Glauber rate w_i(s)=1/[1+exp(βΔE_i)]；自状态 σ_i=+ 翻成 − 的 ΔE 的无量纲值为 x+y，反向更新从实际 pre-update 负 spin 的 cone 计算为 −x+y。于是正负翻转 log rate ratio
    F(x,y) = log(1+exp(−x+y))−log(1+exp(x+y)).
任何局部状态的 flip 和 stay 皆 ≥ q≔[1+exp(8K+4λ)]^−1 >0。

取同一 row 的相邻东/西两站 i,j，固定二者其余全部六个近邻为 +，看四个中心 spin 状态的闭环 (++→−+→−−→+−→++)。全 + 前后的两对 F(x_4,0) 抵消；其余两个中心 flip 的 n=2，分别 d=+2 与−2。故这个真实局部四边 log affinity
    A = F(4(K+λ/2),2λ)−F(4(K+λ/2),−2λ)<0.
因为 ∂_y F=logistic(y−x)−logistic(y+x)<0 对 x>0 成立。其负值的绝对幅度随 x 增加不减，λ=.1、K≥0 时令 x=.2 得
    |A|≥2 log cosh(.2) > .0396.
（cosh(.2)>1+.2²/2，log(1+.02)≥.02−.02²/2）。这不是 fixed cone 错误版本，也不是将一次 forward rate 当逆 rate。只要 λ>0，同一全支撑 probability 就不可能同时令 i,j 两单站 kernels detailed balance。

## 2. 正确的扫描逆过程与每个阶段的真正 KL

令 N=L²，K_i 为第 i 次单站更新的完整转移矩阵，π_0 为完整 forward sweep 的不变律。所有状态有限且 flip/stay 各正，整 sweep transition 完全正，故 π_0 唯一。定义 π_i=π_{i−1}K_i，π_N=π_0。Forward 完整记录 P(s_0,...,s_N)=π_0(s_0)∏K_i(s_{i−1},s_i)；反序比较是用逆 scan (N...1) 同一局部真实 rate，初始 π_N，并把结果倒序成相同坐标：
    Q=π_N(s_N) ∏ K_i(s_i,s_{i−1}).
真实链式对数与 phase entropy 望远镜和给出
    D(P||Q) = Σ_i d_i,
    d_i = D(π_{i−1}(s)K_i(s,s') || π_i(s')K_i(s',s))≥0.    (1)
这不是错误地在同一 scan order 上比较倒放。对于 λ=0，Gibbs π 使每个单站 K_i 详细平衡，因此 π_i=π，全部 d_i=0；scan 本身不会制造时间箭头。原 typewriter 顺序的两步 noncommutativity 只会在错误逆协议时造假箭头。

## 3. 从真实局部 affinity 到显式体积一致每对下界

选 i,j 为同 row 两个相邻且 successive 更新。只观察局部 context: 中心 i,j 及各自其余三个近邻，m≤8 个 distinct spins（L≥4）。两次更新之间其他 context spins 不变，且原本地 rate 只依赖此完整 context。所以 projection of (1) 中这两步恰是局部边缘 phase distributions p_0,p_1,p_2 和同一局部单站 rates；外界隐状态无需独立假设。

任何 phase 的局部 pattern probability ≥ q^m：从任一上一周期相同 phase 开始，完整 sweep 每个 local site 恰更新一次；按实际时间逐个要求其更新后达到目标值，每次条件于整个过去成功概率至少 q。之后别的更新不改变该已设 site，故对所有 pattern 的终态概率下界 q^m。此结论不要求平衡、混合速率或相邻 pattern 的独立性。

令 t_i,t_j 为上述 projected local step joint laws 的 TV discrepancies。由 DPI+Pinsker，t_i≤sqrt(d_i/2)，t_j≤sqrt(d_j/2)。self-loop 两方概率分别 p_0(s)(1−w_i(s))、p_1(s)(1−w_i(s))，所以点态 |p_1(s)−p_0(s)|≤t_i/q；j 步同理 |p_2−p_1|≤t_j/q。翻转 link 两方 p_0(s)w_i(s)、p_1(s^i)w_i(s^i) 的差≤t_i。把后一 marginal 统一换回 p_0 后，任意 i link 有
    |p_0(s)w_i(s)−p_0(s^i)w_i(s^i)|≤2t_i/q.
对 j link（原 joint marginals p_1,p_2），同理用两次 phase 差，得到 ≤2(t_i+t_j)/q。所有统一 p_0 的 flip probability products ≥q^(m+1)。由 |log a−log b|≤|a−b|/min(a,b)，每个四循环 edge 的 log imbalance 绝对值≤2(t_i+t_j)/q^(m+2)。环上 log p_0 点态项精确抵消，因此
    |A| ≤ 8(t_i+t_j)/q^(m+2)
        ≤ 8 sqrt(d_i+d_j)/q^(m+2).
实际真实协议的 pair KL 费用必须支付
    d_i+d_j ≥ A² q^(2m+4)/64 ≥ A² q^20/64.               (2)
同样推导对 projected local d_i,d_j 本身成立。对该具体两步局部窗口，比较 forward local path starting p_0 和反向 j,i starting p_2，路径 KL 正是两局部 step divergences 之和。更有意义的是，若观察两个中心 site 与全部六个邻居的**前、后两帧**，中间态由先更新 i 再 j 的状态确定；倒序的 reverse protocol 在相同 forward chronological coordinates 亦如此。故两个 local context endpoints 的真 marginal KL 与其 local two-step full path KL 相等，保留 (2)。这是固定至多8 个局部 spin 的真正正信号，不只是全态理论不可见电流。

## 4. 真实完整 sweep 的广延协议 KL

在每行选 floor(L/2) 个互不重叠的 consecutive east-west 中心 pair，彼此不会重复计入 site 更新项；每个 pair 的 local bound 不依赖其他 pair 的相关。将 (2) 按 (1) 非负 summands 加和，
    D(P||Q) ≥ L floor(L/2) A² q^20/64.
固定 K、λ=.1 和任何 L≥4，这是正的体积广延下界。数值常数极端保守，不宣称可实用最优幅度。对于来源 paper λ=.1 的静态临界温度估计 T_c≈2.53513 (J=1)，K≈.39446，给严格正理论式；此温度是作者有限尺寸外推，不是本项目新测。此次不以其替代本项目 θ 或独立 z 的验证。

## 5. F 验收边界

原 M3 候选的正确逆 scan、reciprocal null 和真正 adaptive local protocol irreversibility 已通过**解析**核验；证明了至少一个与原真实 rates 一致的有限资源局部 positive detection channel，而非只做 synthetic counterexample。其 local pair 的 duration 是两个 site step，不能等同原冻结同无量纲五帧相机或共同临界族。没有新 M3 数值确认、没有消除全记录/投影临界阶 uncertainty。因此这是独立物理实现的非平凡严格机制边界，**仍不算原 Gate F 的独立确认性复现**；原项目 D 门槛不变。