# 从弱响应双 Hodge 到真正有限活动：精确 score-defect 乘积证书
2026-12-28 上海。原独立共轭场 R3–R5 冻结物理参数与已有获准无序静态全场；被动积分为数学积分；不获取新物理轨迹、相机电影或确认集。不与原零场 discrete MH startup 混用。

## 1. 全高 Fourier 的第二重 dual gauge
在上一轮完整 H 被动参考下，令 centered Gaussian rates a_p=K_p+m；真实被动 P 保留 r,u,H。第一重 dual 反对称 operator 可精确重写为
    S(Y,d)_p=Σ_{q+l=p} [2g(K_p−K_q)/(a_p+a_q+a_l)] d_q Y_l.
这是上一轮前向/伴随卷积的代数等价式，因为加权三模对称梯度在两项之差中抵消。系数 C_{pql} 对交换 p,q 并取负具有反对称性，sum_{p,q:p−q=l} C=0。对真实 passive centered drift difference 的三块
    d1=(m−r−u μ²/2)Y + (H−r μ−u μ³/6)e0,
    d2=−u μ P(Y²)/2,
    d3=−u P(Y³)/6,
取 U_i=−S(Y,d_i)；逐项解析真实**全模式** Jacobian 及 Gaussian L0，包括所有高–高卷积的 Laplace/Wick trace。若 A_d(v)=S(v,d)，则
    DU[v]=−S(v,d)−S(Y,Dd[v]),
    DU^T[v]=−A_d^T(v)+Dd[S(Y,v)]
（Dd 为真实对称势 Hessian）。div U=−(Σ_p C_{p,0,p})d_0，其梯度由同一精确 Hessian 给出，避免存储稠密三阶张量。二重 Hodge candidate=(H0+a)U+(DU^T−DU) δb；相应纯梯度为 −∇δ0 U。独立确定性实坐标 FD 核验 R3 的完整 candidate 最大误差 1.06e−8；梯度 FD R3–R5 ≤5.55e−10。第一重 S 的显式卷积与原代码直接比对通过。
仅在另一根 256 known-density 数学点最小化 flux norm，冻结后独立 512-node 观察：
|R|原 dual flux 两根|第二层 dual flux 两根|
|---:|---:|---:|
|3|.04257,.04455|.01591,.01629|
|4|.12019,.12029|.04494,.04488|
|5|.27811,.27930|.10535,.10479|
所有尺度削减约 2.65–2.73 倍；没有训练方向值。与此前第二重 primal gauge 相乘，完整 H 下的弱活动误差同步收紧。这仍是被动 Gibbs 数学积分的名义误差，不能外推到真实 g。

## 2. 新的真正有限活动恒等式（非弱展开）
实际活跃工程生成元 L=Δ+b·∇，稳态 ρ，j=b−∇logρ，δρ j=0。引入任意光滑**梯度参考** b_ref，例如 P−∇χ_t，χ_t 使用上面的冻结数学 trial。无需 b_ref 本身拥有归一化稳态，避免高次试势破坏可积性。定义
    a=∇logρ−b_ref, j_t=b−b_ref, j=j_t−a,
    δ_ref S=∂_k S_{ik}+S_{ik}(b_ref)_k, r=j_t−δ_ref S_d.
S_d 任意反对称张量。真实场要求可积并允许分部积分；数值没有假设未知 ρ=被动 Gibbs。由于 a 是梯度并且 δρ j=0，有 <j,a>_ρ=0。又 δ_ref S_d=δρ S_d−S_d a；Hessian 对称，反对称的二次自缩并为零，所以 <δ_ref S_d,a>_ρ=0。因此
    Eρ |a|² = Eρ r·a ≤ ||r||_ρ ||a||_ρ,
    ||a||_ρ ≤ ||r||_ρ.
这是实际 finite-drive score defect 的无谱隙价格，只用真实静态全场的**显式函数** r，不需要估计未知 stationary score。并且 ||j||²=||j_t||²−||a||²。区别于原来的 global-current upper（通常很大）。不假设 g 小。
用于实际 current J(W)=Eρ j·W。任意真实 primal gradient + gauge:
    W=∇ψ_t+δ_ref S_p+q_p.
精确 curl 恒等式
    J(W)=Eρ[−S_p:∇b+j_t·q_p]+Eρ[a·(S_p j_t−q_p)].
故
    |J(W)−Eρ[−S_p:∇b+j_t·q_p]|≤||r||_ρ ||S_p j_t−q_p||_ρ.
若直接计算 F_t=W−∇ψ_t，则也有
    J(W)=Eρ j_t·F_t−Eρ a·q_p,
    |J−Eρ j_t·F_t|≤||r||_ρ||q_p||_ρ.
后一式可能更紧但直接积分方差更高。所有公式均保留实际不可逆 drift、完整 H、完整 quartic。当前选择前一 curl 方案。若旧 μ 被动 gauge 给 q_d,q_p，以 h=∇χ_t，实际参考 b_ref=P−h，则变换残余精确为 r=q_d+S_d h，q_p^ref=q_p^μ+S_p h；没有将被动 residual 直接当成真实 active residual。
确定性二维旋转 Gaussian fixture 仅用于代数核对: score-defect 恒等式误差 2.78e−17，current 恒等式误差 0，条件 tilt 五个有限场变化均达到解析界，不是实际 TIRG 物理证据。真实静态评估仅用原获准细步幅无序全场、每根固定 stride12 52 个记录，与训练的已知 Gibbs 数学点完全分开；原快照 SHA256 逐一核验。

|R|真实 score-defect residual ||r|| 两根|B nominal 分离|B nominal error 范围|
|---:|---:|---:|---:|
|3|0.0619,0.0655|6/6|0.01200–0.01636|
|4|0.1222,0.1300|6/6|0.04039–0.04949|
|5|0.2639,0.3440|4/6|0.11189–0.22559|

R3/R4 的真实有限活动 B 名义分离 6/6，各自；R5 4/6。合计 16/18，第一次在实际 calibrated finite-drive 静态 current (非弱响应) 得到这种分离；A 约 1/18，尚不足。对比之前 R5 第二 real-current normal form 的误差约 .74–1.13，本轮 B 范围约 .112–.226；但不同试函数、估计与记录 stride 不同，因此只作为 nominal 改善，不作严格倍数定理。真实ρ总体积分、有限时步偏差、full movie KL 都未封闭。

## 3. 接入真实五帧，而不仅是静态关系
真实逆漂移 b*=2∇logρ−b；显式逆 surrogate ~b*=2b_ref−b，于是 b*−~b*=2a。若动态可比性/绝对连续性成立，真实逆路径相对同初始ρ的 surrogate 的路径 Girsanov entropy ≤t Eρ|a|²≤t||r||²（工程 D=1）。高阶不稳定试势应截断或证明 surrogate 非爆炸；未直接用此式宣称 KL 三角关系。KL 不满足三角不等式。
对真实固定相机 gap 的 Duhamel 误差，若 ~T 对应合法 surrogate，
    <f,(T_t*−~T_t)c>_ρ = 2∫_0^t <T_{t−s} f, a·∇~T_s c>_ρ ds.
对每一个实际电影 likelihood 的时间向量 W_s=(T_{t−s}f)∇~T_sc，可减去任意 δ_ref S_s 而不改变与 a 的内积。于是该条件可见 reverse error 可由
    2||r||_ρ ∫ ||W_s−δ_ref S_s||_ρ ds
控制。此处 T 和 ~T 的真实双边传播误差仍须上一轮 primal–dual 剩余证书，随后还需真实电影概率权重、五帧逐 gap telescoping 与尾部校准。重要的是它给出从本轮真正 finite-drive 静态 score defect 到实际电影 KL 的直接数学接口，而不是从弱响应外推。

## 4. 另一条严格的 passive finite-tilt conditional high-mode correction（协作成果）
在固定 R,r,u，仅改变 H，μ_H=e^{Δx0}μ_h/Z，Δ=H−h。令 j_h=P_hβ，F_h=P_hW 为真加权无散度投影；由于条件 law y|x0 不随 H 改变，两个零模分量对 x0 条件中心为零（测试任意 x0 函数及可积边界）。δ_H j_h=Δ(j_h)_0，δ_H F_h=Δ(F_h)_0。两次正交梯度重投影得到
    K(H)=E_H[j_h·F_h]−Δ² <(j_h)_0, (−L_H)^−1 (F_h)_0>_H.
可用 conditional high-mode gap η=min_{p≠0}(Kp+r) 而不是全局 gap：
    |correction|≤Δ² ||(j_h)_0||_H ||(F_h)_0||_H / η.
因为对任意 test u，condition-centered 源只看到 u−E[u|x0]。R5 η=7.0184 对比已证明 full gap .75676，单独 inverse gap 价格下降 9.27 倍。Gaussian fixture 五个有限 tilt 验证并达到该界。本式不证明 full drive 或实际 movie。
对实际 gauge trial j_t=δ_h S_d+q_d，锚点 exact divergence-free J_h=δ_h S_d，目标 H 的梯度投影误差可取较小
    min( ||q_d−Δ S_d e0||_H, ||q_d||_H+|Δ| ||(J_h)_0||_H/√η ).
该版本不宣称任意近似 j_t 都 conditional centered；只有构造的真 anchor δ_h S_d 才是。保留原零场 discrete MH startup signed covariance 账本，与本支不混；协作 companion 的现有归档仍为 19:22 UTC，原 A upper1757.3457、B upper4779.0301 μnat，B lower30.49960 μnat。不能用本支连续主动结果代替原 MH acceptance/rejection 余项。

### 追加：R5 加密复核与条件 tilt 价格
R5 的旧细步幅无序静态数据按 stride4 复核（每根 152 记录，并非新实验）。B 第三 pair 两根 nominal 分离，点 .30304,.34035，误差 .19035,.27548；前两 pair 的稀疏名义分离未稳定复制。故 R5 dense 2/6，不能报告 4/6 为稳健物理结论。R5 reference residual .28149,.31642。R5 已知被动分布附近 ΔH∈{−1,−.5,0,.5,1} 的检查中 conditional gap 项确实低于 global gap 价格，但实际直接 Hodge flux bound 更紧；采用 min，不强行选择 conditional bound。两根积分误差仅 nominal，保留负结果。
