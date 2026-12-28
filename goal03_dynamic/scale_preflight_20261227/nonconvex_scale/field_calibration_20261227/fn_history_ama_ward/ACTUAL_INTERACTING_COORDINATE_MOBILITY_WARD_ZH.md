# 真相互作用被动基点：坐标／mobility Ward 与固定相机 b,c 二阶箭头

仅数学，实际有限 Galerkin，非临界结论，无新物理积分。实正交 Fourier 坐标，P 为锐截断，常数基 e0=1，积分归一化。L=Δ_X−G·∇，G=KX+rX+(u/6)Pφ³，μ∝exp(−U)，K=−Δ_space。C=Pφ²/2，D=C·∇，M=DC=P(φ·)，M 对称。J 顶点 V=2PφΔ_space φ。下述公式在多项式核上成立；弱响应使用有限 R 光滑强凸被动基点 r>0、u>0 的已有切向矩/连续性证明，所有积分可截断后取极限。mobility 可作为形式 tangent，不宣称线性 I+2jM 全局正定。

## 1. 精确 Ward 及驻态分数

令 s=div_X C−C·G（μ 的加权散度），则 μs=0，μ[D f]=−μ[s f]。n 为 Galerkin 实维数，平移不变完整正交基满足 Σ_i e_i(z)^2=n，故 div C=n X0，div M=n e0。

定义可逆 mobility tangent Q=2M:∇²+2(div M−MG)·∇。直接展开：

    [L,D]=2M:∇²+(Δ_X C−MG+DG C)·∇
         =Q−∇s·∇.

Q 在 L²(μ) 对称且 μQ=0；坐标 tangent [L,D] 的真实一阶驻态分数为 −s，因为 μ[L,D] f=μ[s Lf]。梯度 tangent ∇s 的分数为 s，两者精确相消，非近似高斯。s 本身为

    s=n X0−∫φ |∇_space φ|²−(r/2)∫φ³−(u/12)<Pφ²,Pφ³>.

实际固定 additive noise 的 J 切向算符 A=V·∇ 则有

    A=Q+N,
    N=−2M:∇²+W·∇,
    W=2rPφ²+(u/3)P(φ Pφ³)−2n e0.

即缺失 correlated noise 的补偿以及有限截断/势能余项。写

    W=∇U_W−(u/3)P[φ(I−P)φ³],
    U_W=(2r/3)∫φ³+(u/15)∫φ⁵−2n X0.

不能省略 projector 项，也不能把 U_W 的 degree5 当成独立裸 λ 的 cubic potential。

对任一切向算符 B，定义中心化 χ_B 由 μ[χ_B Lf]=−μ[Bf] 确定。得

    χ_A=χ_N=χ_{−2M:∇²}+U_W−μU_W+χ_{projector}.

相同 score 也可写作 χ_A=−s+χ_R，R=A−[L,D]=N+∇s·∇。上述 −s 是坐标分数，不等于物理 p。实际静态响应 SH 的补偿只给 χ_A 与一个探针的内积为零；不能推出 χ_N 或 χ_R 消失，也不能使 mobility Ward 的全分数取消。

## 2. 固定物理相机的二阶精确坐标账本

对任意固定观测 f,g（例如 S_b=|X_b|²，S_c=|X_c|²），定义 F_h(f,g)=μ_j[fP^j_hg−gP^j_h f]。L_j=L+jA+j²B+o(j²)，B 可含真实场/质量补偿的二阶可逆梯度。有限 R 局部坐标变换的二阶 jet ~L_j=e^{jD}L_j e^{-jD}，~μ_j=μ_j e^{-jD}，~f=e^{jD}f，~g=e^{jD}g。只使用 jet，避免二次向量场全空间不完备的问题。令 Kc=[L,D]，R=A−Kc，则

    ~L_j=L+jR+j² [B+[D,R]+(1/2)[D,Kc]]+o(j²).

以 H_h(T;f,g) 表示含正确驻态分数的一级时间箭头响应；以 C_h(R;f,g) 表示线性切向 L+jR 的二级 jet 系数（非必须单独实现其扩散）。由于 L 可逆，任何 f,g 的零阶箭头严格为零，因此实际固定相机的 j²系数严格是

    C_h(A;f,g) + H_h(B;f,g)
    = C_h(R;f,g)+H_h(B+[D,R]+½[D,Kc];f,g)
      +H_h(R;Df,g)+H_h(R;f,Dg).

这是 stationary+semigroup 全部二阶链式法则，适用于每个固定 h，包括 .004。不能只保留最后两项（那相当于任意 readout-only p）；亦不能只用 χ_A 的某个固定静态投影。对 pure coordinate family A=Kc,B=½[Kc,D]，上述每项恰消；而 actual fixed additive noise A 并非 Kc，也没有该 B。对 f=S_b,g=S_c，Df=2Re(\bar X_b C_b)，Dg=2Re(\bar X_c C_c)，是明确的 cubic hidden/visible mixed low-channel readout，奇偶性允许其与 R 有一级箭头。B 若为被动 gradient tangent，则 H_h(B)=0，但坐标变换新增的 commutator 项一般不能删。

## 3. 不靠坐标的实际静态—动态二阶账本

写 h_j=dμ_j/dμ=1+jχ+j²η+o(j²)，A=V·∇，B=V2·∇。真实 stationary current density 相对于 μ 的展开：

    h_j v_j=j (V−∇χ)+j²(χ V+V2−∇η)+o(j²).

每阶 divergence-free，故由被动 μ Hodge projector Π_sol 得 v1=Π_sol V，v2^density=Π_sol(χ V+V2)。对 f,g 同偶 parity，设 U_t=P_{h−t}f,V_t=P_t g，W=U_t∇V_t−V_t∇U_t，Duhamel δU_t=∫P A P f，δV_t 同理，δW 为两项线性展开。真实时间箭头的二阶系数为

    c2=∫₀ʰ <Π_sol(χ V+V2),W>_μ dt + ∫₀ʰ <Π_sol V,δW>_μ dt.

固定的梯度 V2 不贡献第一项。代入精确 χ=−s+χ_R 可独立核算 coordinate static term −∫<s V,Π_sol W>，但不能声称它单独是 observable p，也不能割裂动态 δW。这个公式提供实际被动 Gibbs 固定 h 的最小新核：Π_sol W、Π_sol V、χ_R 与 A 的传播，而不仅一个静态 SH moment。若要证明 critical J² 不强于 Jp，需同时对上述两个有号 term 的组合给统一相对界；Ward 自身并不提供这种界。此前 actual small-u SH=0 而固定 .004 J² 响应非零，是这一缺口的真实相互作用反例；非冻结 u=1，非临界族。

结论：被动相互作用的确有精确 coordinate/mobility Ward，但只有连噪声与势能/截断项一起替换才是 reversible coordinate tangent。原物理固定噪声的 J score 不是纯坐标，也不是裸热场 p。没有新物理样本、没有 Gate D PASS。
