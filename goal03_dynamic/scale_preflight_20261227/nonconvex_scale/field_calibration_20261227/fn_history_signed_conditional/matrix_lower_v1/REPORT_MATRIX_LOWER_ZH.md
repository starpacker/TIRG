# R5 真条件中心高逆：有符号 Galerkin 矩阵下包的独立负结果
静态已知 Gibbs 数学积分；无真实轨迹、无时间箭头样本、确认或 Phase04，未改原离散 MH。保留上级 signed neutral 4×缩小的严格结构结论及R3/4/5两规则全部名义结果。

## 严格矩阵不等式
令 Z=(a,b_1,...,b_12) 为真正条件中心且空间平移中性残差；Q压缩逆 T 的 Gram T_Z，G=Gram(Z)，上包 U=G/(2η)。对任意固定合法中性 form-domain trial vector Φ、E_ij=E∇Φ_i·∇Φ_j，B_ij=E Φ_i Z_j，及任何固定系数 C，变分式对每个线性组合 Z v 和 trial Φ C v 给
    L(C)=C^T B+B^T C−C^T E C ≤ T_Z ≤ U.
无需 L 本身PSD（若实际trial差，L可负）；E PSD，矩阵精确对称。若 E 正定，固定span最优 L_*=B^T E^-1 B 同样≤T_Z。若E病态，只取冻结合法子基。令D=U−L≥0，−D/2≤T_Z−(U+L)/2≤D/2。对D支撑上的矩阵中心可写D^1/2 contraction D^1/2/2，零空间方向自动消失；Cauchy由此严谨给
    (T_Z)_ij ∈ (U_ij+L_ij)/2 ± (1/2)√(D_ii D_jj).
L=0即父报告signed neutral interval。数学上合法下包甚至可在具体定向二次型合并，但绝不可把indefinite L逐元素截零并宣称仍Loewner下包。

完整源可减少条件积分：B_ia=〈Φ_i,Rχ〉=E[(β−bbar e0+∇χ̂)·∇Φ_i]。若trial仅y依赖，∂xΦ_i=0，bbar完全消掉，成为纯多项式Gibbs积分，既没有bbar导数也无需条件积分。B_ib用h_p=div_μ(f∇c−c∇f)及−Lpψ0同样分部。若trial有x因子，bbar误差需单独用上级精确Q公式和Jensen估计认证。数值本轮复现旧 spline derivative 生成Rχ；严格结构证书适用于真精确条件中心，不把spline近似和QMC结果称严格积分。

## 数学前瞻与证据
固定原R5真实参数 r=-1.9815948315247183,u=5/3,g=.01549193338482967, N=515，原规则202612281701/02和原对侧拟合的shell primal/dual完全保留。新纯数学development root202612281703（512已知密度Sobol积分节点，ESS440.63），预定89合法中性trial：高triad壳21组及其x²、高总范数因子，现有两camera closure径向多项式20组，三高壳二次范数乘x/x³。完整梯度按真实正交Fourier坐标，E显式sym。用开发Gram归一化eig_cutoff 1e−8，得84维子基；固定原每个source definition分别仅在新数学节点计算Galerkin下包系数，development freeze SHA 7a9541b7bef239d44a646194bde199c4d82f4fff2133100cb26e78a0bd6d4c33。再在两原规则计算E,B,G、新L(C)与旧L=0，保留所有A/B pair和原conditional dual/primal残差，三列对照。此次没有重新选择原trial、缩门、筛根。84.5816 CPU秒仅数学积分。V0因输出路径变量被legacy wildcard覆盖而提前中止，未产生数学结果或物理采购；保存V0 source/protocol/log及V1恢复记录，科学设计不变。
- 旧signed bracket精确复算与前报告一致（maxtol1e−8）；旧dual beta 1e−9。
- 两原积分E eigenmin .32688/.16528 >0（nominal）；U−L的最小特征值 .05337/.04324（nominal），同span最佳 .04438/.03495。数学正定性需要真实积分才有严格数值证书，但本轮计算未出现PSD结构破坏。
- 同span的nominal L_* 用评价节点E/B做最佳解析下包，只作为理想静态跨度潜力对照，不独立拟合、不是新的冻结trial或物理证据。

## R5名义结果（B closure 三pair，原独立两规则）
| root/pair | 原signed neutral | 固定dev lower矩阵 | 同span最佳，仅诊断 |
|---|---|---|---|
|0/2|[-.327728,-.057292]|[-.326515,-.054927]|[-.318418,-.071234]|
|0/4|[-.451207,-.037798]|[-.470132,-.003777]|[-.431335,-.065725]|
|0/5|[.177812,.548341]|[.179441,.546108]|[.190602,.530298]|
|1/2|[-.230922,.035800]|[-.232941,.041167]|[-.219493,.027009]|
|1/4|[-.339241,.011626]|[-.375058,.027029]|[-.315786,.003131]|
|1/5|[-.023430,.380842]|[-.028705,.393447]|[-.015429,.355996]|

**负结果不隐瞒**：冻结独立dev lower没有让R5第二规则任何pair排零；一部分区间变宽。固定L最小eig −.527/−.392，说明开发节点的实际试函数能量目标没有稳定转移（严格下包允许负）；例如R5 root1的b pair4 L diagonal −.1747，而同span nominal最佳正 .07156。即便在评价节点理想数学span内直接最佳下界，root1 three pairs 仍跨零；只靠扩展此宽低阶trial不够。保留所有3/6 nominal和未改上级R3/4 6/6；不依据结果挑一个root或降低阈值。

下一步应优先真实条件中心 residual本身的精确 bbar Jensen/control 和更有结构的低维 kernel inverse（如利用各 Fourier charge 的条件谱、全中性源的负反馈），而不是再扩充高维Galerkin低阶多项式或物理采样。严格矩阵下包是可用的数学关系，当前名义精度未关闭；没有额外临界 θ、全实际主动系数或 Gate D 证据。
