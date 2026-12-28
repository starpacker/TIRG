# 正质量 Gaussian normal-ordered anchor：完整 connected j²u fixed-h 箭头 O(R) 上界

数学-only；固定 r>0、sharp Fourier ball、固定 b,c 与 h=.004。仅针对明确 Wick-normal-ordered anchor：A°=(V_J−ΓV_J)·∇，减 zero-mode constant field；D°=−∇W4·∇，W4=∫:φ⁴:_Γ/24，减 Wick mass 与常数。原 H=0、u=1 未补偿分支不等同此 anchor。目标 stationary four-point power arrow F_h 的 j²u Taylor coefficient，不是 KL。如 Gaussian J 导数需 auxiliary conservative quartic j² stabilizer，其对每个 passive u 单独是 gradient tangent，故其 arrow 系数恒零，可移除。

## 1. 完整 connected graph

固定 R，OU stationary X^0 从 −∞ stochastic convolution 表示。对 X^{j,u}(t) 作 Picard parameter derivatives 至 j²u，每个 drift vertex 一 directed response edge（vertex time 到 parent time）；J 两输入，quartic 三输入。有限预时间可先展开后取 stationary limit；有限 R 正质量稳定化族的 polynomial flow derivatives、uniform moments 和 exponential response tails 支付 tangent limit。Normal ordering 删除同一 drift vertex terminal Gaussian inputs 的 self-contraction，不错误删除不同子树的 cross contraction。

四外部 X roots charge (b,−b,c,−c)，分别在0,h；raw/centered power arrow 相同。三个 drift vertices J,J,W4，一 vertex 一 response edge 共3，四 Wick covariance edges，总7 nodes、7 edges（degree sum 4+3+3+4=14）。每 connected component 至少有一个 external root（response forest终止于外部 root）。Charge conservation 令 component external total charge0，distinct b,c 非共轭 ⇒ disconnected component 只能 b± pair 与 c± pair，stationary 单时 moments product 对交换时间不变，逐 coefficient 消去。故只看 connected graphs，恰一 cycle（允许 multiedges）。Self-loop 只能是同 drift vertex 自收缩，已由显式 normal-order 删除。Response edges 是 forest（无向 cycle 若存在则每 vertex 平均一 outgoing，强制 directed loop），因此 cycle 至少一 cov edge，长度 m=2 或3（external root degree1）。桥 edge momentum 由一侧 external charge sum 决定，固定有限；cycle momenta=±p+固定 shift，只一自由 momentum。dyadic |p|∼N≥N0 时所有 cycle charge comparable N，sharp mask 完整保留。

## 2. 绝对时间积分 power counting

每 response = exp(−q_k(t_parent−t_vertex))×ordering indicator；cov = s_k exp(−q_k|t_v−t_w|), s_k=1/q_k, q_k≥r。cycle q≥cN²，cycle cov prefactor≤CN^-2。取 cycle spanning tree m−1 edges，为其 exponent 留一半作 relative time difference 积分 O(N^-2(m−1))；另一半 exponent 保留低 decay，连同 fixed bridge edges 中到固定 external root 的 tree path，支付其余 vertices 的绝对时间 integral。更形式化：cycle relative variables 用 high spanning tree differences；一个 cycle vertex 到 fixed root 的 bridge path 作绝对 anchor，其余 bridge branches 用低 decay；额外 external time edges只增加≤1 factor。不重复使用 relative time integral，扩大有序域到全部实轴亦有 finite uniform bound。Stationary −∞ 与固定 h 均合法。

J vertex on cycle ≤CN²，off-cycle 所有 incident bridge momenta fixed，O(1)。W4 vertex constant coefficient，无额外 tadpole factor。若 n_J 为 cycle J 数，n_cov≥1 为 cycle covariance edges，每自由 p 图 ≤ C N^{2n_J−2n_cov−2(m−1)}。m=3 时 n_J≤2 ⇒ exponent≤−2；m=2 但 n_J≤1 ⇒≤−2；m=2 两J且两cov ⇒≤−2。唯一 exponent0 是 m2 两J、一个 response 一个 covariance。其它每 shell O(N³) p ⇒ O(N)，dyadic sum O(R)，小有限p O(1)。

## 3. 唯一 dangerous graph 的真实 reversible cancellation

m2 两J、一个 response 一个 cov：parent J 一输入为 child J response，另一 shared covariance；child 另一输入是低 bridge leg a，parent 输出亦 a（charge conservation）。第三 W4 完全在 bridge tree 外，incident momenta 都是固定低 external sums。此图恰为 `FINITE_H_SINGLE_HIGH_BUBBLE_REVERSIBLE_CANCELLATION_ZH.md` 的 diagonal self-energy，允许 a=0（两 vertex 非 self-loop）。核 κ_a(t) 的 per-p amplitude O(N²)，∫κ≤C，∫t|κ|≤CN^-2。映射到一次低 diagonal gradient drift M_R(a) X_a∂_a；M_R 为完整 mask kernel integral，实偶 a↔−a。

Collapse error：把两个 J 相邻高时间差 t 压为一个低 event，低 propagator fixed mode/degree Lipschitz 差 ≤Ct，保留 half low exponent 作上节 integrable envelope；若改变 D vertex 的 ordering 或跨 fixed observation time，其 boundary strip 长≤t，同样付 moment O(N^-2)。不同 branch 不强加 order；仅已有 response ordering indicator 变动有 t strip，其他 low cov/response exp(−q|time|) Lipschitz。Stationary prehistory 所有自由时间由低 bridge tree anchored decay 控制，T0→∞不增 R 阶。每 shell collapse error O(N)，总 O(R)。

Collapsed graph 与一次 M_R 加一次 D° 的 fixed-low stationary mixed coefficient 对应：每条低 response/leaf leg 上插入 M_R vertex，展开为两 J 内部 response+covariance；内部 ordered input permutations 正由 κ_a 计入，外部两 bridge legs 不变。有限 common low F 包含所有 bridge sums；M_R 对角实偶，D° restricted F 仍 gradient potential。所有 stationary prehistory 与 observation propagation placements 均含，而非仅 gap 内。固定 R 足够小参数保持正质量，u≥0 quartic 可积，所以两 gradient perturbations 的 additive noise family exact detailed balance，任意固定 h 的 arrow 恒零。故 collapsed coefficient exact zero，即使 M_R 方向依赖 R³ volume/R² surface（不是只删 scalar mass）。

## 4. 严格范围

上述 explicit normal-ordered Gaussian anchor 的完整 connected stationary b,c four-point fixed-h coefficient 满足

    |∂_u [j²] F_h|_{u=0}| ≤ C(r,h,b,c) (1+R).

常数未数值定价。唯一 R³/R² topology 在真正 stationary+propagator reversible collapse 中消去，全部其它 topology 绝对 O(R)。故上一 conditional kernel 的 R² 非该完整 arrow 中不可抵消物理项。原 uncompensated J zero-mode tadpole 与 W mass insertion 混合响应未覆盖（可能 R-dependent）；实际 H=0、固定 u=1/drive/非凸 critical family 也未证。不能交换 u,R limits，O(R) 仍不足 Jp 所需相对抑制，无 Gate D 结论，无物理采样。
