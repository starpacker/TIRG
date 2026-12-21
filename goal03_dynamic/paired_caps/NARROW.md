# B 原五帧方向奇矩的噪声分解

在固定三维连续稳态盒内，原 B 读出能给出正的方向信息下界。沿用[原冷算](../../goal03r3/cold/checked.json)的同一均值下端，得到
$$
 E_PO\ge1.329436915\,10^{-6},\qquad
 E_PO^2\le0.00001681049113806346409,\qquad
 D(P\Vert\Theta_\#P)\ge2.1027375065358364\,10^{-7}\ {\rm nat}.
$$
均值与二矩均指 [原见证](../edge_review/PROOF.md)，三条腿依次为 $K=(9,18,45)$，五帧相隔 $h=.004$，统计量是相邻四条边的三腿实部等权平均，不截幅。三个独立噪声腿的各单项均无重复，故均值不变。KL 下界由方向奇性及 $2(E_PO)^2/E_PO^2$ 给出。此结果继承原条件风险，未控制离散启动到连续稳态的转移，无法由单盒推出临界标度。

在仓库根执行 **python -B -X utf8 goal03_dynamic/paired_caps/narrow.py**，核对 [narrow.json](narrow.json)。程序先在同一解释器完整重算 [second.py](second.py)，逐字段对比 [witness.json](witness.json)，再做下述替换。原有幂矩输入的独立复算命令为 **python -B -X utf8 goal03_dynamic/paired_caps/quartic.py**，对应 [moments.json](moments.json)。根式用整数外包，指数和积分用交错级数 14、15 阶端点，成本向上、KL 下端向下显示。复算只读校准方差与已有证书，不生成样本或轨迹。

## 可见三壳的二阶费用

记 $U$ 为原二次流，$v$ 为真稳态速度，$T=v-U$ 为梯度，$\mu(v\cdot T)=0$。对投影 $P_S$ 至任意实子空间，
$$
 \mu\|P_Sv\|^2
 =\mu\|P_SU\|^2+\mu[T\cdot(2P_S-I)U]-\mu\|(I-P_S)T\|^2
 \le\mu\|P_SU\|^2+\tau\sqrt V.
$$
这里 $2P_S-I$ 是等距反射。取 [paired](../local_residual/paired.json) 的 $\tau\ge\|T\|_2$，取 [channel](../channel/rescale.json) 的 $V\ge\mu\|U\|^2$。令 $S_i$ 为 [visible](../vis_flow/visible.json) 中三壳各自的 $\mu\|P_iU\|^2$ 上端。投影至三完整壳的并，得到 $H_2^{\rm obs}=\sum_i S_i+\tau\sqrt V\le .829811478115681004$。所以 [联合角向不等式](../b_floor/PROOF.md) 第 3 节在 $p=2$ 可以用 $c_{i2}^2=H_2^{\rm obs}/n_i$，因为 $\sum_i n_i\mu|v_i|^2$ 恰为该三壳之和。与高阶插值时使用这组联合常数。全场四、六阶旋度递推仍用全场二阶上端 $1.171432$。

对仅涉及一腿的增量，另取
$$
 \mu |v_i|^2 \le m_i^2 =
 \min\{S_i+\tau\sqrt V,(\sqrt{S_i}+\tau)^2\}/n_i,\qquad
 z_i(t)=\sqrt{2th}+th m_i\ge\|X_i(th)-X_i(0)\|_2.
$$
最后一步来自正反鞅半差与速度积分。各上端都是物理边缘量，未混用不同耦合上的位移。

## 冻结读出与单噪声项

按[原合同](../../goal03_final/PROOF.md)的同壳噪声，增益校正后使用 [baseline](../../goal03r4_next/baseline.json) 三个复方差各加 $3\,10^{-18}$ 得 $\nu_i$。程序另核对原开发包的 camera_var 和开发锚点 var 之间绝对差不超过 $2\,10^{-18}$，两者均在上述保护内。原观测源码把实虚部各乘 $\sqrt{\nu_i^{\rm actual}/2}$。时间间隔和噪声方差为固定读出参数。连续稳态只改变隐场律，未改变读出核。对清洁历史条件化，按噪声出现的腿和帧组合分组。不同集合正交，同一非空集合有零伪二矩。故每一集合的费用为复系数二矩乘方差之积再除 32，其中平均四边贡献 $1/16$，取实部贡献 $1/2$。

固定噪声腿 i，以 u 表示该帧的清洁场，j,l 为余下两腿。写边权 $w_i$ 与原文相同。相邻帧场 X 给出的单噪声系数，按以后或以前取正或负号，是
$$
 F(X)=w_jX_j u_l+w_l X_l u_j-w_i X_j X_l .
$$
首、末帧各一项，中间三帧有 $F(X^+)-F(X^-)$。令 $q_k=K_k+2.974$，$\rho_k=e^{-q_k h}$，$d_k=(1-\rho_k)/q_k$，$\sigma_k^2=(1-\rho_k^2)/q_k$。两侧各自用 [同向鞅](../b_floor/PROOF.md) 第 4 节的真实变常数公式
$$
 X_k^\pm=\rho_k u_k+M_k^\pm+A_k^\pm,\qquad
 \|A_k^\pm\|_4\le f_k^\pm
 =d_k\big(\|D_k\|_4^{\rm up}+2\,1_{\pm=-}\,c_{k4}\big).
$$
这里 $D_k=B_k+q_kX_k$，取 [second.py](second.py) 用的原四阶与新四阶上端之小者。给定 u，各侧 $M_k^\pm$ 按不同腿相互独立，是复方差 $\sigma_k^2$ 的圆复高斯，四范 $b_k=(2\sigma_k^4)^{1/4}$。同一中间帧以前和以后两条路径给定 u 独立，正向和反向创新由对应半段路径分别确定。因此这两条相邻边的创新条件独立。这里没有对同一条边上的正反创新取独立，也没有假定位移余项与创新独立。

对 $X_k=\rho_k u_k+\xi_k$ 展开，有
$$
 F(X)=C u_j u_l+c_j u_l\xi_j+c_l u_j\xi_l-w_i\xi_j\xi_l,\quad
 C=w_j\rho_j+w_l\rho_l-w_i\rho_j\rho_l,\quad
 c_j=w_j-w_i\rho_l,\quad c_l=w_l-w_i\rho_j .
$$
程序以多线性表达式的长方体顶点外包系数绝对值。令 $P_i\ge\mu|X_i|^2$，$B_{i4}\ge\|X_i\|_4$，$U_{i4}\ge\|X_j X_l\|_2$。单侧只留创新时，常数外的三项条件中心化且正交，二矩总价为
$$
 G_i=|c_j|^2 P_l\sigma_j^2+|c_l|^2 P_j\sigma_l^2
             +|w_i|^2\sigma_j^2\sigma_l^2 .
$$
含 A 的部分按四范乘积支付
$$
 E_i^\pm=|c_j| f_j^\pm B_{l4}+|c_l| f_l^\pm B_{j4}
       +|w_i|(f_j^\pm b_l+f_l^\pm b_j+f_j^\pm f_l^\pm).
$$
于是首、末帧系数二范分别至多 $\sqrt{|C|^2U_{i4}^2+G_i}+E_i^\pm$。中间帧中 $C u_j u_l$ 逐路径相消，二范至多 $\sqrt{2G_i}+E_i^++E_i^-$。每个位置再与 [edge2](../edge2/check.py) 的直接界取小。回执中每腿 selected 顺序为首、末、中间。平方求和时中间位置乘三，按 $\nu_i/32$ 计费。

## 双噪声、三噪声和总账

两条噪声腿为 j,l 时，同帧位置两端和中间三处合付 $w_i^2(2P_i+3 z_i(2)^2)$。跨相邻帧共有八处，系数形如 $w_l x_i-w_j y_i$。平稳等二矩给精确恒等式
$$
 E|w_l x_i-w_j y_i|^2=(w_l-w_j)^2 E|x_i|^2+w_l w_j E|x_i-y_i|^2.
$$
故每处支付 $(w_l-w_j)^2P_i+|w_lw_j|z_i(1)^2$。该两类均乘 $\nu_j\nu_l/32$。三噪声位置合计 $8\sum_i w_i^2$，乘三方差积再除 32。

清洁平均四项按原序的均方根上端为 .002667854、.000446972、.000134680、.000792642。平方和之前先对这四项取三角。再加一、二、三噪声的二矩上端，依次为 $4.666640\,10^{-7},4.868677\,10^{-9},2.273653\,10^{-11}$。证书的最终结果取未显示舍入的有理数求和。相比 [原统一噪声回执](witness.json) 二矩上端降低约 14.6%，这是同一读出证明费用的变化。
