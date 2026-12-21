# 真半群的时间频率与高动量耗散

高动量输出不能在整个时间区间持续保有同样的二范。把这个限制与时间频率共同使用，单标记第四次漂移的全阶费用由 10.05188 降为 9.74312 微单位。这里沿用原三维生成元与十点时间格。结果仍是浮点筛查，不是原信号的两侧区间。

## 一　只提取七至九阶输入

第四次漂移以前的 m 不含反向标记 i。m≤6 使用[完整方向内积](../density_lag_onepair/REPORT.md)，这里保留原[时间频率计算](../density_mark_outer/REPORT.md)中 m=7,8,9 的部分。V 全部产生的部分有三腿新生、m=7,8,9，两腿新生、m=7,8。其余 V 消去、第三次力的常数与线性输入均用 [旧表](../density_reflect_high/expanded.json) 逐项支付。V 空时未进入角矩的只剩 m=7 线性漂移。原始 [core.py](core.py) 先在这个较小的时间族上重配频率。高支费用从 9.19019 变为 8.91839，单独与 m≤6 表的前三列相加后与旧合并表逐列取小，全部为 10.03410。

## 二　角向 Gram 的动能分配

使用[角向占数证明](../density_reflect_high/OCCUPANCY.md)中的各个幸存动能箱。对第四力的每个顶点，令其实际角向乘子为 $0\le F\le\phi$。第三力的新生词动能记作 l。保留全部新生动能标签的未加权 Gram 是 $U_l$，乘 F 后为 $G_l$。已存角矩只给出了 $G=\sum_l G_l$。现在有
\[
 0\preceq G_l\preceq\phi U_l,\qquad
 \sum_l U_l=U .
\]
[caps.py](caps.py) 不显式枚举七阶词。三条新生腿按固定求导总动量，把一条腿与两腿的逆频率卷积相乘再按动能分组。两条新生腿在 m=8 同理，m=7 则使用有向合并时保存的两列 Gram，按每个允许动能带入 $\beta^2,\beta,1$。V 并入幸存词的权重保持原定义。所有组的 $\sum_l U_l$ 对储存的未加权矩阵最大相对差在 $3.25\,10^{-13}$ 以下。

设时间费用矩阵投回列空间为 $A_l$。利用 Abel 求和，
\[
 \sum_l\operatorname{tr}(A_lG_l)=\operatorname{tr}(A_1G)
  +\sum_{l>1}\operatorname{tr}\big((A_l-A_{l-1})\sum_{t\ge l}G_t\big).
\]
令 $\Delta=A_l-A_{l-1}$，$P(B,D)=\operatorname{tr}(B^{1/2}DB^{1/2})_+$。若 $0\preceq S\preceq B$，则 $\operatorname{tr}(DS)\le P(B,D)$。由此每个增量均可取以下三项的最小值
\[
 P(G,\Delta),\quad
 \phi P(\textstyle\sum_{t\ge l}U_t,\Delta),\quad
 \operatorname{tr}(G\Delta)+\phi P(\textstyle\sum_{t< l}U_t,-\Delta).
\]
第一项与第二项直接来自上包，第三项改用补集。对未加权的仿射部分直接把 $G_l=U_l$ 代入。[major.py](major.py) 用整个频率矩阵，[nodes.py](nodes.py) 用单个节点。单节点时 $\Delta=xx^\top-yy^\top$，正谱迹由二乘二内积直接算得。这一步同时改善三个费用分量。

## 三　早段耗散与后段酉频率

取 $H=-L_0,\ \kappa=1-.68261479,\ b=40.497-\kappa q_i$，$T_u=e^{-hbu}P_{hu}$。对 a、d 的相应动量空间，$H\ge q_i I$。由[真实半群形式界](../density_propagate/PROOF.md)，任意单位向量 x 给出的 $y_u=T_u^*x$ 满足
\[
 \|y_s\|^2+\int_0^s\langle y_u,2h\kappa(H-q_i)y_u\rangle\,du\le1.
\]
这里的伴随取 $\gamma$。先在平移不变的球上对杀死半群求导，伴随算子的实二次型相同。嵌入全空间后，球上半群在固定时刻强收敛，伴随弱收敛。时间区间上一致收缩给弱积分收敛。以有限个 H 谱投影取下半连续极限，再单调放开投影即得上式，故无需假设备选初向量有二阶导数。

令 $\psi_j$ 为三格 Lagrange 基乘 $e^{hbu_j}$，$z_j=\int\psi_j y_u\,du$，在 H 的每个正交谱坐标 e 上记为列 $z_e$。将时间切在整格 s 处。前 s 格的基内积矩阵是 $M=\operatorname{diag}(w_j e^{2hbu_j})$，因为原十点 Gauss 对次数 18 精确。正交投影给出
\[
 \sum_e 2h\kappa(\lambda_e-q_i)(z_e^-)^*M^{-1}z_e^-
 \le \int_0^s\langle y_u,2h\kappa(H-q_i)y_u\rangle\,du .
\]
后段从 $y_s$ 出发，取覆盖相应频率向量的正定上包 $W_s$。酉膨胀中每个频率有 $e(\omega)^*W_s^{-1} e(\omega)\le1$，故将时间基的积分向量在列空间乘 $W_s^{-1/2}$ 后求所有列范的平方和，不超过 $\|y_s\|^2$。投回原空间仍有
\[
 \sum_e(z_e^+)^*W_s^{-1}z_e^+\le \|y_s\|^2.
\]
高动量进入早段，后段同时保留酉频率。将两式相加再与不分段约束作凸组合，得到 $\sum_e z_e^*D_{\lambda_e}z_e\le1$，其中
\[
 D_\lambda=(1-\alpha)W_0^{-1}
 +\alpha\,\operatorname{diag}(2h\kappa(\lambda-q_i)M^{-1},W_s^{-1}).
\]
对输出场系数列 $f_e$ 作矩阵 Cauchy，二范平方上端为 $\sum_e f_e^*D_{\lambda_e}^{-1} f_e$。每个 $\lambda$ 的逆矩阵随 $\lambda$ 增大在半正定意义不增。故固定第四力删 a 条、生 b 条、输入动能 K 时，先以实际输出频率作旧槽 Cauchy，再逐个输入项用下界替换输出频率。其输出动能至少 $K-9a$，还至少为 $|i|^2$ 且同奇偶。次数为 $m-a+b$。仿射作用力统一取 a=1、输出阶至少 m−1。不同输出阶的平方和在该对偶估计右侧使用，不要求真实传播后仍然正交。

[timed.py](timed.py) 根据各段节点基的球 Bessel 变换核验整条频率轴。沿用原步长 .005、截止 120，尾估计只把三格改成后段格数。无分段时的单位酉约束与纯耗散直接混合没有带来改善，见 [试算曲线](timecuts.json)。两方向都以 s=1、$\alpha=.02$ 的组合最小。单这一改动对整支只省约 .01535 微单位。

## 四　回执与局限

[nodecheck.json](nodecheck.json) 的 budgets.high 对应七至九阶 8.62634，budgets.all 为单标记全部阶，三列 6.26413、2.63783、.84115，总额 9.74312。前者和后者不可相加。第一列按逐点传播及上述共同频率两种方式取小。余速和显式中心使用逐节点角矩分配改进。未进入角矩的分支仍按原节点计算。该处的连续时间频率保证只涉及已指定的分段插值基，未认证原始时间核与这些基之间的误差。未计奇异方向截断、向外舍入、准备或步进误差，没有抽样和确认集操作。不能据此宣布相机判号或通过 Gate D。

从根目录复算。ANGLE 和 RH 分别是 [方向压缩](../density_reflect_high/REPORT.md) 的六个角矩和六个旧词表目录。默认模式检查频率及最终表，双目录模式重建选中候选的角矩和逐节点费用。各试算脚本默认只显示结果。

~~~powershell
python -B -X utf8 goal03_dynamic/density_lag_oneouter/verify.py
python -B -X utf8 goal03_dynamic/density_lag_oneouter/verify.py $angle $rh
python -B -X utf8 goal03_dynamic/density_lag_oneouter/timed.py $angle $rh
~~~
