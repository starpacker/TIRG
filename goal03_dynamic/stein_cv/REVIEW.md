# 比较高斯协方差的独立复核

在[最终九壳参数](../stein/form.py)下，两项代数目标均成立。对任意实场和试向量，
$$
 I+M\succeq .29067591675614\,I,\qquad
 \delta_\gamma^2 M=-\delta_\gamma[B(Z)+Qx-e_0].
$$
这里 $e_0=E_\gamma B(Z)$ 为零动量上的常向量。第一项略作配方还可得 $.29068257110608\,I$。第二式是比较高斯的多项式恒等式，保留了减去常向量的操作。它本身不说明物理稳态等于比较高斯，也未定出原五帧信号。

## 负散度与 Wick 核

取 $m=2.974,b=.824,\ x=Z-be_{\rm unif},\ q_i=m+K_i$，令 $T=\sum_j 1/q_j$。按[原漂移](../hodge_force/PROOF.md)展开 $D=B+Qx$，常向量的零动量分量和一次 Wick 系数分别为
$$
 e_{0,0}=-b-b^3/6-bT/2+.02\sum_j K_j/q_j,\quad
 e_1=m-1-(b^2+T)/2.
$$
有序二次核为 $.01(K_i+K_j-K_{i+j})-b/2$，三次核为 $-1/6$。正的主动驱动系数来自点乘 $-9i\cdot j=(K_i+K_j-K_{i+j})/2$。

在实正交坐标，$\delta_{\gamma,a}=q_ax_a-\partial_a$ 对 Wick 多项式升一阶并乘 $q_a$。故从二次型 $p^\top M p$ 计算双负散度，只需代入 $p=Qx$ 并把所有腿放进同一对 Wick 冒号。原冒号只作用于显式 x 腿。实 Fourier 基上 $x_{-i}=\bar x_i$，负号腿也分别遵守这个规则。于是逐阶有以下等式。

* $M_0=-e_1Q^{-1}$ 给 $-e_1\sum_i q_i:|x_i|^2:$，与 $-\delta_\gamma D$ 二次项相符。
* 记 $C_k=b/2-H_k/q_k$，$r_{ij}=2/(q_i^2+q_j^2)$，$c_{ij}=q_i r_{ij}$。对 $k=i+j$，两个输入腿平均使 $(q_i c_{ij}+q_j c_{ji})/2=1$。三腿 $i,j,-k$ 中轮换输出位置，$M_1$ 升阶后得到 $\frac13\sum_{\rm cyc}q_k(C_k-d_{ij})$。按 d 的分配，$\sum q_k d_{ij}=m_3-\sum H_k$，$m_3=.01\sum_{\rm cyc} q_k(K_i+K_j-K_k)$。故此式等于 $\frac13\sum_{\rm cyc}q_k[b/2-.01(K_i+K_j-K_k)]$，正是所需符号。重复腿亦按位置计数。
* 对 $k\ne0$，同一输入腿平均将 $h_k$ 的每一对动量核换成 1。$M_2$ 的零输出替代项中 $(q_i^2+q_j^2)r_{ij}/2=1$，贡献 $\ell_0\sum_{ij}:|x_i|^2 |x_j|^2:$。故全四腿核只需对三种配对求 $\ell_{i+j}=m/6+K_{i+j}/8$ 的平均，含截球外的两腿和。若 $a+b'+c+d=0$，
$$
 K_{a+b'}+K_{a+c}+K_{a+d}=K_a+K_{b'}+K_c+K_d .
$$
故平均为 $\sum q_i/24$，等于三次漂移核升阶后取反的值。[verify.py](verify.py) 对全部 49 类壳三元组以及 599011 个有序守恒四元组核对此代数。四元组按第一腿轨道压缩，沿各轨道恢复计数。

## 一致椭圆性

减去的 Wick 常数在 p 上为对角阵，系数
$$
 W_i=\sum_{j:i+j\ne0}\ell_{i+j}c_{ij}^2/q_j+\ell_0\sum_j r_{ij}/q_j .
$$
第一项的缩并要求两个 x 腿相等，且两边总动量相等，因而 p 的两腿也相等。对每个非零球内输出 k，任取实数 $t_k$，把线性部分写作
$$
 \operatorname{Re}\bar p_k\left[(C_k-t_k)h_k-
       \sum_{i+j=k}c_{ij}(d_{ij}-t_k)p_i x_j\right].
$$
$C_0=0$，规定 $t_0=0$。第一项与 $\ell_k|h_k|^2$ 配方，第二项逐对与 $\ell_0r_{ij}|p_i x_j|^2$ 配方。每一对只扣一次，未用的球外平方项非负。由于 $d_{ij}=d_{ji}$，$c_{ij}^2/r_{ij}$ 的输入腿平均等于 1。得到各对角下界
$$
 1-e_1/q_k-W_k-\frac{(C_k-t_k)^2}{4\ell_k}
 -\sum_{i+j=k}\frac{(d_{ij}-t_k)^2}{4\ell_0}.
$$
全取零时最小值在 $K=9$。对 $k\ne0$ 取 $t_k=(\ell_0 C_k+\ell_k\sum d_{ij})/(\ell_0+\ell_k n_k)$，$n_k$ 为有序输入对数，每个非零槽增加 $t_k^2(1/\ell_k+n_k/\ell_0)/4$，最小值移至均匀模。$K=81$ 两轨道分开计算。见[逐轨道下界](checked.json)。

## 实坐标方向导数交叉检查

[real_test.py](real_test.py) 在全 123 个实正交方向用 cos 和 sin 基显式组装，固定零场、纯均匀场和两组全模有理坐标。记 $a=Qx$，计算
$$
 \delta_\gamma^2M=M(a,x)-\operatorname{tr}(QM)
 -2a\cdot\operatorname{div}M+\operatorname{div}^2M .
$$
第三项用二次型极化和中心差分，微分时固定 a。最后一项中对于 $|p^\top Gx|^2$ 收缩为 $|\operatorname{tr}G|^2+\operatorname{Re}\sum_{ij}\bar G_{ij}G_{ji}$，辅助对角部分为 $2\ell_0\sum_i r_{ii}$。另一侧直接用 $13^3$ 等距空间网格计算 B 及梯度平方，频率最高 9，保留输出的频率最高 3，故 $13>9+3$ 足以防止混叠。漂移的三次项用步长 1、2 的中心差分作 Richardson 消去。四组双精度绝对差均小于 $10^{-9}$。该项仅为数值交叉核对。

~~~text
python -B -X utf8 goal03_dynamic/stein_cv/verify.py
python -B -X utf8 goal03_dynamic/stein_cv/real_test.py
~~~
