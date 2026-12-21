# 标记输入列的带权平方与零模生成元

对原三维连续稳态，令 $q_i=K_i+2.974,\ K_i=9|i|^2$，$M_i=(DB+q_i I)e_i$。此处 $e_i$ 是复 Fourier **输入**方向。列长平方等于同一共轭对的实余弦、正弦归一列平方的算术平均。令 $Y=X_0-.824,\ \phi=X-X_0e_0,\ V=\|\phi\|^2,\ U=Y^2+.115 V$。下表是 $\mu U^j\|M_i\|^2$ 的向上舍入值，完整值在 [checked.json](checked.json) 的 upper[K][j]。

|$K_i$|0|1|2|3|4|
|---:|---:|---:|---:|---:|---:|
|9|29.478|36.904|94.211|444.384|3351.242|
|18|26.279|33.317|85.535|405.025|3064.502|
|45|19.248|25.020|64.773|307.168|2335.003|

## 1　真实列及投影

记 $S=\{i\in\mathbb Z^3:|i|\le3\}, N=S\setminus\{0\}$，$z=.824,\ h=1.974-z^2/2$。用 $r$ 表示输出减输入的频率。对 $i+r\in S$，
$$
 (M_i)_{i+r}=
 \begin{cases}
 h-zY-(Y^2+V)/2,&r=0,\\
 -(Y+z+.36\,i\cdot r)\phi_r-\tfrac12(\phi^2)_r,&r\ne0.
 \end{cases}
$$
主动项来自 $2g\nabla X\cdot\nabla e_i$，角频的系数为 $-2g\cdot9$。球外 $\phi_r=0$，平方场保留完整卷积。对一个固定壳中的全部有符号 i 取均匀平均，各壳在本题中均为单一立方群轨道。因 $U$ 群不变，期望不变。记
$$
 (a_r,b_r,c_r)=E_i\,\mathbf1_{i+r\in S}(1,z+.36i\cdot r,(z+.36i\cdot r)^2).
$$
非零 r 的贡献为
$$
 (a_r Y^2+2b_rY+c_r)|\phi_r|^2+
 (a_rY+b_r)\Re\big[\bar\phi_r(\phi^2)_r\big]+\tfrac14a_r|(\phi^2)_r|^2 .
$$
这一步只在 i 上平均，保留给定 r 的球边缘与交叉符号。

## 2　用真实稳态约束消去最高次均匀场

展开 $U^j=\sum_{l=0}^j\binom jl .115^l Y^{p} V^l,\ p=2(j-l)$。只在 $l=0$ 项加 $d L(Y^{p+2}/(p+2))$，$d=0,3/2$ 分别计算。下文 $l>0$ 置 $d=0$。这里 L 是真实前向生成元。令 $m=Y+z$，则
$$
 L(Y^{p+2}/(p+2))=Y^p\left[
 p+1+Y\left(-m-m^3/6-mV/2-\tfrac16\int\phi^3+.02\sum_r K_r|\phi_r|^2\right)\right].
$$
稳态下该式均值为零，可先截断再由多项式矩有限去截断。按固定 $l,p$ 取出 $Y^pV^l$，纯均匀场多项式为 $\sum_{r=0}^4 s_rY^r$，其中
$$
 (s_0,s_1,s_2,s_3,s_4)=
 (h^2+(p+1)d,\ -2hz-d(z+z^3/6),\
 z^2-h-d(1+z^2/2),\ z(1-d/2),\ 1/4-d/6).
$$
因此 $d=3/2$ 消去最高 $Y^{2j+4}$ 项。余下场的二次项系数为
$$
 c_r-h+m_rY+[a_r+(1-d)/2]Y^2,\qquad
 m_r=2b_r+z+d(K_r/50-z/2).
$$
另有 $V^2/4$、加权平方场及交叉项。置 $t_r=a_r-d/6$，交叉改为 $(b_r+t_rY)\Re[\bar\phi_r(\phi^2)_r]$，因为 $\int\phi^3=\sum_r\bar\phi_r(\phi^2)_r$。

逐项核对 $s_1,s_2<0$ 及 $m_r\ge0$ 对所有 $r\in N$ 成立。取 $D=-4s_2$，令 $m_*=\sum_{r\in N}m_r|\phi_r|^2$，有
$$
 s_2Y^2+(s_1+m_*)Y
 \le s_1^2/D+\min\left(|Y|m_*,\ V\sum_{r\in N}m_r^2|\phi_r|^2/D\right).
$$
第一种只吸收 $s_1Y$，第二种把整个线性项配方，用 $s_1m_*\le0$。程序分别计价后取小。其余纯 Y 奇次项用绝对值，乘 $|\phi_r|^2$ 的非正偶次系数可舍掉。

对交叉项在稳态与动量上同时用 Cauchy，付两项几何平均
$$
 \mu Y^pV^l\sum_{r\in N}a_r |(\phi^2)_r|^2,\qquad
 \mu Y^pV^l\sum_{r\in N}
 \frac{b_r^2+2|b_r t_r||Y|+t_r^2Y^2}{a_r}|\phi_r|^2 .
$$
原列直接产生的平方场项用全部 $r\ne0$，交叉配方只需 $r\in N$，程序检查后者的 $a_r>0$。

## 3　比较高斯、位移与四阶卷积

使用 [burn_stein 的同耦合](../burn_stein/PROOF.md)及[位移角度分配](../collapse/PRICING.md)。记 $Y=G_0+W_0,\ \phi=G+W_\perp$，G 为非零模高斯，$u=|W_0|,\ w=\|W_\perp\|$。程序以 $|G_0|+u$、$\|G\|+w$ 幂展开。纯标量项使用同上游的 absolute。对于 $\sum d_i|\phi_i|^2,\ d_i\ge0$，用 $\max d_i$ 乘 V，另将其平方根用
$$
 \Big(\sum d_i|G_i|^2\Big)^{1/2}+w\sqrt{\max d_i}
$$
上包，两个结果取小。这里 $d_i=d_{-i}$，高斯括号内二次式的第 n 阶累积量为 $2^{n-1}(n-1)!\sum_{i\in N}(d_i/q_i)^n$。

对平方场设 P 为 $\sum_{r}a_r|(G^2)_r|^2$，r 取上一节所需的非零输出集合。给定权 $Y^p V^l$，相应真实平方场的加权二范按 $G^2,2GW_\perp,W_\perp^2$ 三部分用 Minkowski。

* **纯高斯。** 令 $R_r=\sum_{i+j=r}a_r/(q_iq_j)$，$i,j\in N$。P 的零阶 Wick 系数为 $2\sum R_r$，二阶核范为 $\sqrt{\sum_i (4\sum_{j}a_{i+j}/(q_iq_j))^2}$，四阶核范至多 $\sqrt{\sum R_r^2}$，因为对有序的两对输入用同一 r 配对，投影到对称核只减范数。其余输出权延拓为零。用[有序 Wick 乘法](../stein/noise.py)估计 P 的各正整数矩。两个核阶为 $k,j$，收缩 l 对时乘 $\binom kl\binom jl l!$ 并输出到 $k+j-2l$，收缩范数由两核范数乘积控制。递推的零阶就是矩的上端。
* **混合项。** 令 $A_{ri}=\sqrt{a_r}G_{r-i}$。逐项方差为 $a_r/q_{r-i}$，缺失的非零动量输入取零。方差矩阵 $\mathbb E AA^*,\mathbb E A^*A$ 对角元为各行和、列和，非对角由动量正交消失。令两组对角元合列为 v。对 $n\ge2$，高斯自伴扩张的[迹递推](../feedback_op/PROOF.md)给
$$
 \mathbb E\|A\|_{\rm op}^{2n}\le
 (2n-1)!!\,\frac{\sum v_i^2}{2}(\max v_i)^{n-2}.
$$
具体在四次用 $\mathbb E\,\mathrm{tr}(AA^*)^2\le 3\sum v_i^2/2$，之后每阶乘 $(2n-1)\max v_i$。二次直接用行和总量。混合项定价为 $2\|A\|_{\rm op} w$。
* **纯位移。** 逐输出 Cauchy 给 $|((W_\perp)^2)_r|\le w^2$。也可先乘有序配对数 $n_r$ 再加平方模乘积，各有序对最多使用一次，故统一平方系数可取 $\min(\sum_r a_r,\max_r a_r n_r)$。

程序 raw 处理 $\mu |Y|^g\|\phi\|^v w^b F^t$，其中 F 为所需非负高斯量。幂展开中出现 $u^i w^{b+j}$ 时，取 $x=(i+b+j)/r$，$r=2,4,\ldots,14$，$x\le1$。该位移项的 $1/x$ 范由 angle 支付，余下高斯项付 $1/(1-x)$ 范。后者先独立提出 $G_0$，再对 $\|G\|$ 与 F 取 Hölder，按相邻整数矩对数凸插值。对算子范可直接取更高偶数范。零分母时只允许对应项为常数。未假设高斯与位移独立。

复算时在仓库根目录运行下列命令，以标准输出核对 JSON。程序同时列出 $d=0$ 的直接对照。新量为原物理稳态的静态列价，未使用任何新增轨迹或确认集，并不单独证明相机 KL 的符号或标度。

~~~powershell
python -B -X utf8 goal03_dynamic/jac_cost/check.py
~~~
