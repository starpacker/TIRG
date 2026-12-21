# 固定相机 B 的六个非负矩下界

原固定盒连续主动稳态下，[冷算支持式](../../goal03r3/cold/AUDIT.md)中力和场的非负费用有正下界。以原顺序 K=9,18,45，取 $D_i=(L+K_i+3)X_i$。下表只列向下截短值。按原 d,x 权逐项得到 $\mu F\ge .00002283823623362023$，联合使用梯度预算得到 **$\mu F\ge .00002552364948853137$**。该值只约束原六项。对 $\mu(J-F)$ 的估计不能靠直接加上本下端消除另一条支持式中仍需支付的正费用。

|K|$\mu |X_i|^8$ 下端|$\mu |D_i|^{8/3}$ 下端|
|---:|---:|---:|
|9|.00026471734177|.00238212785613|
|18|.00004385514027|.00319625093619|
|45|.00000215933664|.00273831681757|

从仓库根复算以下两个脚本，对照 [graph.json](graph.json) 及 [lower.json](lower.json)。运算不使用抽样。沿用已有共同耦合证书，没有添加统计事件。

~~~powershell
python -B -X utf8 goal03_dynamic/b_positive/graph.py
python -B -X utf8 goal03_dynamic/b_positive/lower.py
~~~

## 1　共同耦合与场的支持

沿用 [Stein](../stein/PROOF.md) 的同一弱耦合，$Z=\beta e_0+G,\ \beta=.824,\ G\sim N(0,Q^{-1}),\ Q=K+2.974$。记 $W=X-Z=W_0+u$，$s=\|W\|,\ w=\|u\|,\ T=\|\nabla W\|^2$，空间积分归一化。群平均后保持[二阶耗散](../burn_stein/PROOF.md)给出的
$$
 E(s^2+\alpha T)\le H=(.1618355230748832)^2+.00141911(.154484034901563),
 \quad\alpha=.66871,\quad ET\le .038501515807248 .
$$
第一式来自对 $s^2/2$ 用联合生成元并丢弃四次阻尼，噪声二范取 [HS 表](../stein/signed.json)。后文 $E s^{p-2j}w^{2j}$ 和 $E s^{p-2j}w^{2j-2}T$ 取 [free_mean/mixed](../free_mean/mixed.json) 中第 p 阶的 moment、gradient 第 j 行，$Es^p$ 取 s 栏的 p 次幂。

对一条非零模写 $x=\sqrt{q_i}X_i,\ z=\sqrt{q_i}G_i$。每个 $t\ge0$ 有 $|x|^8\ge4t^3|x|^2-3t^4$，故对 $\lambda>0$，
$$
 |x|^8+\lambda |x-z|^2\ge a(t)|z|^2-b(t),\qquad
 a(t)=4t^3/(1+4t^3/\lambda),\quad b(t)=3t^4 .
$$
取 $t=j/20,\ j=0,\ldots,160$。因 $db/da=t(1+4t^3/\lambda)^2$ 递增，相邻交点递增。$|z|^2$ 为均值 1 的指数分布，逐段最大值的积分恰为 $\sum_j\Delta a_j\exp(-\Delta b_j/\Delta a_j)$。除以 $q_i^4$ 后记为 $L_i$，则
$$
 \mu|X_i|^8\ge L_i-\lambda_i E|W_i|^2/q_i^3 .
$$
单腿取 $\lambda=(410,1020,2150)$，用 $n_i K_i E|W_i|^2\le ET$，壳重数 $n=(6,12,24)$。联合版取 $\lambda=(793,2263,68908)$，对 $\sum x_i L_i$ 仅扣 $ET\max_i x_i\lambda_i/(n_i K_i q_i^3)$。程序对 $e^{-r}$ 用零下端覆盖 $r\ge35$。否则对 $e^{r/16}$ 的 25 项次多项式取上包，加第 25 次项的 $1/8$ 覆盖余项，因后续比值不超过 $35/(16\cdot26)$。再取倒数十六次幂并向下舍入。

## 2　以真实力的高斯值支撑

固定壳 S，含全部正负方向，$n=|S|$。把 $D(Z)$ 当成空间实场，记 $A=P_SD(Z)/n$，$f=\sum_{i\in S}|D_i(Z)|^2/n$，$g=E_\gamma f$。实空间内积和群对称给
$$
 \sqrt{g\,\mu|D_i(X)|^2}\ \ge\ E\langle A,D(X)\rangle
 = g+\tfrac12 E\langle\nabla_G f,W\rangle+
 E\int A\left[-ZW^2/2+.02|\nabla W|^2-W^3/6\right].
$$
空间乘积在积分前不再截断。力的线性部分精确保留 $K+3$。设 $V_b=1/(K_b+2.974)$，球外为零。$D_i(Z)$ 的一至三阶 Wick 有序核依次为
$$
 c_1=2-(\beta^2+\sum_b V_b)/2,\quad
 c_2(b,d)=(K_b+K_d-K_i)/100-\beta/2,\quad c_3=-1/6,
$$
各核支撑在输入和为 i。于是 g 为各阶核平方按输入方差乘积求和、再乘阶乘的和。

写 $f_\ell$ 为 f 的第 $\ell$ 阶 Wick 部分，$a_\ell=E f_\ell^2$。令 $z_\ell$ 为同一完全配对和在每个配对中乘零频跨边数。Wick 求导等价于标出一条跨边并去掉其方差，故
$$
 E\|Q^{-1/2}\nabla f\|^2=\sum_\ell\ell a_\ell,\qquad
 V_0 E|\partial_0 f|^2=\sum_\ell z_\ell .
$$
非零模的 $q_k/(1+\alpha K_k)$ 在 $K_k=9$ 最大，故线性代价为
$$
 L=\tfrac12\sqrt{H\sum_\ell[2.974z_\ell+
 (9+2.974)(\ell a_\ell-z_\ell)/(1+9\alpha)]}.
$$

**四顶点有理收缩。** [graph.py](graph.py) 将两份 f 的四个输出按 $(i,-i,j,-j)$ 排列。无自环，重边表 $m_{ab}$ 的各顶点度 $d_a$ 在 1 到 3 之间。配对重数 $\prod_a d_a!/\prod_{a<b} m_{ab}!$。只保留跨越前后两组的边数 $\ell>0$，每条边动量在两端互反，权为 $V_k$。逐顶点乘上列核，对 $i,j\in S$ 平均。允许每组内部交换及两组互换，共 34 种加权图。断开图是两个二点内积，标零动量时用相应阶的标记核。连通且边数不超过五时以三条树边守恒消元，最多两条自由边。编码 $k_x+31 k_y+31^2 k_z$ 对涉及的整数和不混叠，树边解为连通分量一侧的输出和与至多两个自由动量之差。浮点仅提议树逆，逐项验证整数逆；协方差均化为共分母的任意精度整数。

六边时四核皆为 $-1/6$。合并重边后成四环的，双边总动量 p 给卷积 $V*V(p)$，相应零边标记给 $2V_0 V_p$，沿环按顶点守恒只留一条自由总动量。完全图记四条跨边的动量为 $p,r,b,-p-r-b$，则除去核常数与壳平均后的求和为
$$
 \sum_{p,r,b} V_p V_r V_b V_{-p-r-b}
       \big(\sum_{i\in S}V_{i-p-r}\big)\big(\sum_{j\in S}V_{j-p-b}\big).
$$
标记零动量乘 $4\,1_{p=0}$，利用的是全壳求和对四条跨边的置换对称。

## 3　非线性位移的费用

记 $P=E_\gamma\int A^2 Z^2$。令 $A_*=A(0)$ 表示空间原点场值，$\delta$ 为 G 沿向量 $(V_k)_k$ 的导数，故高斯分部两次及平移对称给
$$
 P=(\beta^2+\sum V_k)g/n+4\beta E[A_*\delta A_*]
    +2E[(\delta A_*)^2+A_*\delta^2 A_*].
$$
[lower.py](lower.py) 按上列 Wick 核收缩。$n\delta A_*$ 的零、一、二阶系数为 $c_1\sum_{i\in S} V_i$、$2\sum_{i\in S} c_2(k,i-k)V_{i-k}$、$-\sum_{i\in S}V_{i-k-l}/2$。$n\delta^2 A_*$ 只需一阶系数 $-\sum_{i\in S}(V*V)_{i-k}$。

利用 $\|A\|_2=\sqrt{f/n}$，$\|A\|_\infty\le\sqrt f$，$\int A=0$。对 $W_0^2,2W_0u,u^2$ 的三项分别按 Cauchy 支付
$$
 \tfrac12\sqrt{E s^4}\,[E_\gamma f^2(1+2/n)/q_i^2]^{1/4},
 \quad\sqrt{P E(s^2w^2)},\quad
 \tfrac12\sqrt{P\left(\sum_{k\ne0}K_k^{-1}\right)E(w^2 T)} .
$$
第一项将 $\int AZ$ 化为 $\int AG$ 再用壳高斯四矩，第三项用 $\|u\|_\infty^2\le T\sum K_k^{-1}$。驱动用 $T\le81w^2$ 给 $.02\sqrt{81g E(w^2T)}$。三次项的纯零模为零，其余用 $\|u\|_\infty\le\sqrt{122}w$ 得
$$
 \frac{\sqrt g}{6}
 \left[3\sqrt{E(s^4 w^2)/n}+3\sqrt{E(s^2w^4)}+\sqrt{122 E w^6}\right].
$$
扣完各项后除以 $\sqrt g$ 得二范下端，升到 $8/3$ 次即给所需矩下端。根式以整数幂向外核验。静态力和场的估价均未涉及新的传播近似，不据此判断初态、步长或三维标度。
