# 联合生成元给出的一阶有符号迁移

用[共同耦合](../zero_static/PROOF.md)，取 [trial_QA 的 Wick 多项式](../triangle2/STATIC.md) $P$，即原五帧曝光减原点的静态项 $\mathcal Q(A')$。在原 123 实模有限盒、连续主动稳态，令 $Z\sim\gamma$ 是均值 $.824e_0$、精度 $Q=K+2.974I$ 的比较场，$W=X-Z$。系数表的 Wick 坐标为 $Z-.824e_0$。对 $F=\nabla P(Z)$，有

$$
 -2.178363029973565\,10^{-6}\le E(W\cdot F)\le
 2.139967449475578\,10^{-6}.
$$

该项在不同耦合上可以不同。此处选取同时满足全部联合多项式生成元恒等式和已认证位移预算的耦合，因而可与同一耦合上的其他 Taylor 项合并。这里只控制一阶，未给出整个静态多项式或有限传播的符号。沿用 [W₆](../ten/PROOF.md) 的条件事件，不需要新的样本。

## 1　保留真实位移耗散

写 $\mathcal D(x)=B(x)+Q(x-.824e_0)$，$R=R_1+\delta(N^2)$，$N,R$ 用 [t228 的固定比较流](../t228/PROOF.md)。考虑 $-L_0 U=P-\gamma P$，$L_0$ 是比较 OU 生成元。直接代入 $\mathcal L_{\rm joint}(W\cdot\nabla U)$，用 $\nabla L_0U=L_0\nabla U-Q\nabla U$ 可得
$$
\begin{aligned}
 E W\cdot F={}&\gamma[R\cdot\nabla U-2(N+N^2):\nabla^2U]\\
 &+E[(\mathcal D(X)-\mathcal D(Z))\cdot\nabla U]\\
 &+E[W\cdot(\nabla^2 U\,(\mathcal D(Z)-R)+(2N+N^2):\nabla^3 U)] .
\end{aligned}
$$
第二行仍含二、三次位移力，直接分别付绝对值会失去符号。以下改用同一联合生成元对 $\|W\|^2/2$ 的恒等式，把三次力留在耗散中，按目标 F 选取位移的平移方向。

记 $\Pi$ 为带限投影，$k_i=9|i|^2$，定义实对称算子
$$
 D=I+K-.0006K^2,\qquad C u=.02\Pi[(KZ)u] .
$$
由 [03R.21 的配方](../../goal03r21/diss.md)取零保留四次项，
$$
 -W\cdot[B(Z+W)-B(Z)]\ge W^\top(D-C)W .
$$
确切地，先对 $W^2$ 完成平方留下 $(ZW)^2/2-3(ZW/2-.01 KW)^2/2=(ZW+.06KW)^2/8-.0006(KW)^2$。因此
$$
 E[W^\top(D-C)W]\le E(W\cdot R)+\gamma\|N\|_{\rm HS}^2 .
$$

设 $Y=D^{-1}F$。对任一 $\sigma=\pm1$ 和 $t>0$，在此式两边加入目标，并令 $V=W-\sigma tY$。逐项展开抵消线性 D 项，得到
$$
\begin{aligned}
 2\sigma t E(W\cdot F)\le{}&\gamma\|N\|_{\rm HS}^2
 +t^2\gamma(F\cdot Y+Y\cdot CY)+\sigma t\gamma(R\cdot Y)\\
 &+E[V\cdot(R+2\sigma t CY)-V^\top(D-C)V].
\end{aligned}
$$
这是代数平移，不要求 V 是另一个运输问题的解。

## 2　尾部和平方完成

取 $H=14.5,\ h=H/50,\ d=1.1$。用 [t228 的非零模卷积界和带限尾](../t228/PROOF.md)，令
$$
 J_0=1-hd,\quad J_i=D_i-h(1.529+1/d)k_i\ (i\ne0),\quad z=\|\nabla_{\rm space}Z\|.
$$
实场有 $\|V\|_\infty\le\sqrt{123}\|V\|$，故
$$
 V^\top(D-C)V\ge V^\top J V-.18\sqrt{123}(z-H)_+\|V\|^2.
$$
各 $J_i>0$。令 $L=.18\sqrt{123}\|(z-H)_+\|_2$ 的上端，由 [t228 第 2 节](../t228/PROOF.md) 平移后的 Gamma 正和计算。用 $E\|W\|^6\le .4762^6$ 和 $\|\|Y\|\|_4\le Y_4$，尾部期望不超过 $2L(.4762^2+t^2Y_4^2)$。对 V 完成平方给其余部分上端
$\gamma\|J^{-1/2}(R+2\sigma t CY)\|^2/4$。

写 $\rho=\max_i q_i/J_i$，$q_i=k_i+2.974$。于是以
$$
 A=.012608+\rho\,.006391/4+2L\,.4762^2,\qquad
 B_*=\gamma(F\cdot Y+Y\cdot CY+\|J^{-1/2}CY\|^2)+2L Y_4^2
$$
的上端，优化 $A/(2t)+tB_*/2$ 给
$$
 \left|E(W\cdot F)-\tfrac12\gamma\langle R,Y+J^{-1}CY\rangle\right|
 \le \sqrt{A B_*}.
$$
此处取 $\gamma\|N\|_{\rm HS}^2<.012608,\ \gamma\|Q^{-1/2}R\|^2<.006391$。$B_*$ 非负，例如 $\gamma(F\cdot Y+Y\cdot CY+\|J^{-1/2}CY\|^2)\ge\gamma[Y^\top(D-J/4)Y]$。以下仅 $\gamma\langle R_1,Y+J^{-1}CY\rangle$ 按符号求和，矩阵二次残差 $\delta(N^2)$ 按 Wick 阶分别估价。

## 3　高斯核的独立收缩

输入 [coefficients.json.gz](../triangle2/coefficients.json.gz) 列号从 0 起为 $2,3,4,6$。一行给轨道和系数区间 $c_M$，轨道大小 o，动量多重集 M 总和为零。下标出现次数记 $\nu_i$。以下实向量平方范数使用等价复 Fourier 的 Hermitian 内积。梯度删除有标签的一条 i 腿，向量输出动量 $-i$。余下 $m=|M|-1$ 条 Wick 腿组成 $L'$。其对第 m 阶梯度在壳 $k_i$ 的平方二范贡献为
$$
 \frac{|c_M|^2\prod_j\nu_j!}{o\prod_{j\in M} q_j}\,q_i .
$$
对每条有标签的腿都加一次。同一被删方向上，余下动量的多重集唯一恢复原单项；不同者高斯正交。除以 $D_i^2$ 后得到 Y 的各壳平方二范；再分别乘 $D_i,q_i,J_i$ 得 $\gamma(F\cdot Y)$、白化与加权平方范数。以 $Y_m$ 记各阶，取
$$
 Y_4^{\rm bound}=\sum_{m=0}^4 b_m^{1/4}\|\|Y_m\|\|_2,\qquad b=(1,3,15,93,639).
$$
这里左边是上一节的四范上端。$b_m$ 是一维标准化 Hermite 多项式的四矩。每个坐标的四矩按 Wick 乘法公式及张量收缩 Cauchy 至多为此倍数的二矩平方，再对不同坐标的平方作二范三角。程序用整数乘法核验一维计数。

### C 的两种作用

乘 $KZ$ 只含非零高斯腿。未收缩时添加 b 腿，输出 $b-i$。收缩时删除 $L'$ 中一条 b 腿，输出 $-i-b$，另乘 $1/q_b$。两项输出不在球内时舍去。它们分别将 Wick 阶增加或减少一。

* 升阶项的 $J^{-1/2}$ 加权平方二范至多由各壳 $\gamma\|Y_{m,k}\|^2$ 乘以下因子再求和。
$$
 (m+1)\max_{i:k_i=k}
 \sum_{b:\,b-i\text{ 在球内}}\frac{k_b^2}{2500 q_b J_{b-i}} .
$$
这是将原高斯核白化后，把新增指标放在固定位置，取全对称投影收缩，阶乘比为 $m+1$。固定新增指标和输出可唯一确定原输出。最大值遍历壳内所有动量，包括不等价的 $(3,0,0)$ 与 $(2,2,1)$。
* 降阶项的标记输出为 $-i-b$，余下多重集为 $T=L'\setminus\{b\}$，贡献 $c_M k_b/(50q_bD_i)$。按标记输出及 T 的共同带符号轴置换轨道合并有符号区间，再乘平方权 $\prod_j \nu_j(T)!/(o' J_{i+b}\prod_{t\in T}q_t)$，$o'$ 为新标记轨道大小。这给降阶项的加权平方二范上端。

在每个结果阶 m，以上两种二范上端相加，记为 $d_m$。平方和上包 $\gamma\|J^{-1/2}CY\|^2$。因 C 是随机实对称乘法，$\gamma(Y\cdot CY)$ 的升阶与降阶总和相等。只付两倍降阶项对 $J^{1/2}Y_{m-1}$ 的 Cauchy 价格。

### 有符号中心

以 $X_j=1+.4k_j$ 表示这里的矩阵权，非场坐标。令 $A_j$ 是零和元组中第 j 条腿作为反号输出时 [03R.13](../../goal03r13/THEORY.md) 的 Wick 漂移系数。对 n 阶项，$A_j=e_1$、$.01(\sum k_i-2k_j)-.824/2$、$-1/6$ 分别对应 $n=1,2,3$。[03R.16 的 $R_1$ 核](../../goal03r16/coarse.md)等于
$$
 r_j=X_j\,\frac{\sum q_i A_i}{\sum q_i X_i+(\sum q_i)^2-\sum q_i^2}.
$$
与同输出 n 条未白化 Wick 腿 L 的高斯内积为 $r_j n!/\prod_{i\in L}q_i$，因为核对输入全对称。常数阶在零模取 $e_0$，四阶以上为零。对 Y、升阶项、降阶项分别使用该公式。各有标签删除项分别乘
$$
 c_M/D_i,\qquad c_M k_b/(50D_iJ_{b-i}),\qquad c_M k_b/(50q_bD_iJ_{i+b}).
$$
所有标量收缩在原轨道上相同，故已用轨道和系数时不再除 o。直接用区间端点与有理数求和。

对剩余 $\delta(N^2)$ 的 $Q^{-1/2}$ 各阶二范上端，按[已有 Wick 记录](../../goal03r16/validation.txt)向外取
$a_m=(0,.002515,.005493,.010620,.010218,.005915)$。
中心误差至多
$$
 \tfrac12\sum_{m=0}^5 a_m
   \left[\|\|Q^{1/2}Y_m\|\|_2+\sqrt\rho\,d_m\right].
$$
这里 $Y_5=0$。没有遗漏比较漂移中的矩阵二次项。

## 4　复算

在仓库根目录运行 python -B -X utf8 goal03_dynamic/mixed/check.py。结果见 [checked.json](checked.json)，系数输入含 SHA-256，平方根通过整数比较向上取整至 $10^{-32}$。高斯中心约 $-0.019198\,10^{-6}$，主要半径小于 $1.986753\,10^{-6}$，矩阵二次修正小于 $.172414\,10^{-6}$。本步骤没有添加抽样事件、时间截断或初态替换。只使用共同生成元的二阶恒等式和原六阶位移界。静态高阶迁移及真实传播误差须另外控制。
