# 利用三次力提高混合指数

沿用[基本估计](PROOF.md)的模型和记号。计入三次力的确定性阻尼可得更强的长间隙界

$$
 I_\mu(X_0;X_t)\le {2.063941218695\over e^{2.25t}-1},
 \qquad
 \max\{D(\pi P_t\Vert\mu),D(\mu\Vert\pi P_t)\}
 \le {4.530957236518\over e^{2.25t}-1}.
$$

对独立 $\mu\times\mu$ 初值直接平均条件 KL，同分母的分子为 $4.132096852000$。这些上端和基本估计可逐个取小。它们只针对连续扩散，且不检验时间反演。

## 一　正的切向阻尼

记 $R=\|X\|^2$，$\Pi_\perp$ 保留 $S$，$B=\|Xu\|$。新增空间估计为
$$
 \|K^{-1/2}\Pi_\perp X^2\|\le L R,\quad L=1.315 .
$$
证明同[基本估计第一节](PROOF.md)的第三个卷积界。现在 $i,j$ 均可取零，$i+j\in S$，$a_i=|X_i|,\ c_{ij}=1/\sqrt{k_{i+j}}$。反射 $r=i+2j$ 在球内时 $c_{r,-j}=c_{ij}$。当 $j=0$ 配对固定点时 $d_{i0}=1$。程序在十个轨道上核对平方系数不超过 $L^2$。由
$\langle X^2,u\rangle=R u_0+\langle X^2,z\rangle$，得
$$
 |u_0|\le B/\sqrt R+L\sqrt T,\qquad
 1\le(B/\sqrt R+L\sqrt T)^2+T/9,\qquad R>0 .
$$

设 $R\ge l>0,\ N\le n\le21,\ A\le390$。给出 $0\le d\le.15$ 使 $\Gamma\le-1-d$。

* 当 $T\le1$，$\sqrt T/|u_0|\le\sqrt{9/8}$。基本估计的空间分部法给
$$
 -1-\Gamma\ \ge\ B^2/2-.404B\sqrt T+(1-.168\sqrt n)T.
$$
只需下式半正定，程序用 $1/\sqrt l$ 的上端扩大非对角绝对值，并验两主子式。
$$
 \begin{pmatrix}
 .5-d/l & -.202-dL/\sqrt l\\
 -.202-dL/\sqrt l & 1-.168\sqrt n-d(L^2+1/9)
 \end{pmatrix}\succeq0 .
$$
* 当 $1\le T\le4.5$，基本估计给 $-1-\Gamma\ge(1-.1152-.1928\sqrt n)T$。只取 $d\le1-.1152-.1928\sqrt n$。
* 当 $T\ge4.5$，由 $T\le81(1-|u_0|^2)$ 和 $\|\nabla\Pi u^2\|\le2|u_0|\sqrt T+1.529T$，
$$
 -1-\Gamma\ge4.5\left[1-.02\sqrt{390}\left(1.529+2\sqrt{1/4.5-1/81}\right)\right]\ge.15 .
$$

程序在千分格取满足以上各式的 $d$。$l=0$ 时取 $d=0$，由基本估计保证。超过 $N,A$ 范围时用 $\Gamma\le-1+\phi(A)$。

## 二　压低弱场区的权重漂移

令
$$
 W=1+V_1+V_2+V_3,\qquad
 V_1=e^{.55N-13.5},\quad V_2=e^{.275N+.065A-33},\quad
 V_3=.004e^{-5R}.
$$
前两项仍用[基本估计第二节](PROOF.md)的漂移比上端。第三项由空间分部，
$$
 {\mathcal L V_3\over V_3}
 =-1230+110R+10A+\tfrac{10}{6}\int X^4-5g\langle X^2,KX\rangle
 \le -1230+965R+250R^2=:D_3(R).
$$
用到 $A\le81R,\ \|X\|_\infty^2\le123R,\ \|KX\|\le81\sqrt R$，以及 $8.1\sqrt{123}\,R^{3/2}\le45(R+R^2)$。目标为
$\mathcal LW+4(\Gamma+1.125)W\le0$。

1. 在 $R\le1$，按宽 $.01$ 分为一百格 $[l,u]$。取 $n=u$ 及 $r=4(.125-d)$。$V_1,V_2$ 直接用 $N\le1,A\le81$ 的正上端，$(D_3(u)+r)V_3$ 系数为负，用 $u$ 的指数下端。
2. 在 $R\ge1$，先界 $D_3(R)V_3$。区间 $[1,2]$ 按宽 $.01$ 用正部上端乘左端指数上端。$R\ge2$ 去掉负常数，其余两项乘指数递减，在 2 取值。合计统一上端 $\tau<.003013$。
3. 对 $R\ge1,A\le1500$，基本估计的 $N,A$ 分支核算中，若 $N\in[l,u]$，$u\le21$ 且 $A$ 格上端 $\le390$，用首节 $R\ge\max(1,l),\ N\le u$ 对应的 $d$，取 $r=4(.125-d)$。其余格取 $r=4(.125+\phi(A_{\rm hi}))$。在前两项格界之外加 $\tau+\max(0,r)\cdot.004e^{-5}$，共核准 198 个非空终格，最大深度 15。
4. 若 $A\ge1500$，必有 $R\ge1$，两正指数的漂移比均 $\le-.5 A$，$V_2\ge1$，故 $\mathcal LW\le-.25A(1+V_1+V_2)+\tau$。用 $W\le1.004(1+V_1+V_2)$ 和 $r\le4(.125+.008A)$ 即可。

由此 $e^{4.5s}W(X_s)\|J_s d_0\|^4$ 为非负局部超鞅，二矩速率可取 $\lambda=2.25$。

## 三　线段权的代价

此时 $W$ 未必凸。对任意线段点，$V_1^2,V_2$ 各自凸，$V_3\le.004$。用基本估计的指数矩得到
$$
 EV_1^2\le e^{-27}(1-2.2/9.5626)^{-61}=:a,\qquad EV_2\le e^{22.321-33}=:b.
$$
再用 $\sqrt W\le\sqrt{1.004}+V_1/2+\sqrt{V_2}$。沿用同一位移二四阶上端与 Girsanov 论证，分子取
$$
 C={2.25\over4}\left(\sqrt{1.004} M_2+\sqrt{M_4}(\sqrt a/2+\sqrt b)\right).
$$

在仓库根目录运行 `python -B -X utf8 goal03_dynamic/mix/boost.py`，会先重算基本估计及其位移价格并对照两个回执，再输出本节结果供与 [boost.json](boost.json) 核对。没有离散轨迹、抽样置信度或稳态启动替换。
