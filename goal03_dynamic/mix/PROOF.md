# 连续主动稳态两时互信息上界

在原三维有限盒、123 实模、$g=.02$、物理时间 $t>0$ 下，记主动核为 $P_t$，主动稳态为 $\mu$，被动 Gibbs 为 $\pi$。有

$$
 I_\mu(X_0;X_t)\le {1.827640810104\over e^{1.998t}-1},
 \qquad
 \max\{D(\pi P_t\Vert\mu),D(\mu\Vert\pi P_t)\}
 \le {4.011989793472\over e^{1.998t}-1}.
$$

若从连续稳态取 $n$ 段不重叠记录，段间空隙至少为 $t$，则联合记录相对各段独立乘积的 KL 至多为首式乘 $n-1$。由 KL 链式法则、Markov 性与数据处理，每段与此前所有段的互信息不超过上个末态与本段初态的互信息。各段独立读出噪声不增加代价。这里的指数只是本盒解析混合下界，不是临界标度，也不替代任何相机方向 KL 下界或离散启动误差。

## 1　切向量的空间估计

固定归一空间积分，$K=-\Delta$ 在球 $S=\{i\in\mathbb Z^3:0<|i|\le3\}$ 上的谱为 $k_i=9|i|^2$，$\Pi$ 含零模，$\Pi_\perp$ 仅保留 $S$。写
$m=X_0$（本节为零 Fourier 模），$N=\|X-m\|^2$，$A=\langle X,KX\rangle$。沿同一布朗运动的流 $\Phi_s$ 记初值导数 $J_s$，取非零 $d$，
$u=J_s d/\|J_s d\|$，$z=u-u_0$，$T=\|\nabla z\|^2$。由原漂移和 [090](../../research090/proof.md) 的变分方程，

$$
 \Gamma={d\over ds}\log\|J_s d\|
 =-1-T-\tfrac12\|Xu\|^2+g\langle\nabla X,\nabla\Pi u^2\rangle .
$$

[drift.py](drift.py) 核对以下三个界。

$$
 \|\nabla\Pi u^2\|^2\le80T,\quad
 \|\nabla\Pi z^2\|\le1.529T,\quad
 \|\Pi_\perp|\nabla z|^2\|\le3.82T .
$$

第一式逐输出用 $k_i+k_j$ 加权 Cauchy，系数为 $\max_k\sum_{i+j=k}2k_k/(k_i+k_j)$，含零输入。第二式如[重复腿估计](../t228/PROOF.md)用 $k_i k_j$，在 $i-j\notin S$ 时加倍，由未使用的 $(i,-j)$ 的等模长项支付。

第三式另证。给定对偶向量 $p$，令 $a_i=\sqrt{k_i}|z_i|$，
$c_{ij}=9|i\cdot j|/\sqrt{k_i k_j}$，$i,j,i+j\in S$。所需上界对应
$\sum_i a_i\sum_j c_{ij}a_j|p_{i+j}|$。取正向量 $v$ 在球外延拓为零，对 $r=i+2j$ 记
$$
 d_{ij}={2 c_{ij}v_i\over c_{ij}v_i+c_{r,-j}v_r},
$$
第二项在 $r\notin S$ 时为零，零系数项略去。按固定 $k=i+j$ 将 $j,-j$ 配对，即 $(i,j)\leftrightarrow(r,-j)$，有两项的 $d$ 和至多 2，即使只有一项在球内也成立。由 $a_j=a_{-j}$，
$\sum_{ij}d_{ij}a_j^2|p_{i+j}|^2\le T\|p\|^2$。先对 $i$、再对 $j$ 作 Cauchy，所得平方系数为

$$
 \max_i\sum_j {c_{ij}^2\over d_{ij}}
 =\max_i{1\over 2v_i}\sum_j
  (c_{ij}^2 v_i+c_{ij}c_{r,-j}v_r) \le 3.82^2 .
$$

程序在九个有符号轴置换轨道上构造正整数向量，最终只验上式，所有根均向上舍入。无需证明搜索收敛。

一般情况下可丢去 $\|Xu\|^2$，由前两式单独对 $\sqrt T$ 配方得

$$
 \Gamma\le-1+\phi(A),\qquad
 \phi(A)=\min\{.008 A,\ .0004A/(1-.03058\sqrt A)\},
$$

第二项只在分母正时可用。现在加强到

$$
 N\le21,\quad A\le408\quad\Longrightarrow\quad\Gamma\le-1 .
$$

当 $T\ge4.5$，用 $.02\sqrt A(1.529+2/\sqrt T)\le1$ 即可。当 $T\le4.5$，有 $|u_0|^2\ge1-T/9\ge1/2$，$\sqrt T/|u_0|\le3$。记 $B=\|Xu\|$，由零模乘积得
$|m u_0|\le B+\sqrt{NT}/3$。空间分部给
$$
 g\langle\nabla X,\nabla\Pi u^2\rangle
 =2g\langle Xu,Ku\rangle-2g\langle X,|\nabla z|^2\rangle .
$$
由 $\|Ku\|\le9\sqrt T$、第三式和零模界，右端至多为
$.04(12 B\sqrt T+4.82\sqrt N\,T)$。减 $B^2/2$ 并配方后至多为
$(.0008\cdot 12^2+.04\cdot4.82\sqrt{21})T<T$（$T=0$ 时取等号）。

## 2　双指数权与混合速率

令 $V=\exp[(aN+bA)/2-k]$，取
$(a,b,k)=(1.8,0,23),(.55,.13,35)$ 组成 $W=1+V_1+V_2$。使用[连续生成元估计](../../out/flow.md)及 [134](../../research134/proof.md) 的常数 162，$K$ 项中耗散损失为 $.02^2\cdot162/2=.0324$。于是

$$
 {\mathcal L V\over V}\le
 C-LN-DA-E\|KX\|^2,\qquad
 (C,L,D,E)=(122a+6372b,\ a-a^2,\ b+.9514a-2ab,\ .9676b-b^2).
$$

这里 $D>0,E\ge0$。程序证明 $\mathcal LW+4(\Gamma+.999)W\le0$。若 $A\ge1500$，由 $9N\le A$ 和 $\|KX\|^2\ge9A$，两个漂移比各不超过 $-.5 A$，且 $V_2\ge1$，故 $\mathcal LW\le-.25 A W$ 即足够。

对剩余区域覆盖 $N\in[0,170],\,A\in[0,1500]$，与 $9N\le A\le81N$ 相交并递归二分。每格 $N\in[l,u],A\in[s,t]$ 取
$r=4(\phi(t)-.001)$，整格在上述加强区域则取 $r=-.004$。用 $\|KX\|^2\ge\max(9s,s^2/u)$（$u=0$ 取零）得各项漂移比上端 $D_i^*$。只需验证
$r+\sum_i (r+D_i^*)V_i\le0$，按符号取 $V_i$ 格上端或下端。共 76 个非空终格，最大深度 13。指数用 $(1+x/n)^n\le e^x\le(1-x/n)^{-n}$，$n=2^{24}$，逐次平方做定点外舍入。

由 Itô，$e^{3.996s}W(X_s)\|J_s d\|^4$ 为非负局部超鞅。故对任意确定初值 $x$ 和方向 $d$，

$$
 E\|J_s(x)d\|^2\le e^{-1.998s}\sqrt{W(x)}\|d\|^2 .
$$

两种边缘 $\pi,\mu$ 均满足
$$
 E(W-1)\le e^{-23}(1-1.8/9.5626)^{-61}+e^{22.321-35}
 <.000037466107=\eta .
$$
首项来自 [N 的指数矩](../../out/flow.md)，次项由 $.55/9+.13\le.2$ 及 [154](../../research154/cert.py) 的 $B=.2$ 曲线。被动情形可用相同估计，因为 $g=0$ 也满足所有绝对值上端。中心 $c=.824e_0$ 当然亦满足。

## 3　固定端点的 KL 与初值平均

取 $\lambda=1.998$，对任意固定 $x,y$，令 $d=y-x$，
$\theta(s)=(e^{\lambda s}-1)/(e^{\lambda t}-1)$。如 [091](../../research091/proof.md)，
$Y_s=\Phi_s(x+\theta(s)d)$ 从 $x$ 出发，在物理布朗运动下多出适应漂移 $u_s=\theta'(s)J_s(x+\theta(s)d)d$，终点为 $\Phi_t(y)$。停止于控制能量阈值后按无控制方程续接，Girsanov 给受控路径相对无控制路径的熵至多为原测度下停止能量的 $1/4$（噪声 $\sqrt2$）。投影到终点再令阈值趋于无穷，有限期望能量及熵下半连续给出

$$
 D(P_t(y)\Vert P_t(x))
 \le \tfrac14\int_0^t(\theta')^2 e^{-\lambda s}
 \sqrt{W(x+\theta d)}\,\|d\|^2\,ds .
$$

可对独立于布朗运动的初始耦合平均。$W$ 凸，故线段点仍有 $E(W-1)\le\eta$。由 $\sqrt W\le1+\sqrt{W-1}$、Cauchy 和时间积分，若 $M_j\ge E\|d\|^j$，则平均 KL 上端为
$$
 {C\over e^{\lambda t}-1},\qquad C={\lambda\over4}(M_2+\sqrt{\eta M_4}) .
$$

对 $x,y$ 独立同分布 $\mu$，先固定 $y$ 再对 $x$ 用 KL 凸性，因 $\mu P_t=\mu$，该式直接上界 $I_\mu(X_0;X_t)$。更好地，固定 $x=c$，利用
$\int D(P_t(y)\Vert P_t(c))\,d\mu(y)=I_\mu(X_0;X_t)+D(\mu\Vert P_t(c))$。
取 $\pi\times\mu$ 时作联合凸性即得两向启动 KL。旧 090 无需本节新权重也可按同样的固定端点推理，用 $\lambda=1.4,\ C=(1.4/4)\sqrt{(1+16/148)M_4}$。

## 4　位移矩与复算

沿用 [Stein 同耦合](../stein_diss/PROOF.md) 的 [block.json](../stein_diss/block.json)。写 $X=c+G+U$，$G$ 为中心高斯，协方差 $Q^{-1}=(K+2.974I)^{-1}$。取 $w_2,w_4$ 为 $\|U\|$ 的二、四范上端，$J$ 为 $E\langle U,(I+K)U\rangle$ 的上端。记 $\sigma=\mathrm{tr}\,Q^{-1},\ F^4=\sigma^2+2\mathrm{tr}\,Q^{-2}$。由加权 Cauchy 和 Minkowski，

$$
 E\|X-c\|^2\le m_2=\sigma+w_2^2+2\sqrt{J\,\mathrm{tr}\,(Q^{-1}(I+K)^{-1})},\qquad
 E\|X-c\|^4\le(F+w_4)^4.
$$

独立双稳态取 $M_2=2m_2,\ M_4=(\sqrt2 F+2w_4)^4$，使用两份独立耦合。对与 Gibbs 的差，记 $b=.824$，主动原点矩用
$r_2=m_2+b^2+2bw_2$ 与
$r_4=([(\sigma+b^2)^2+2\mathrm{tr}\,Q^{-2}+4b^2/2.974]^{1/4}+w_4)^4$。
[091](../../research091/proof.md) 的被动偶性、协方差不超过 $I$ 和二、四矩上端 $3.37,34$ 给
$M_2=r_2+3.37,\ M_4=r_4+34+(2\cdot3.37+4)r_2$。

| 初始选择 | 新 $C$，$\lambda=1.998$ | 旧权 $C$，$\lambda=1.4$ |
|---|---:|---:|
| 中心与稳态 | 1.827640810104 | 1.671636682994 |
| 独立双稳态 | 3.658655527098 | 3.749845332579 |
| Gibbs 与稳态 | 4.011989793472 | 3.915947995566 |

在仓库根目录运行以下命令。第一条核验空间和漂移，第二条重做第一条并对照 [drift.json](drift.json)，输出与 [cost.json](cost.json) 对照。上游曲线可另跑 `python -B research154/cert.py`。无新增样本或确认集输入。

```powershell
python -B -X utf8 goal03_dynamic/mix/drift.py
python -B -X utf8 goal03_dynamic/mix/cost.py
```
