# 一个固定热频带对原场及其平方给出体积一致的双向量下界

在原尖球 M1 中，令 $q=\int X$，$\psi=X-q$。取 $S$ 为真实 Fourier 环 $.55<|k|<.65$ 的正交投影。存在 $c_0,c_1>0$ 及 $R_0$，对 $R\ge R_0$，$0\le\beta\le.234$，任意确定性初态 $x$，任意 $s\ge2$，有
$$
 \boxed{\quad
 \Pr_x\!\left\{
    \|S(\alpha\psi_s^2+\gamma\psi_s)\|^2
       \ge c_0(\alpha^2+\gamma^2)\ \text{对全部实数 }\alpha,\gamma
               \right\}\ge1-e^{-c_1 V}.
 \quad}                                                             \tag{1}
$$
这意味着即使系数可以看完整时刻的真实场，也不能在该频带上将线性与二次反馈相互消去。结论同样适用于原稳态。所有空间积分为 Haar 平均。

## 1. 单点有限平移及空间平均

由 Markov 性只需证 $s=2$。取非零、光滑、径向、非负的频率乘子 $t$，支撑严格落在上述环内，$0\le t\le1$，相应卷积为 $T$。其 $L^1$ 算子范数有体积无关上界，见[隐藏损失](HIDDEN_LOSS_ZH.md)第 1 节。取光滑、非负、径向的 $\xi(k)$，支撑在 $|k|<.9$，在 $|k|\le.8$ 上严格正。置
$$
 w_y(u)=D\sum_{k\in R^{-1}\mathbb Z^3}\xi(k)e^{ik\cdot(u-y)},
      \qquad D=V^{-1}.
$$
有 $\|w_y\|^2+\|\nabla w_y\|^2=O(D)$，$w_y,\nabla w_y$ 一致有界。$Tw_y(y)$ 和 $T(w_y^2)(y)$ 均一致离零，因对应 Riemann 和分别趋向 $\int t(k)\xi(k)dk>0$ 及 $\iint t(k+l)\xi(k)\xi(l)dkdl>0$。

以 $P$ 记 $X_2$ 的律，$P_{y,\pm}$ 为加减 $w_y$ 后的律。存在体积和初态无关的 $C$ 使
$$
 \int \big\{\operatorname{Ent}(P_{y,+}\mid P)+
             \operatorname{Ent}(P_{y,-}\mid P)\big\}\,dy\le C .         \tag{2}
$$
确实，在 $1\le r\le2$ 采用位移 $\pm(r-1)w_y$，对原漂移的差和位移时间导数用[有限平移比较](HIDDEN_LOSS_ZH.md)式 (3)。此次不要求初态空间平移不变。对 $y$ 先积分，例如
$$
 \int E_x\|X_r^2 w_y\|^2dy=\|w_0\|^2 E_x\int X_r^4 .
$$
梯度乘积同理。由 [R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af) 的正时间矩界，整个末段的四次矩和梯度二次矩均有初态一致的上界。Girsanov 代价中的 $D^{-1}$ 由局部位移的平方范数抵消。停时换测度再去停与前述有限平移证明一致。

固定任意实数 $b$，考虑
$$
 F_b(X,y)=T(X^2+bX)(y),\qquad F_*(X,y)=TX(y).
$$
$F_b(X+w_y,y)+F_b(X-w_y,y)-2F_b(X,y)=2T(w_y^2)(y)$。$F_*$ 取一次差分即得 $Tw_y(y)$。因此存在统一小数 $\delta>0$，使任一 $F$ 在三种平移中的绝对值至少有一个大于 $\delta$。由 (2)，至少一半的空间点 $y$ 具有两种相对熵均不超过 $2C$。对这些点，事件 $|F|>\delta$ 在三种律之一的概率至少 $1/3$，二点熵比较给出它在 $P$ 下的概率至少 $e^{-3(2C+\log 2)}$。记 $\varphi(r)=\min(1,|r|)$。由此对所有 $b$ 和 $*$ 同时有统一的期望下界
$$
 E_x A_b(X_2)\ge d>0,\qquad
 A_b(X)=\int\varphi(F_b(X,y))dy ,                                     \tag{3}
$$
$A_*$ 同样定义。这一步为每个给定 $b$ 估计期望，下一步再取统一事件。

## 2. 真路径的固定时间浓缩

在 $[0,2]$ 从同一确定初值出发，若全驱动的 Cameron–Martin 导数变化为 $v$，则解的终态差满足
$$
 \|X_2(\mathcal W+\textstyle\int v)-X_2(\mathcal W)\|
 \le C\sqrt D\,\|v\|_{L^2([0,2])}.
$$
应用主线 [R150](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_150_DEEP_MASS_UV_MEMORY_TRUNCATION/REPORT.md) 的共同度量单边界即可，或直接用 [R153 式 (1)](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md) 取 $s=.15$，沿两解连线平均微分后积分。后者为转置界，对原变分用逆度量。故任意关于终态的 $L$-Lipschitz 函数满足偏离其均值固定量 $\eta>0$ 的概率至多 $2\exp(-c\eta^2/(DL^2))$。这里直接用 Wiener 空间 Gaussian 浓缩，也可先取路径的有限个正交 Gaussian 坐标作条件期望，Lipschitz 界不变，再经鞅极限得到。

由正时间矩界和上述浓缩，取固定大 $M$，除去概率 $e^{-cV}$ 有 $\|X_2\|\le M$。$A_*$ 全局 Lipschitz，$A_b$ 在此球上具有至多 $C(2M+|b|)$ 的 Lipschitz 常数，因为
$$
 \|T(X^2-\widetilde X^2)\|_1
     \le C\|X-\widetilde X\|_2\|X+\widetilde X\|_2 .
$$
在全空间按原常数 Lipschitz 延拓并截到 $[0,1]$，(3) 的下界至多损失 $e^{-cV}$。于是可取固定 $d_1>0$，在任意给定有界 $b$ 区间上同时有 $A_b,A_*\ge d_1$，例外概率至多 $e^{-c'V}$，其中 $c'$ 可依赖区间。先取固定有限网再用球上 $A_b$ 关于 $b$ 的 Lipschitz 常数至多 $CM$ 即可。

## 3. 没有遗漏大幅系数

在上述事件，$\|TX\|_1\ge d_1$ 且 $\|TX^2\|_1\le CM^2$。故 $|b|\ge 2CM^2/d_1+1$ 时
$$
 \|T(X^2+bX)\|_2\ge |b|d_1-CM^2\ge |b|d_1/2 .
$$
对剩余的固定有界区间应用上一步的同时下界得 $\|T(X^2+bX)\|_2\ge d_1$。由 $\|Sf\|\ge\|Tf\|$ 及齐次性，$SX^2,SX$ 的 Gram 矩阵最小特征值一致离零。最后 $S\psi^2=SX^2-2qSX,\ S\psi=SX$，且 $|q|\le M$，故变换及其逆一致有界，得到 (1)。
