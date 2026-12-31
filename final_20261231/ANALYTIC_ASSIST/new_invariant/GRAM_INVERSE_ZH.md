# 热频带双向量矩阵的任意固定阶逆矩

沿用[热频带下界](THERMAL_GRAM_ZH.md)。令
$$
 s_*(\psi)=\inf_{\alpha^2+\gamma^2=1}\|S(\alpha\psi^2+\gamma\psi)\| ,
$$
即双列矩阵 $(S\psi^2,S\psi)$ 的最小奇异值。原稳态满足，对每个固定 $p>0$，存在 $R_p,C_p$，使
$$
 \boxed{\qquad
 \sup_{R\ge R_p,\ 0\le\beta\le.234} E\,s_*^{-p}\le C_p .
 \qquad}                                                              \tag{1}
$$
单独用指数小例外概率不够，因为极少数轨道上 $s_*$ 还可能非常小。下面证明所需的小球估计。所有阶数均先固定再取充分大盒。

## 1. 给定其余坐标时的平均密度上界

固定 $m$ 个不同的实正交规范 Fourier 坐标，记其值为 $x=(x_1,\dots,x_m)$，其余为 $y$，全稳态密度为 $\rho(x,y)$。有
$$
 \int\sup_x\rho(x,y)\,dy\le C_m V^{m/2}.                               \tag{2}
$$
这里 $dy$ 为未选状态坐标的 Lebesgue 测度。为证此式，在 $[0,1]$ 上使用原全驱动 $\mathcal W$ 的适应分部。对第 $i$ 个单位方向 $e_i$，取状态变分 $d_i(t)=t e_i$，驱动控制
$$
 p_i(t)=(e_i-t\,Db(X_t)e_i)/\sqrt{2D},\qquad
 M_i=\int_0^1 p_i(t)\cdot d\mathcal W_t .
$$
$b$ 为原全漂移。沿此控制的导数记为 $\delta_i$，有 $\delta_i X_t=t e_i$，$E\delta_i U=E[U M_i]$。这与[低得分分部](LOW_SCORE_ZH.md)式 (4) 相同，此处已将 $\sqrt{2D}$ 缩放移入控制。对乘有适应随机积分的测试也成立。具体地，固定盒各阶流微分有有限矩，一阶由单边变分界，更高阶依次用变分方程、低阶导数和状态多项式矩。由简单适应和逼近，求导规则为
$$
 \delta_i\int v_t\cdot d\mathcal W_t
   =\int \delta_i v_t\cdot d\mathcal W_t+\int v_t\cdot p_i(t)dt .
$$
先对确定方向作微分再与随机方向收缩，这一步不对 $p_i$ 本身微分。后续若再次微分已有的 $p_i$，则按其显式公式求导。所有应用只含有限次多项式及上述积分，用固定盒任意有限阶矩可先截断再作乘积逼近。

对光滑紧支 $F$ 使用 $E[H\,\delta_i F]=E[F(H M_i-\delta_i H)]$，每次从 $F(X_1)$ 上移去一个坐标导数。所得
$$
 E[(\partial_{x_1}\cdots\partial_{x_m} F)(X_1)]
           = E[F(X_1) H_m],\qquad E|H_m|\le C_m V^{m/2}.
$$
为看最后的量级，每个 $p_i$ 及其任何固定阶 $\delta$ 导数的状态二范数在任意固定概率矩中至多 $C_m\sqrt V$。因为各 $e_i,\nabla e_i$ 一致有界，$Db\,e_i$ 用 $\|X\|_4^2,\|\nabla X\|$ 及常数控制。更高导数只将部分场因子换成 $te_j$。这些矩见 [R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af)。每步增加至多一个这样的因子，随机积分用鞅矩界，普通积分用 Hölder。故混合导数 $\partial_{x_1}\cdots\partial_{x_m}\rho$ 的一范数至多 $C_m V^{m/2}$。其余子集的混合导数同理。沿 $x$ 各坐标从负无穷积分即得 (2)，亦可先乘逐坐标紧支截断，由所有子集的一范数界去截断。

## 2. 选择平方输出使二次部分逐坐标分离

固定 $m$ 后，在物理半径 $.30$ 的球面选 $m$ 个不同、两两不反向的向量，分别圆整到最近格点 $p_i\in R^{-1}\mathbb Z^3$。则 $k_i=2p_i$ 都在 $S$ 内，且
$$
 \pm p_j\pm p_l=\pm 2p_i
$$
只能在 $j=l=i$ 时成立。圆整前这是欧氏球的严格凸性，因只有有限组非等式，充分大盒下仍保持。取 $x_i$ 为 $\psi$ 沿 $\sqrt2\cos(p_i\cdot u)$ 的实坐标，$u$ 为物理空间变量。给定其余坐标，对任意实常数 $b_0$，$\psi^2+b_0\psi$ 沿 $\sqrt2\cos(k_i\cdot u)$ 的系数为
$$
 F_i(x)=x_i^2/\sqrt2+\sum_j a_{ij}x_j+c_i .
$$
系数 $a_{ij},c_i$ 可以依赖 $y,b_0$。下面的体积界与这些量无关。对 $r>0$，
$$
 \operatorname{Leb}\{x: |F_i(x)|\le r,\ 1\le i\le m\}\le C_m r^{m/2}.   \tag{3}
$$
证明时先限制 $|x_j|\le B$。用 $e^{m/2}\exp[-\sum_i F_i(x)^2/(2r^2)]$ 上包指示函数，作 Gaussian Fourier 反演。频率 $\xi_i$ 对应 $F_i$，故 $x$ 积分逐坐标分离，每个一维振荡积分满足
$$
 \left|\int_{-B}^B e^{i(\xi_j x_j^2/\sqrt2+\eta_j x_j)}dx_j\right|
      \le C|\xi_j|^{-1/2}.
$$
只需配方、缩放，余下的 Fresnel 积分在任意区间一致有界，可在 $|x|\ge1$ 分部一次。于是体积至多为
$$
 C_m r^m\int e^{-r^2|\xi|^2/2}\prod_j|\xi_j|^{-1/2}d\xi
   =C_m' r^{m/2}.
$$
令 $B\to\infty$ 得 (3)。结合 (2)，
$$
 \Pr\{\|S(\psi^2+b_0\psi)\|\le r\}\le C_m V^{m/2}r^{m/2},
 \qquad
 \Pr\{\|S\psi\|\le r\}\le C_m V^{m/2}r^m .                            \tag{4}
$$
第二式直接取 $k_i$ 的余弦坐标应用 (2)。

## 3. 随状态选择的系数和极小尾部

取小 $u>0$。除去至多 $C_N u^N$ 的事件，可设 $\|\psi\|+\|\psi^2\|\le u^{-1/8}$，其中 $N$ 任意固定，由四次势的各阶矩得出。若 $s_*\le u$ 且极小方向 $|\alpha|<u^{1/2}$，则 $\|S\psi\|\le4u^{3/8}$。否则 $|b_0|=|\gamma/\alpha|\le u^{-1/2}$ 且 $\|S(\psi^2+b_0\psi)\|\le u^{1/2}$。用间距 $u^{5/8}$ 的网替代 $b_0$，误差至多 $u^{1/2}$。由 (4)，
$$
 \Pr\{s_*\le u\}\le C_N u^N+
   C_m V^{m/2}\big(u^{3m/8}+u^{m/4-9/8}\big).
$$
可取 $N,m$ 充分大使右边为 $C V^{m/2}u^{3p}$ 的量级。在 $0<u<\sqrt{c_0}$ 还同时有[热频带下界](THERMAL_GRAM_ZH.md)给的 $e^{-c_1 V}$。取两界的几何平均，$V^{m/4}e^{-c_1 V/2}$ 一致有界，剩余 $u^{3p/2}$ 足以积分 $p$ 阶负矩，证毕。
