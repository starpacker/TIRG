# 同一噪声下的整张切向矩阵和全初态同步

原 M1 零场、$a=.18\sqrt3$，$R\ge60$，$0\le\beta=-\tau\le.234$。沿用 [虚平移估计](IMAGINARY_ZH.md) 与 [条件估计](SUBPOWER_ZH.md)。$V=R^3$，$D=1/V$，$\ell=1+\log V$，$G=I-.065K$，$H=G^{-1}$。$X_s^x$ 为从 $x$ 出发的真实解，$J_s^x$ 为该解对初态的 Jacobian。所有初态使用同一份 Brownian 路径。$\|\cdot\|_H$ 用于前向向量及其诱导算子范数，转置矩阵在对偶 $G$ 范数下作用。

**定理。** 存在正数 $c,C,c_0$ 与参数、体积一致。令
$$
 A=\exp(40\sqrt\ell),\qquad
 \gamma_R=c\exp(-C\sqrt\ell),\qquad \varepsilon_R=\exp(-c_0 A^3).
$$
对充分大的 $R$ 和任意给定完整初态 $x$，单个噪声事件的概率至少 $1-\varepsilon_R$，在该事件上
$$
 \boxed{\quad
 \sup_{y\ne x}\frac{\|X_1^y-X_1^x\|_H}{\|y-x\|_H}
 \le e^{\beta-\gamma_R},\qquad
 \|J_1^x\|_H\le e^{\beta-\gamma_R}.
 \quad}\tag{1}
$$
失败事件上仍有 $e^\beta$ 的路径上界。这里的参考初态 $x$ 必须在本段噪声前指定，$y$ 可在看到噪声后选取，且切向方向也可看完整段噪声后再选。结论没有声称同一事件能同时覆盖所有参考点的两两相对 Lipschitz 常数。相较只控制 $S_t f(x)=E_x[(J_t^x)^T f(X_t^x)]$，(1) 直接控制随机矩阵本身，取范数时保留了所有奇异方向的最大值。

在 $\beta<\gamma_R/2$ 时，真实随机流从一切初态出发的像集直径以至少 $\gamma_R/2-\beta$ 的速率几乎必然指数收缩。对固定深负质量，(1) 给出全矩阵增长率的严格次幂修正，但还不能证明净收缩。

## 1. 一条参考轨道的每个大块有热质量

以下只在充分大 $R$ 论证，因而 $A\ell\ll R$。空间积分仍用归一化环面。用尺度 $A$ 的确定性立方分割覆盖整个环面，立方体边长在 $[A/2,A]$ 内，块数至多 $C V/A^3$。令 $I=[2/3,1]$，参考轨道记 $X=X^x$。先证每一块 $Q$ 都有
$$
 E_x\int_I\int_Q X_s(r)^2dr\,ds\ge c_1 |Q|. \tag{2}
$$
对 $u$ 在 $Q$ 的半边长同心块内，取 [末段热噪声](../response/TRUE_ADAPTIVE_ZH.md) 的 $a_u$，核 $K_u=a_u^2$，并用 [局部测试](MOVING_ZH.md) 第 2 节的乘子，使距 $u$ 超过 $C\ell$ 的尾质量至多 $C V^{-4}$。取固定 $h=10^{-7}$。对于每个 $t\in[2/3+h,1]$，若
$$
 \int_{t-h}^t\int K_u(r)E_x X_s(r)^2 dr\,ds\le10^{-3},
$$
则 $E_x X_t(u)^2\ge h/2$，由真实热噪声方差下界得到。否则所写积分大于 $10^{-3}$。其 $Q$ 外部分用 $E_x\|X_s\|_\infty^2\le C V$ 和核尾界控制，充分大 $R$ 时小于 $10^{-3}/2$。故 $E_x X_t(u)^2$ 加上只在 $Q$ 内的该积分总有固定正下界。对 $t,u$ 积分，由核的双归一和 Fubini 即得 (2)。

用真实流的共同度量，Brownian 路径平移 $h_0$ 后，
$$
 \sup_{s\in[0,1]}\|X_s(W+h_0)-X_s(W)\|_2\le C V^{-1/2}\|\dot h_0\|_{L^2[0,1]} .
$$
这是对两解差的 $H$ 范数用 secant 不等式，外加驱动 $\sqrt{2D}\dot h_0$ 后的 Gronwall 界。因而
$$
 F_Q=\left(|Q|^{-1}\int_I\int_Q X_s^2\right)^{1/2}
$$
在 Cameron–Martin 范数下 Lipschitz 常数不超过 $C A^{-3/2}$。高斯 Poincaré 给 $\operatorname{Var}F_Q\le C A^{-3}$，与 (2) 一起给 $E F_Q\ge\sqrt{c_1/2}$。高斯浓缩故有 $\Pr(F_Q^2<c_1/8)\le e^{-c_2 A^3}$。同理，整个环面上 $\left(\int_I\|X_s\|^2ds\right)^{1/2}$ 的均值由正时间统一矩界上包，Lipschitz 常数为 $C/\sqrt V$。因此在概率至少 $1-\varepsilon_R$ 的事件上，同时有
$$
 \int_I\int_Q X_s^2\ge c_3|Q|\quad\text{对所有块 }Q,\qquad
 \int_I\|X_s\|^2ds\le C_3 . \tag{3}
$$
用了 $A^3\gg\log V$ 以及 $A^3=o(V)$。这是以下唯一的概率输入。

## 2. 在同一事件上容纳全部第二初态

令 $Y=X^y$，$Z_{\theta,s}=(1-\theta)X_s+\theta Y_s$，$\theta\in[0,1]$，并设
$$
 B_s=\int_0^1 Db(Z_{\theta,s})d\theta .
$$
给定一条路径后，差向量满足 $\dot\delta=B_s\delta$，$\delta=Y-X$。$M_\delta=\|\delta\|_H^2$。共同度量给固定场 $Z$ 下的逐点估计
$$
 -\Re\langle w,Db(Z)G w\rangle+\beta\|w\|_G^2
 \ge c_4(\|Zw\|^2+\|\nabla w\|^2), \tag{4}
$$
见 [原配方](../response/RESPONSE_ZH.md) 式 (1) 的漂移部分。此处 $9-6a^2/.065>0$。对 $w=H\delta$ 平均 (4)，用
$$
 \int_0^1 Z_{\theta,s}^2d\theta=(X_s^2+X_sY_s+Y_s^2)/3
 \ge (X_s^2+Y_s^2)/6\ge (X_s-Y_s)^2/12
$$
及 $\|(X_s-Y_s)w\|_2\ge|\langle X_s-Y_s,w\rangle|=M_\delta$，得到
$$
 M_\delta'\le 2\beta M_\delta-c_5 M_\delta^2 .
$$
故 $M_\delta(s)\le C/s$ 在 $0<s\le1$，并且 $\|\delta(s)\|_H\le e^{\beta s}\|\delta(0)\|_H$。在 (3) 的单个事件上还同时有
$$
 \int_I\|Y_s\|^2ds\le C\quad\text{对所有 }y. \tag{5}
$$
有限维可先在可数稠密初态上取公共满测集，再用上述同步差上界和解的连续依赖推广。对 $y=x$，$B_s$ 恰是实际 Jacobian 系数。

记 $P_{t,s}^B$ 为线性方程 $\dot u=B_t u$ 从 $s$ 到 $t$ 的演化矩阵。任取末向量 $v$，设
$$
 w_s=e^{\beta s}(P_{1,s}^B)^T v,\quad
 J(s)=\|w_s\|_G^2,\quad N=J(1),
 \quad E_s=\|\nabla w_s\|^2+\|X_sw_s\|^2+\|Y_sw_s\|^2,\quad
 \mathcal D=\int_I E_sds.
$$
$w'_s=\beta w_s-B_s^T w_s$，故由 (4) 有 $J'(s)\ge c_6 E_s$，尤其 $\|w_s\|_2^2\le C N$。任一确定保留方向 $b$ 上的逐路径弱式为
$$
 \langle w_s',b\rangle=\mathcal L_s(b)
 =9\langle\nabla w_s,\nabla b\rangle
 +\int_0^1\!\left[\tfrac16\int Z_{\theta,s}^2 w_s b
 +2a\int Z_{\theta,s}(\nabla w_s\cdot\nabla b+w_s\Delta b)\right]d\theta . \tag{6}
$$
右边同样定义在一般光滑测试上，但等号只用在原保留空间。这里完全没有对未知向量作条件平均，也没有对 $w$ 引入场导数。

## 3. 逐路径的局部能量变化

使用 [虚平移估计](IMAGINARY_ZH.md) 第 1–3 节的同一 $p=\lceil\sqrt\ell\rceil$、$T$、$A$、$L_0=C_0\lceil\ell\rceil A$ 和 $\chi_u$。用 $B_R$ 指至多 $C e^{C\sqrt\ell}$ 的正因子。设 $v_s=T w_s$，由实带限乘积的虚平移界，对 $z=X_s,Y_s$ 分别应用可得
$$
 \|X_s v_s\|^2+\|Y_s v_s\|^2\le B_R E_s,\qquad
 \|\nabla v_s\|^2\le E_s,\qquad
 \|v_s-w_s\|^2\le C p E_s. \tag{7}
$$
对 $g_s=\partial_r^\nu v_s$，$|\nu|\le2$，$a_0=A$ 或 $2L_0$，定义 $I_{g,s}(u)=\int\chi_u|g_s|^2$。这一次需要
$$
 \int_I\int |I'_{g,s}(u)|du\,ds
 \le B_R\frac{a_0^3}{V}\big(\mathcal D+\sqrt{N\mathcal D}\big). \tag{8}
$$

具体核对如下。未投影测试为 $b_u=T(-\partial_r)^\nu(\chi_u g_s)$。实际半导数为 $\mathcal L_s(b_u)-\mathcal L_s((I-P)b_u)$。由上篇虚平移估计式 (2)、(6) 及两层卷积，$z=1,X_s,Y_s$ 时
$$
 |z(r)|\sum_{|\gamma|\le2}|\partial_r^\gamma b_u(r)|
 \le B_R(1+d(r,u)/a_0)^{-6}
   \int V(1+d(r,q))^{-6}|z(q)w_s(q)|dq .
$$
把这一估计用于 (6) 的每一项，先对中心 $u$ 积分得到 $C a_0^3/V$。三次项和含 $Z_{\theta,s}\nabla b_u$ 的主动项由 $B_R E_s$ 支付。线性项和含 $Z_{\theta,s}w_s\Delta b_u$ 的主动项由 $B_R\sqrt{NE_s}$ 支付。这里已在 $w_s$ 中移除了裸质量，故没有单独的 $B_R N$ 项。

球外只有 $1<|k|\le1+4/a_0$，上篇的球面消零直接给
$\|(I-P)b_u\|_{H^2}\le C V^{-12}\sqrt N$。其在 (6) 的贡献至多
$$
 C V^{-12}\big(1+\sqrt V(\|X_s\|+\|Y_s\|)\big)\sqrt{N E_s}.
$$
由 (3)、(5) 和时间 Cauchy，该项可并入 (8)。特别地，事件上不需要每个位置和时刻的场上确界都一致有界。

## 4. 空间热质量强制矩阵收缩

记 $H_s(u)=I_{v,s}(u)/\int\chi_u$，此处 $a_0=A$，$D(u)=\int_I |H_s'(u)|ds$。另记
$$
 B(u)=\sup_{s\in I}\sup_{d(r,u),d(q,u)\le L_0}|v_s(r)-v_s(q)|^2 .
$$
由 (8) 和大球 Sobolev–Poincaré 加单位球嵌入，
$$
 \int [B(u)+D(u)]du\le B_R(\mathcal D+\sqrt{N\mathcal D}). \tag{9}
$$
确切地，$B(u)$ 由 $C V\sum_{1\le|\nu|\le2}\sup_{s\in I}I_{\partial^\nu v,s}(u)$ 上包，取 $a_0=2L_0$。每个上确界以时间平均加时间绝对变化积分控制。前者用 (7)，后者用 (8)，再将 $L_0^3$ 吸收进 $B_R$。$V$ 用于把局部物理体积换回空间平均。

选 $s_0\in I$ 使 $E_{s_0}\le3\mathcal D$。对所有 $s\in I$ 和 $d(r,u)\le L_0$，由上篇局部窗的核心和尾部，
$$
 |v_{s_0}(u)|^2
 \le C\left[|v_s(r)|^2+B(u)+D(u)+V^{-19}N\right].
$$
先用 $H_{s_0}(u)$ 与 $B(u)$ 控制左边，再以 $H_s(u)+D(u)$ 控制 $H_{s_0}(u)$。在 $H_s$ 里距离超过 $L_0$ 的尾部用 $\|v_s\|_\infty^2\le C V N$。现在令 $Q$ 是包含 $u$ 的分割块，所有 $r\in Q$ 都满足距离条件。按 (3) 中 $I\times Q$ 上的 $X_s(r)^2$ 正质量归一化平均，由此
$$
 |v_{s_0}(u)|^2\le
 \frac{C}{|Q|}\int_I\int_Q X_s(r)^2|v_s(r)|^2dr\,ds
 + C[B(u)+D(u)+V^{-19}N].
$$
对 $u$ 积分，块的体积恰消去分母。由 (7)、(9)，
$$
 J(0)\le J(s_0)\le C\|v_{s_0}\|^2+C p\mathcal D
 \le B_R(\mathcal D+\sqrt{N\mathcal D})+C V^{-19}N.
$$
若 $J(0)\le N/2$ 已有固定比例衰减。否则对充分大 $R$ 有 $\mathcal D\ge c e^{-C\sqrt\ell} N$。两种情况都得到
$$
 J(0)\le e^{-2\gamma_R}N
$$
因为 $N-J(0)\ge c_6\mathcal D$，并可减小 $\gamma_R$。按 $G,H$ 对偶性，此式对所有末向量成立就给 $\|P_{1,0}^B\|_H\le e^{\beta-\gamma_R}$。代入 secant 和 $y=x$ 两种情形即得 (1)。证明始终使用同一条路径事件 (3)，无须对初态 $y$ 或末向量作并合估计。

## 5. 多步结论和边界

设 $q\ge1$。在充分大 $R$，若 $q\gamma_R\le c_0 A^3/2$，则由 (1) 与失败事件上的路径上界，
$$
 \left(E\left[\sup_{y\ne x}\frac{\|X_1^y-X_1^x\|_H}{\|y-x\|_H}\right]^q\right)^{1/q}
 \le e^{\beta}(e^{-q\gamma_R}+\varepsilon_R)^{1/q}
 \le e^{\beta-\gamma_R/2}. \tag{10}
$$
左边的 $q$ 次方在期望内。最后一步用 $e^{-q\gamma_R/2}(1-e^{-q\gamma_R/2})\ge e^{-c_0 A^3/4}(1-e^{-\gamma_R/2})\ge\varepsilon_R$。在每个整数步以当前参考初态为条件，独立增量和同一参考的全部第二初态估计给 $n$ 步的对应上界 $e^{n(\beta-\gamma_R/2)}$。由同步耦合，真实转移在 $H$ 范数对应的 $q$ 阶 Wasserstein 距离下也有此因子。由 Hölder 和真实稳态，向量半群在 $L^p(\mu;G)$，$1/p+1/q=1$，也有该上界，包含 $p=\infty$，每个固定 $p>1$ 在充分大 $R$ 都适用。

同样，记每个整数步上参考轨道事件 (3) 的失败指示为 $B_j$。其条件均值至多 $\varepsilon_R$，有界鞅差的强大数律给 $\limsup_n n^{-1}\sum_{j<n}B_j\le\varepsilon_R$ 几乎必然。第一个单位时间的径向比较给从一切初态出发的像集直径至多 $C$。其后取一个固定参考初态的当前像为每步参考点，任意其他像到该参考像的距离都可按 (1) 迭代。非整数尾段只用 $e^\beta$。故对固定充分大 $R$，
$$
 \limsup_{t\to\infty}\frac1t\log\operatorname{diam}_H\{X_t^y:\ y\text{ 任意}\}
 \le \min\{0,\ \beta-(1-\varepsilon_R)\gamma_R\}
 \quad\text{几乎必然}. \tag{11}
$$
这里的 0 由任意末尾一单位时间的径向比较给出。对固定参考初态的切向矩阵也有 $\limsup t^{-1}\log\|J_t^x\|_H\le\beta-(1-\varepsilon_R)\gamma_R$，但不额外取与 0 的最小值。对固定 $\beta>0$，这些上界仍不能确定 Lyapunov 指数的符号。

所有估计只用解析不等式，没有新物理积分、模拟或确认集访问。
