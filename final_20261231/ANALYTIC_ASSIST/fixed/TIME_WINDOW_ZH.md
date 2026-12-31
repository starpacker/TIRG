# 固定负质量的真实全向量演化｜按初态选择一段有效时刻

接续 [全向量单时刻估计](../response/FULL_TANGENT_ZH.md)。原三维 M1，$R\ge60$，$V=R^3$，$\beta=-\tau\in[0,.234]$，尖球投影与固定驱动不变。令 $\ell=1+\log V$。对 $\mathcal A=L+(Db)^T$ 的真实向量半群 $S_t$，令 $M(u)=E_\mu\langle u,Gu\rangle$，$G=I-.065K$ 与该文相同。则存在与盒长、质量无关的 $c>0$，使

$$
 M(S_1 f)^{1/2}
 \le e^\beta(1-c R^{-6/11}\ell^{-4/11})M(f)^{1/2}.
 \tag{1}
$$

只要 $\beta$ 固定，右端最终仍大于 1。该式改进了整个扫描区在单位时间上的正修正，未给出固定负质量的统一净收缩。与单点二次型下界不同，(1) 控制的是实际演化一整段时间后的范数。$S_t\partial q=\partial P_t q$，任意有限时间的全向量均允许，无需预设方向或解耦切向。

## 1. 预热后的条件积分

从任意完整初态 x 出发，记 $E_x$。沿用上文第 1 节和 [主线 R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af)。在 $[2/3,2]$ 上，$E_x[(1+\int X^4)^p+\|b\|^{2p}]\le C_p$，此处空间积分归一化，$p$ 固定。只需 $p=2$。

本节要用

$$
 \int_{2/3}^{2} E_x\|X_s b_s\|^2ds\le C\ell^2 . \tag{2}
$$

[漂移增量证明](../drift/REPORT_ZH.md)第 2 节使用的生成元上界是逐状态的。具体地，$H_r=(I-rK)^{-1}$，$Y_r=1+\langle b,H_r b\rangle$，$0<r\le1/8$，则

$$
 LY_r\le C r^{-1}Y_r+C(1+\textstyle\int X^4)-c\|X H_r b\|^2 .
$$

初端期望一致有界，末端非负，积分给出 $\int E_x\|X H_r b\|^2\le C/r$，不要求条件轨迹稳态。对 $r=0$ 用同文的 $m=\lceil2+\log V\rceil$ 个 Chebyshev 根 $r_i$ 及插值权 $w_i$。由 $r_i\ge c i^2/m^2$、$|w_i|\le C/i$，在时间、概率和空间的联合二范数取和至多 $C\sum_i m/i^2\le C\ell$。算子余项至多 $C(1+\log m)8^{-m}$，乘 $\|X\|_\infty\le\sqrt{N}\|X\|$ 和 $\|b\|$ 后由上述矩界一致可控。此即 (2)。

## 2. 时间平均的条件四阶增量

对 $t\in[1,2]$、$0\le v\le10^{-7}$，从 $s=t-v$ 开始写 $Z_r=X_r-\sqrt{2D}(W_r-W_s)$，$s\le r\le t$。有限变差项满足 $\dot Z_r=b_r$。以 $J(z)=z|z|$ 逐点作用，

$$
 \|Z_t-X_s\|_4^4\le4\|J(Z_t)-J(X_s)\|^2
 \le16v\int_s^t\|Z_r b_r\|^2dr .
$$

记 $M_{s,r}=\sqrt{2D}(W_r-W_s)$。带限网格与高斯尾给 $E\|M_{s,r}\|_\infty^4\le C v^2\ell^2$，而每点方差至多 $2vN/V$，故 $E\|M_{s,t}\|_4^4\le C v^2$。由 Cauchy，$E_x\|M_{s,r}b_r\|^2\le C v\ell$，不要求 $b_r$ 独立。对 t 积分，每个 r 最多重复长度 v，代入 (2) 即得

$$
 \int_1^2 E_x\|X_t-X_{t-v}\|_4^4dt\le C v^2\ell^2 .
 \tag{3}
$$

该式逐初态一致，但没有对每一个末时刻断言同样的条件矩界。

## 3. 坏集的时空体积

沿用 [热噪声重叠](../response/TRUE_ADAPTIVE_ZH.md) 中的 $a_y$、双归一光滑核 $K_y=a_y^2$ 和阈值 $d=10^{-3}$。取单一长度 $0<h\le10^{-7}$，$L_h=h^{-1/10}$。对末时刻 $t\in[1,2]$ 定义 $\bar z(r)=E_x X_t(r)$，$n=N/V$，
$$
 J_h(t,y)=\int_0^h\int K_y(r) E_x|X_t(r)-X_{t-v}(r)|^2 dr\,dv .
$$

由 (3)、时间 Cauchy 和双归一，

$$
 \int_1^2\int J_h(t,y)^2dy\,dt\le
 h\int_0^h C v^2\ell^2\,dv\le C h^4\ell^2.
$$


全段条件 Poincaré 系数 $C_t=(8/3)(e^{.468t}-1)/.468<10$，点值有一致条件中心四矩。于是最后 h 内的局域势满足

$$
 Q_h(t,y)=\int_{t-h}^t E_x\|X_s a_y\|^2ds
 \le 2h\int K_y(r)\bar z(r)^2dr+2hn C_t+2J_h(t,y).
$$

其中 $2hn C_t<d/4$。将 $2J_h>d/4$ 或 $2h\int_{|r-y|>L_h}K_y(r)\bar z(r)^2dr>d/4$ 的位置并入 $B_{x,t}$。用核的 30 阶尾估计，第二项的坏区体积至多 $Ch L_h^{-30}=C h^4$，因为 $\|\bar z\|^2\le C$。所以

$$
 \int_1^2 |B_{x,t}|dt\le C h^4\ell^2,\quad
 |\{t\in[1,2]:|B_{x,t}|\le 2C h^4\ell^2\}|\ge1/2 .
 \tag{4}
$$

后一个集合记作 $\mathcal T_x$。它允许依赖初态 x，不能直接用稳态平均将它改成公共的确定时刻。

## 4. 从好时刻到整段耗散

取随时间的向量 $U_t=u(t,X_t)$，$m_t=E_x U_t$，$\mathcal E_{x,t}=E_x[\|X_t U_t\|^2+D\|\partial U_t\|_{\rm HS}^2+\|\nabla U_t\|^2]$。取 $t\in\mathcal T_x$。在好区用单时刻定理第 3 节的同一估计，$Q_h\le d$ 时用最后 h 的热噪声有号重叠与全段条件方差，$Q_h>d$ 时局部 $\bar z^2$ 加权质量至少 $d/(8h)$，用空间梯度支付附近偏差。得

$$
 h\|m_t\|^2\le C\mathcal E_{x,t}
       +C h |B_{x,t}|^{2/3}(\|m_t\|^2+R^2\|\nabla m_t\|^2).
$$

取 $h=h_*R^{-6/11}\ell^{-4/11}$，$h_*>0$ 固定足够小，$h_*\le10^{-7}$。于是 $h |B_{x,t}|^{2/3}R^2\le C h^{11/3}\ell^{4/3}R^2\le C$，而 $C|B_{x,t}|^{2/3}\le1/2$。吸收再加回条件方差，得 $h E_x\|U_t\|^2\le C\mathcal E_{x,t}$。

**关键是沿真实向量方程选取 $u(t,X)=S_{2-t}f(X)$。** 令 $S_s f(x)=E_x[(J_s^x)^T f(X_s)]$，$J_s^x$ 为真实流对起点的导数。则 $S_s$ 的生成元是 $\mathcal A$。先对光滑有界 f 使用 Itô，沿实际轨道
$$
 dU_t=-(Db_t)^T U_t\,dt+\sqrt{2D}\,\partial U_t\,dW_t.
$$
由实际共同度量与乘积带宽给 $9-6a^2/.065>0$，存在 $c_0>0$ 使
$$
 \frac{d}{dt}F_x(t)\ge 2 c_0 e^{2\beta t}\mathcal E_{x,t},\qquad
 F_x(t)=e^{2\beta t}E_x\|U_t\|_G^2 .
$$

经径向矩截断取极限可去局部化，固定有限维的变分方程在有限时有多项式矩控制。于是 $F_x$ 全程不减，在 $\mathcal T_x$ 上又有 $F'_x(t)\ge c h F_x(t)$。用 (4) 得 $F_x(2)\ge e^{c h/2}F_x(1)$。只有在完成这一步后才对 x 取稳态平均，此时 $X_1,X_2$ 的边缘同为真稳态。因此
$$
 M(S_1 f)\le e^{2\beta-c h/2}M(f).
$$
这推出 (1)，并由稠密性推广到 $L^2(\mu)$ 全向量。分数时间只用共同度量。指数可按半群性质迭代。所得修正相较之前 $R^{-2/3}$ 增加无界因子 $R^{4/33}/\ell^{4/11}$；对固定深负质量仍不足。不能将该时间平均估计改写成任意时刻的 Bochner 静态二次型下界。

同目录 check_time.py 检验幂次和初始常数，仅作确定性算术检查。没有物理积分、抽样或确认集访问。
