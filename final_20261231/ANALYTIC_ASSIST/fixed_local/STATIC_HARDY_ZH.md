# 固定末时刻的单边 Hardy 估计与真实全向量静态下界

沿用 [R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af) 和 [全切向二次型](../response/FULL_TANGENT_ZH.md)。原 M1，尖球截断，$R\ge60$，$V=R^3$，$D=1/V$，$\ell=1+\log V$，$\beta=-\tau\in[0,.234]$，驱动 $a=.18\sqrt3$。空间积分按环面平均归一化，$K=-\Delta$，$P$ 是物理频率 1 的原投影。记

$$
 dX_t=b_t dt+\sqrt{2D}\,dW_t,\qquad
 b_t=(-9K+\beta)X_t-PX_t^3/18+aP|\nabla X_t|^2.
$$

**结论。** 在整段参数窗，常数与 $R,\beta$ 及完整初态 $x$ 无关。取 $\alpha=7/10$，$H=\ell^{-4}$。从任意 $x$ 出发，每一确定的 $T\in[1,2]$ 和 $0<h\le H$ 均满足

$$
 \begin{aligned}
 \int_0^h E_x\|X_{T-r} b_{T-r}\|^2 dr&\le C h^{\alpha}\ell^{4\alpha},\\
 E_x\|X_T-X_{T-h}\|_4^4&\le C h^{1+\alpha}\ell^{4\alpha}.
 \end{aligned}\tag{1}
$$

因此在原稳态 $\mu$，任意依赖整个场的保留空间向量 $u(X)$ 满足静态形式下界

$$
 \boxed{\;
 E_\mu[\|Xu\|^2+D\|\partial u\|_{\rm HS}^2+\|\nabla u\|^2]
 \ge c R^{-15/26}\ell^{-7/13} E_\mu\|u\|^2 .
 \;}\tag{2}
$$

这里 $\partial$ 是场导数，$\nabla$ 是物理空间导数。相对 $R^{-2/3}$，增益为 $R^{7/78}\ell^{-7/13}$。式 (2) 对静态试探的选择没有时间演化要求。对于真实随时间演化的向量，另有 [时间窗法](../fixed/TIME_WINDOW_ZH.md) 的更强单位时间估计。两者都没有证明固定负质量处的体积一致净收缩。

## 1. 在短窗里把主动漂移的时间微分放进二范数

下文期望均为 $E_x$，$I=[T-H,T]\subset [2/3,2]$。用 R108 从任意初态、固定正时间之后得到的任意固定多项式矩界

$$
 \sup_{s\in I} E[(1+\|X_s\|_4^4)^p+\|b_s\|^{2p}]\le C_p.
$$

在本节里用 $\|f\|_{I}^2=E\int_I\|f_s\|^2ds$。先证

$$
 \|Xb\|_I\le C,\qquad
 \|b\nabla X\|_I\le C\ell,\qquad
 \|XK b\|_I\le C\ell^2. \tag{3}
$$

由 [漂移估计](../drift/REPORT_ZH.md) 第 2 节逐状态的生成元上界，$H_r=(I_{\rm op}-rK)^{-1}$，$v=H_r b$，$0<r\le1/8$，则

$$
 L\langle b,H_r b\rangle\le C r^{-1}(1+\|b\|^2+\|X\|_4^4)
  -c(\|Xv\|^2+r\|v\nabla X\|^2).
$$

积分给 $\|Xv\|_I^2+r\|v\nabla X\|_I^2\le C(1+H/r)$。取 $m=\lceil 2+\log V\rceil$，$r_i=(1-\cos((2i-1)\pi/(2m)))/16$，在零点插值，权 $|w_i|\le C/i$，$r_i\ge c i^2/m^2$。因 $H=\ell^{-4}$，每个 $\|XH_{r_i}b\|_I\le C$、$\|(H_{r_i}b)\nabla X\|_I\le Cm/i$。插值余项的算子范数至多 $C(1+\log m)8^{-m}$，对 $K H_r$ 也一样，直接将 $(1-rk)^{-1}$ 展开到 $m-1$ 次即可。乘 $X$ 或 $\nabla X$ 的余项由 $\|X\|_\infty+\|\nabla X\|_\infty\le C\sqrt V\|X\|$ 和矩界支付。对 $H_r$ 插值得到 (3) 中间一式。

直接对裸漂移平方用 Itô，
$$
 L\|b\|^2\le -\|Xb\|^2/3+4a\langle b,\nabla X\cdot\nabla b\rangle
                  +C(1+\|X\|_4^4+\|b\|^2).
$$
主动项积分绝对值由 $C\|b\nabla X\|_I\|\nabla b\|_I\le C\ell\sqrt H$ 控制，得 (3) 首式。最后对 $KH_r$ 插值，用 $KH_{r_i}b=(H_{r_i}b-b)/r_i$，权重和至多 $C\sum_i m^2/i^3$，这就得到末式。

一个关键乘积恒等式为
$$
 \nabla X\cdot\nabla b=\Delta(Xb)-\nabla\cdot(b\nabla X)+XK b .
$$
前两项乘积带宽不超过 2。故由 (3)，$\|P(\nabla X\cdot\nabla b)\|_I\le C\ell^2$。这里只用尖球的二范数收缩。

整段固定同一个去噪轨道
$$
 M_s=\sqrt{2D}(W_s-W_{T-H}),\qquad Z_s=X_s-M_s,\qquad \dot Z_s=b_s .
$$
写 $B_s=b_s+PZ_s^3/18$，则
$$
 \begin{aligned}
 dB_s&=\rho_s ds+dN_s,\\
 \rho_s&=(-9K+\beta)b_s+2aP(\nabla X_s\cdot\nabla b_s)
       -P[(X_s^2-Z_s^2)b_s]/6+D\Delta_X b_s,\\
 dN_s&=\sqrt{2D}(Db_s)dW_s .
 \end{aligned}
$$
其中 $Db_s$ 表示 Jacobian。需要的界为
$$
 \|Zb\|_I\le C,\qquad \|\rho\|_I^2\le C\ell^4,\qquad
 E\,d[N]_s\le C\,ds .\tag{4}
$$
最后的括号为各分量二次变差之和。由 $D\|Db_s\|_{\rm HS}^2\le C(1+\|X_s\|_4^4)$，$D\Delta_X b_s$ 是系数一致有界的仿射函数，其贡献满足 (4)。噪声的连续空间上确界用带限网格控制，固定 $s$ 时 $E\|M_s\|_\infty^p\le C_p(H\ell)^{p/2}$，且取固定大 $C_0$，$\Pr(\|M_s\|_\infty>C_0\sqrt{H\ell})\le C V^{-10}$。因此
$$
 \|M X b\|_I^2\le C H\ell\,\|X b\|_I^2+C,
 \qquad \|M^2 b\|_I^2+\|M b\|_I^2\le C .
$$
首式在尾事件上用 Cauchy、$\|X_s\|_\infty\le C\sqrt V\|X_s\|$ 和固定次矩即可。由 $X^2-Z^2=2MX-M^2$，得到 (4)。

## 2. 割线和裸漂移能量相减

取 $a_0=T-h$，$\omega(r)=(r-a_0)/h$，$F_s=E\|b_s\|^2$，$\bar F=h^{-1}\int_{a_0}^T F_sds$。直接对 $db_s=-P(Z_s^2b_s)ds/6+dB_s$ 用 Itô 后按起点平均，得到
$$
 \bar F-F_T=\frac13 E\int_{a_0}^T\omega(r)\|Z_r b_r\|^2dr
 -2 E\int_{a_0}^T\omega(r)\langle b_r,\rho_r\rangle dr
 -E\int_{a_0}^T\omega(r)d[N]_r . \tag{5}
$$
为免记号歧义，$\rho_r$ 指 (4) 中的有限变差系数在时刻 $r$ 的值。

另一方面，写 $U(z)=\int z^4/72$，$g(x,y)=x^4-4y^3x+3y^4$。由 $\dot Z_s=b_s$ 和 $b_s=-\partial U(Z_s)+B_s$，有
$$
 \begin{aligned}
 \bar F-F_T
 &=\frac2h E\int_{a_0}^T\langle b_s,b_s-b_T\rangle ds
       -\frac1h E\int_{a_0}^T\|b_s-b_T\|^2ds\\
 &=\frac{1}{36h}E\int g(Z_{a_0},Z_T)
    -\frac2h E\int_{a_0}^T\int_{a_0}^r\langle b_s,\rho_r\rangle ds\,dr
    -\frac1h E\int_{a_0}^T\|b_s-b_T\|^2ds .
 \end{aligned}\tag{6}
$$
第一项是四次势在末端的切线余项，$\int g$ 表示空间平均。$b_s$ 与未来鞅增量配对的期望为零。

令 $v=h^{-1}\int_{a_0}^T b_s ds$，$\sigma^2=h^{-1}E\int_{a_0}^T\|b_s-v\|^2ds$。将 (5) 与 (6) 相减，含 $\rho_r$ 的合并项至多
$$
 \frac2h E\int_{a_0}^T\int_{a_0}^r\langle b_r-b_s,\rho_r\rangle ds\,dr
 \le 2\sqrt{h\sigma^2}\,\|\rho\|_I\le \sigma^2+h\|\rho\|_I^2.
$$
这里三角区内两两差平方积分的期望恰为 $h^2\sigma^2$。式 (6) 最后一项小于等于 $-\sigma^2$，故主动漂移和其他余项只付出 $Ch\ell^4$。于是
$$
 \int_0^h(1-s/h) f(s)ds
 \le \frac1{12h}E\int g(Z_{T-h},Z_T)+C h\ell^4,\qquad
 f(s)=E\|Z_{T-s} b_{T-s}\|^2 .\tag{7}
$$

## 3. 标量单边 Hardy 不等式

对 $0<\alpha<1$，$k=1+\alpha$，任意实 $C^1$ 路径 $x(s)$，$0\le s\le H$，$y=x(0)$，$J(x)=x|x|$，有
$$
 \int_0^H s^{-1-k}g(x(s),y)ds
 \le \frac{C_*}{k^2}\int_0^H s^{1-k}|(J(x(s)))'|^2ds,
 \qquad C_*=29/4.\tag{8}
$$

给出一个可用整数复核的标量证明。若 $y\ne0$，除以 $y^4$ 后令 $w=1-J(x/y)$。此时归一化后的 $g$ 是
$$
 G(w)=(1-w)^2-4\operatorname{sgn}(1-w)\sqrt{|1-w|}+3.
$$
构造非负连续分段光滑函数 $\Phi$，使 $\Phi(0)=0$，几乎处处满足
$$
 G(w)+\Phi'(w)^2/(4C_*)\le\Phi(w).\tag{9}
$$

* 在 $w\le1/10$ 取 $\Phi=5w^2$。这里 $G/w^2=1+2/(1+\sqrt{1-w})^2$（零点取极限），用 $\sqrt{.9}>.94$ 即可。
* 在 $[1/10,3]$ 取网格 $w_i=i/1000$。用 $\lfloor10^9\sqrt u\rfloor/10^9$ 下包 $\sqrt u$，加 $10^{-9}$ 上包它，依根号项的符号向上包住 $G(w_i)$，记为 $G_i^+$。令 $\Phi_{100}=1/20$。每次取 $q_i$ 为 $\sqrt{4C_*(\Phi_{i-1}-G_i^+)}$ 的同精度下包，取 $\Phi_i=\Phi_{i-1}+q_i/1000$，相邻点用直线连接。$G$ 在正半轴递增，故在这一整段用 $G_i^+$ 与 $\Phi_{i-1}$ 就保证 (9)。[整数检查](check_hardy.py) 逐段验证根号参数非负，得到 $\Phi(3)/9=22048696312399/9000000000000$。
* 在 $w\ge3$ 取 $\Phi(w)=w^2\Phi(3)/9$。此时 $G(w)-w^2=-2w+4+4\sqrt{w-1}\le4$，直接代入即可。

沿路径用 (9) 和 Young，得 $G(w)\le \Phi(w)-s(\Phi(w))'/k+C_* s^2(w')^2/k^2$。乘 $s^{-1-k}$ 积分，前两项只剩边界 $-H^{-k}\Phi(w(H))/k\le0$，下端因 $\Phi(w(s))=O(s^2)$ 消失。分段导数在折点可取任一侧，路径停留于折点的时间集上 $w'=0$ 几乎处处。若 $y=0$，直接取 $w=J(x)$，$G(w)=w^2$，$\Phi(w)=2w^2$。这就证明了 (8)。

## 4. 固定末时刻的条件增量

在 (7) 乘 $h^{-1-\alpha}$，从 0 积到 $H$。记 $A=\int_0^H s^{-\alpha} f(s)ds$。左边至少为
$$
 \frac{A}{\alpha(1+\alpha)}-\frac{H^{-\alpha}}{\alpha}\int_0^H f(s)ds.
$$
右边逐路径、逐空间点应用 (8)，$|(J(Z_{T-s}))'|^2=4Z_{T-s}^2b_{T-s}^2$，故至多
$$
 \frac{C_* A}{3(1+\alpha)^2} + C\ell^4 H^{1-\alpha}.
$$
固定有限维时，$A$ 有限由矩界直接得到。$\alpha=7/10$ 时吸收余量恰为 $25/6069>0$。由 (4) 和 $H=\ell^{-4}$，得 $A\le C\ell^{4\alpha}$，因此 $\int_0^h f\le C h^\alpha\ell^{4\alpha}$。

回到 $X$，$E\|M_s b_s\|^2\le C H\ell$，从而 (1) 第一式成立。对增量用 $|z-y|^4\le4|J(z)-J(y)|^2$，得
$$
 E\|Z_T-Z_{T-h}\|_4^4\le 16h\int_0^h f(s)ds .
$$
再加上布朗增量的四阶空间矩 $O(h^2)$，即得 (1) 第二式。这里同一条 $Z$ 轨道对整个 $h\in(0,H]$ 使用，保证 (8) 确实沿一条路径积分。

## 5. 由每个末时刻推入静态形式

固定 $T=1$。沿用 [末段热噪声](../response/TRUE_ADAPTIVE_ZH.md) 的光滑单位方向 $a_y$，核 $K_y=a_y^2$ 双归一，$d=10^{-3}$。对 $0<h\le\min(10^{-7},H)$，令
$$
 J_h(y)=\int_0^h\int K_y(r)E_x|X_T(r)-X_{T-v}(r)|^2dr\,dv .
$$
由 (1) 及 Cauchy，
$$
 \int J_h(y)^2dy\le h\int_0^h E_x\|X_T-X_{T-v}\|_4^4dv
 \le C h^{3+\alpha}\ell^{4\alpha}.
$$
记 $\bar z=E_x X_T$，$C_1<5$ 为整段条件 Poincaré 的系数。局域势满足
$$
 Q_h(y)=\int_{T-h}^T E_x\|X_s a_y\|^2ds
 \le 2h\int K_y(r)\bar z(r)^2dr+2h(N/V) C_1+2J_h(y).
$$
热涨落项小于 $d/4$。将 $2J_h>d/4$ 或 $2h\int_{|r-y|>h^{-1/10}} K_y(r)\bar z(r)^2dr>d/4$ 的空间点并入 $S_x$。由核的 30 阶尾和 $\|\bar z\|^2\le C$，逐个初态有
$$
 |S_x|\le C h^{3+\alpha}\ell^{4\alpha}.
$$
在补集，$Q_h\le d$ 时用末段热噪声重叠，否则半径 $h^{-1/10}$ 内的 $\bar z^2$ 加权质量至少 $d/(8h)$。对 $m=E_x u(X_T)$ 重用 [全切向二次型](../response/FULL_TANGENT_ZH.md) 第 3 节的空间局部平均和三维 Sobolev 估计，得
$$
 h\|m\|^2\le C\mathcal E_x(u)+Ch|S_x|^{2/3}(\|m\|^2+R^2\|\nabla m\|^2).
$$
$\mathcal E_x$ 为式 (2) 左边换作条件终态的期望。取 $h=h_*R^{-15/26}\ell^{-7/13}$，固定 $h_*>0$ 足够小。因 $R^{-15/26}\ell^{4-7/13}$ 在 $R\ge60$ 有界，可保证 $h\le H$ 且 $h\le10^{-7}$。于是 $C|S_x|^{2/3}\le1/2$ 而 $hR^2|S_x|^{2/3}\le C$。吸收、再用整段条件 Poincaré 支付 $E_x\|u-m\|^2$，最后按 $\mu$ 混合初态即得 (2)。

由 [向量生成元配方](../response/RESPONSE_ZH.md) 的 $G=I-.065K$ 下界，式 (2) 也给
$$
 -\Re E_\mu\langle u,G\mathcal A u\rangle
 \ge (c'R^{-15/26}\ell^{-7/13}-\beta) E_\mu\langle u,Gu\rangle.
$$
随体积消失的正项不排除真实临界性。本文仅有解析推导和确定性有理算术检查，无物理积分、模拟或确认集访问。
