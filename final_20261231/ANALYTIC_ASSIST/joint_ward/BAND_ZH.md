# 一个真实时间窗如何约束整段复频与无折扣实频响应

原 M1、实际固定驱动、零外场、三维尖球。沿任意 $\chi\to\infty$ 的序列，只在[指数半值时间](FORECAST_ZH.md) $T=T_E$ 使用两个条件
$$
 \limsup T/\chi\le 2,\qquad \limsup E J_{1/T}/s^2\le0 .            \tag{1}
$$
其中 $s^2=\operatorname{Var}q$，$J_\lambda$ 是真实条件电流记忆。**其余任何时间窗均不预设隐电流的符号。** 设 $F(\lambda),A(\lambda)$ 为外场、主动参数脉冲的因果 Laplace 变换，包含 $\lambda=i\omega$ 的无折扣频率响应。

**结论。** 记 $z=\lambda T$，$\mathcal U_L=\{z: |z-1|\le (L-1)|z+1|/(L+1)\}$。表中均为所有充分大盒的严格下界。

| $\beta=-\tau$ | $L$ | $\mathcal U_L$ 上 $|F(z/T)|/\chi$ | 无折扣好频率的标准 Cauchy 质量 | 好频率上 $|F(iy/T)|/\chi$ |
|---|---:|---:|---:|---:|
| $[0,.234]$ | 2 | .047 | .36 | .075 |
| $[0,.15625]$ | 3 | .013 | .53 | .053 |

表中好频率是 $|y|\le4$ 内外场幅度超过末列、且 $\Re[A(iy/T)/F(iy/T)]>.010$ 的集合。其质量在**整个实轴**的标准 Cauchy 分布下计。复频圆盘内还同时有
$$
 \boxed{\qquad \Re[A(z/T)/F(z/T)]>.010.\qquad}                   \tag{2}
$$
特别地，整个实区间 $1/L\le\lambda T\le L$ 的外场、主动响应均严格为正且为 $\chi$ 量级。更广质量窗用第一行，固定 $.15625$ 可以用第二行。这里没有把好频率集合当成包含零频的区间。即便静态抵消发生，在 (1) 下也不能有整个低频段的抵消。

## 1　保留真实漂移涨落的解析投影

使用[真实谱证明](SPECTRAL_ZH.md)的 $w(t)=\sqrt{2T/\chi}\,\partial P_{Tt}q$，$W(z)$ 为其 Laplace 变换，向量范数是保留向量场的稳态二范数。令
$$
 C_T=\sqrt{\chi T/2},\quad
 \mu_T(dy)=\|W(iy)\|^2dy/(2\pi),\quad
 \pi_z(dy)=\frac{\Re z\,dy}{\pi[(\Re z)^2+(y-\Im z)^2]},
 \quad I_z={\rm KL}(\pi_z\Vert\mu_T).
$$
$W(z)=v_{z/T}/C_T$，$v_\lambda=\partial(\lambda-L_{\rm gen})^{-1}(q-Eq)$，其中 $L_{\rm gen}$ 为原生成元。由 (1) 及[真实预测式](FORECAST_ZH.md)有
$$
 F(1/T)/\chi=\tfrac12-EJ_{1/T}/s^2\ge\tfrac12-o(1),\quad
 F(1/T)^2\le\chi T/4,
$$
所以 $T/\chi\ge1-o(1)$。

令 $r=E\int X^2-6\beta>1.04$，$B_X=6(Db-E Db)e_0=-P(X^2-E\int X^2)$。$e_0$ 是确定的空间常数方向。由[真实涨落间隙](../fixed_bias/CLOCK_GAP_ZH.md)第 2 节，
$$
 E\|B_X\|^2\le r^2/\epsilon,\qquad \epsilon=.0865,\quad g=\sqrt{1+\epsilon}.
$$
$B_X$ 和 $e_0$ 在稳态空间内正交。将 $W$ 投影到一个范数不超过 1 的固定向量，
$$
 p(z)=E\langle(e_0-\epsilon B_X/r)/g,W(z)\rangle
 =\left(g+\frac{6\epsilon z}{grT}\right)\frac{F(z/T)}{C_T}
   -\frac{6\epsilon}{grC_T}.                                     \tag{3}
$$
最后一步是常平移恒等式 $E\langle B_X,v_\lambda\rangle=(r+6\lambda)F(\lambda)-6$。它在复频和虚轴均成立。于是
$$
 \sqrt2\,p(1)\ge g\sqrt{\chi/T}-o(1)\ge g/\sqrt2-o(1).
$$
由[谱 Jensen 界](SPECTRAL_ZH.md)有 $2|p(1)|^2\le e^{-I_1}$，从而
$$
 T/\chi\ge g^2e^{I_1}-o(1),\qquad I_1\le\log(2/g^2)+o(1)<.612.   \tag{4}
$$
对任一复频 $\Re\lambda\ge0$，[两次平移](../joint_flow/CENTERED_ZH.md)第 6 节给
$$
 \Re(\bar F A)\ge(.0105+\omega B_*)|F|^2-\omega\|v_\lambda\|^2+h\Re F .
                                                                    \tag{5}
$$
确实，代入 $u(t)=e^{\lambda t}v_\lambda$ 和同一指数源，额外项为
$2\Re\lambda[\ell(E\langle v,Mv\rangle-|F|^2)/4-h|F|^2/2]\ge0$。$\omega>0$，$h$ 一致有界，第一、二行分别可将 $B_*$ 降到 $B=4,8$。只需找到 $|F|/\chi$ 远离零且 $\|v_\lambda\|^2/|F|^2\le B$ 的区域。

## 2　传播到整个右半平面内的圆盘

直接构造非零的解析函数
$$
 H(z)=\exp\left[\frac1{2\pi}\int_{\mathbb R}
   \left(\frac1{z-iy}-\frac{iy}{1+y^2}\right)
                \log\|W(iy)\|^2\,dy\right] .
$$
由 $I_1<\infty$ 及 $\int\|W(iy)\|^2dy=2\pi$，对数绝对值可按 $dy/(1+y^2)$ 积分。核在每一内紧集上被这个权的常数倍支配。共轭对称性给 $H(1)>0$，且由实部和谱 Jensen 界，
$$
 |H(z)|^2=e^{-I_z}/(2\Re z),\qquad \|W(z)\|\le |H(z)|.
$$
于是 $p/H$ 是模不超过 1 的解析函数，其在 1 的值大于 $.737$。将右半平面用 $(z-1)/(z+1)$ 映到单位圆盘，再把函数在 1 的值用圆盘自同构映到零，由 Schwarz 引理得
$$
 |p(z)|/|H(z)|\ge m_L=\frac{.737-\delta_L}{1-.737\delta_L}>g/\sqrt B,
 \qquad \delta_L=(L-1)/(L+1),\quad z\in\mathcal U_L .           \tag{6}
$$
若函数模在内点取 1，则为常数，结论仍成立。

这里还需排除 $H$ 在盘内趋零。将边界距离平方展开可得 $d\pi_z/d\pi_1\le L$，另有 $\Re z\le L$。例如写 $\zeta=(z-1)/(z+1)$，密度比为
$(1-|\zeta|^2)/|1-\zeta(iy+1)/(iy-1)|^2$。因为 $\int (\log(d\pi_1/d\mu_T))_-d\pi_1\le1/e$（用 $\log^+ t\le t/e$），故
$$
 I_z\le\log L+L(I_1+1/e)\le\log L+L,\qquad
 |H(z)|\ge e^{-L/2}/(\sqrt2 L).
$$
将 (6) 代入 (3) 得一致的
$$
 \frac{\|v_{z/T}\|}{|F(z/T)|}\le g/m_L+o(1)<\sqrt B,\qquad
 \frac{|F(z/T)|}{\chi}\ge \frac{g e^{-L/2}}{2L\sqrt B}-o(1).
$$
最后用了 (4)。由 (5) 得到 (2)。实区间内 $F$ 由连续性和 $F(1/T)>0$ 保持正号，故 $A$ 也为正。

## 3　直接在无折扣实频率上扣除坏集

令
$$
 J(y)=\sqrt{(1+y^2)/2}\,\|W(iy)\|,\quad
 Q(y)=|p(iy)|/\|W(iy)\|,\quad
 D(y)=-\log Q(y)+(J(y)^2-1)/2-\log J(y).
$$
本节 J 是谱密度比的平方根，与隐电流 $J_\lambda$ 分开。$Q\le1$，故 $D\ge0$。$J^2=d\mu_T/d\pi_1$。对 p 用标量 Jensen，即 $\log p(1)\le\int\log|p(iy)|\,d\pi_1$，得到
$$
 \int D\,d\pi_1=\int(-\log Q)\,d\pi_1+I_1/2
 \le -\log(\sqrt2\,p(1))<.306 .                                \tag{7}
$$
所有边界比值只需几乎处处定义，Jensen 保证无正测度的对数奇点。此式把谱形状损失与有号投影损失放入同一个预算。

两行依次取 $d=.65,.99$。当 $|y|\le4$ 且 $D(y)<d$ 时，
$$
 Q>e^{-d}>g/\sqrt B,\qquad QJ>e^{-d-1/2}.
$$
因此由 (3)–(4) 有一致的
$$
 \frac{\|v_{iy/T}\|}{|F(iy/T)|}\le g e^d+o(1)<\sqrt B,\qquad
 \frac{|F(iy/T)|}{\chi}\ge e^{-d-1/2}/\sqrt{17}-o(1).
$$
代入 (5) 即得好频率。最后，$\pi_1(|y|>4)\le1/(2\pi)<.16$，由 (7) 得好频率质量大于 $1-.16-.306/d$。这给出表中两列。假设只涉及单一折扣，结论给出的实频率下界则完全无折扣。

[check_band.py](check_band.py) 用有理级数余项核对全部新增阈值。本篇没有证明原模型满足 (1)，没有把一族实频率的正响应推到单个零频点。没有新增物理积分或访问确认集。
