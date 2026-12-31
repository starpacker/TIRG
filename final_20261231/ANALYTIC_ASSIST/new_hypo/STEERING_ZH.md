# 用大幅横向控制强制径向得分的方向

沿用[径向恒等式](RADIAL_ZH.md)全部记号，$g(t,x)=P_{T-t}f(x)$。本篇给出两种可执行的极限干预。第一种可使 $h$ 被迫沿 $Mu$ 的指定半轴，且 $Z u$ 消失。第二种允许在保持每单位体积四次矩有界的同时，把 $h$ 限在指定的、可依赖真实梯度方向的一条射线上。两者都保留原式 (2) 的总损耗，而且没有假设水平面的拓扑或连通性。所构造的场律一般不是原稳态，不得对它直接代入无控制的稳态四矩等式。

## 1. 一条射线

写 $\Pi_h d$ 为 $d$ 到闭半空间 $\{z:h\cdot z\ge0\}$ 的欧氏投影。$h=0$ 时就是 $d$。有
$$
 d\cdot\Pi_h d=\|\Pi_h d\|^2,\quad
 \|\Pi_h d\|=\operatorname{dist}(d,\{-\alpha h:\alpha\ge0\}).
                                                                  \tag{1}
$$
固定 $p=1$。先固定盒、$T$ 和 $A_T>0$，初态 $\nu$ 如[前文](RADIAL_ZH.md)。取 $\eta=1$ 或 $-1$。在 (1) 的受控场方程中添加
$$
 F=c\Pi_h(\eta Mu),\qquad c>0.
$$
沿对应路径律 $Q_c$，随 $c\to\infty$ 有
$$
 E_{Q_c}\overline{\|\Pi_h(\eta Mu)\|^2}\longrightarrow0,\qquad
 E_{Q_c}\overline{\|Z u\|_M}\longrightarrow0 .                      \tag{2}
$$
固定盒的结论可逐盒选 $c$ 使误差任意小。正负两种 $\eta$ 一般是不同的场律。特别地，不能据此声称同一条路径上 $h$ 同时满足两种方向要求。

**证明。** 下文未标空间积分均取单位 Haar 平均，$Q(X)=\int X^4dy$。对任何固定常数场 $m$，原漂移有
$$
 \langle X-m,b(X)\rangle\le C_m-c_0 Q(X).                           \tag{3}
$$
确实三次力给 $-Q(X)/18+m\int X^3dy/18$，线性项由带宽至多是常数倍的 $1+\|X\|^2$。主动项用 $\|\nabla X\|_4\le C\|X\|_4$（在原球外光滑延拓后用卷积核）控制在 $C_m(1+Q^{3/4})$ 之内。故可取与体积一致的正常数 $c_0$。用 $m=0$，对 $\|X\|^2/2$ 用 Itô，吸收 $\sigma\langle X,h+F\rangle$，得到
$$
 E_{Q_c}\|X_T\|^2 + E_{Q_c}\int_0^T Q(X_t)dt\le C_{V,T}(1+c^{4/3}).
$$
这里 $E_{Q_c}\int_0^T\|h\|^2dt$ 有与 $c$ 无关的上界，来自[径向式 (2)](RADIAL_ZH.md)。可先在有限球内停止，用 (3) 及 Fatou 去停时。初态 $\nu$ 对 $\mu$ 的密度有界。

沿同一受控路径有
$$
 dg=\sigma r (Mu)\cdot[d\widehat W+(h+F)dt].
$$
由于 $g_T=f(X_T)$、$r$ 一致有界，由 (1) 得
$$
 \sigma c E_{Q_c}\int_0^T r\|\Pi_h(\eta Mu)\|^2dt
 \le C_{V,T}(1+c^{2/3}).
$$
另一方面 $D=\log r_e+\beta(T-t)-\log r$ 由[径向式 (4)](RADIAL_ZH.md)满足 $E_{Q_c}D_t\le E_\nu D_0<\infty$，对 $c,t$ 一致。所以先把 $r$ 截在一个固定的小正数以上，最后再令该数下降至零，得 (2) 第一式。再由 $Z u=G h-u(h\cdot u)$，当 $h$ 平行于 $Mu$ 时右端为零。将 $h$ 减去在 $Mu$ 上的投影，余向量长度至多 $\|h\|\|\Pi_h(\eta Mu)\|/\|Mu\|$。用 Cauchy、$1\le\|Mu\|\le(1-s)^{-1/2}$ 与 $h$ 的积分二矩界得第二式。

## 2. 同时保留场的四次矩

设 $A:\mathbb R\to\mathbb R$ 有界二次连续可微，且
$$
 \sup_z[(1+|z|)|A'(z)|+(1+z^2)|A''(z)|]<\infty.
$$
例如 $A(z)=\arctan z$。任选实数 $k,\theta,m$，记
$$
 y=\frac{g-k}{r},\quad
 d=\theta A'(y)Mu+m-X,\qquad
 F=c\frac{\Pi_h d}{1+\|\Pi_h d\|}.                                  \tag{4}
$$
常数 $m$ 仍表示空间常数场。设 $Q_c$ 是这一选择的路径律。

若 $\chi_e$ 发散，取[径向式 (5)](RADIAL_ZH.md)的同一盒列、时长列，则对充分大的盒子有
$$
 \boxed{\quad E_{Q_c}\overline{Q(X)}
 +c\sigma E_{Q_c}\overline{\frac{\|\Pi_h d\|^2}{1+\|\Pi_h d\|}}
      \le C_{A,\theta,m,s} .\quad}                                 \tag{5}
$$
常数与 $k,c,V,T$ 均无关。因此只要 $c/\sqrt V\to\infty$，有
$$
 E_{Q_c}\overline{\|\Pi_h d\|^2}\to0.
$$
这是 (1) 意义下的射线限制。特别地，$\theta=0$ 就使 $h$ 只能顺着 $X-m$ 的方向，除非 $X$ 本身靠近 $m$。准确说，对任意固定 $\epsilon>0$，在 $\|X-m\|>\epsilon$ 部分，$h=0$ 或 $h$ 与 $X-m$ 夹角超过 $\epsilon$ 的平均概率趋零。此时 $m$ 可任选，两种不同 $m$ 无须对应同一条受控路径。

**证明。** 先控制初态。原稳态有 $\log E_\mu\exp(V\|X\|^2)\le C V$。确实原生成元作用在 $W=\exp(V\|X\|^2)$ 上，除以 $2VW$ 得 $\langle X,b\rangle+N/V+2\|X\|^2$，由 (3) 在足够大固定球外至多为 $-1$。球内上界一致。对 $W$ 用导数在 $[0,j]$ 为 1、在 $[2j,\infty)$ 为 0 的光滑递增凹截断，应用稳态不变性，负二阶项丢去后即给出所需尾部矩界。

熵不等式和 (5) 所用盒列的初态熵 $H(\nu\mid\mu)=O(T)$ 给出 $E_\nu\|X\|^2\le C(1+T/V)$。

在 (4) 的受控律上 $r$ 始终为正。对 $y$ 用 Itô 商法则得
$$
 dy=\{(\lambda-L-h\cdot F)y+\sigma(Mu)\cdot F\}dt
           +(\sigma Mu-yh)\cdot d\widehat W .
$$
选联合测试量
$$
 Y=\theta A(y)-\tfrac12\|X-m\|^2 .
$$
其漂移恰为
$$
 \begin{aligned}
 &\sigma c\,\frac{\|\Pi_h d\|^2}{1+\|\Pi_h d\|}
      -\langle X-m,b(X)\rangle-N/V-\sigma\langle X-m,h\rangle\\
 &\hspace{8mm}+\theta A'(y)y(\lambda-L-h\cdot F)
       +\tfrac{\theta}2 A''(y)\|\sigma Mu-yh\|^2 .
 \end{aligned}
$$
用 (3)、$A$ 的导数界、$|\lambda|\le\beta+B$，得到下界
$$
 \sigma c\,\frac{\|\Pi_h d\|^2}{1+\|\Pi_h d\|}
 +\tfrac{c_0}2 Q(X)-C(1+B+L+\|h\|^2+h\cdot F).
$$
先局部化后积分，$Y$ 有确定上界，初态负部期望已控制。由[径向式 (5)](RADIAL_ZH.md)，最后括号的时间积分期望至多 $C T$，用 Fatou 即证 (5)。最后 $\|\Pi_h d\|^4\le C(1+Q(X))$，故有一致可积性，得二矩趋零。

## 3. 还限制了哪一项

取 $\theta=0$，同一受控律下测试 $\|X-m\|^2/2$ 可直接看到
$$
 E_{Q_c}\overline{\,\langle X-m,b(X)\rangle+N/V\,}
 \ge -O(T^{-1}+V^{-1/2}).
$$
因为 $\langle X-m,F\rangle\le0$，$h$ 的漂移配对由 (5) 和径向损耗支付，端点下界为零。故每个固定 $m$ 都必须允许满足这条移位功率不等式、射线限制、四次矩上界及[共同预算](RADIAL_ZH.md)的真实受控律。不能把 $m$ 取遍后在同一个期望内消元。特别地，控制虽有任意幅度，却会在 $X-m$ 与 $h$ 同向时失去向 $m$ 拉动的能力。是否存在一种干预让总损耗必然超过临界预算，仍待判定。
