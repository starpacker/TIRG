# 真实稳态的等时有号回传与单个四、五次观测

沿用[一至三次回传](WICK_THREE_ZH.md)的原 M1 零场、尖球、$0\le\beta\le.234$、$R\ge10^6$。以下所有静态平均用**真实**平稳律 $\mu$，$c$ 表示减真均值。记 $q=X_0,\ s^2=\operatorname{Var}q,\ D=1/V,\ \chi=s^2/D$。有限盒非退化，$s>0$。只用前篇生成元的测试函数 $\Phi(u)$，$u\ge0$ 是确定性的多项式系数演化参数，与物理时间 $t$ 区分。令
$$
 A_u=\Phi(u)^c,\qquad C_u=[(L\Phi(u))_{4,5}]^c,\qquad
 Q=q^c/s .
$$
$A_u,C_u$ 都是**同一时刻同一份** $X$ 的函数，Wick 坐标仍围绕参考 $Y=X-m$。以下给出两个互补约束。

* 静态发散当且仅当式 (2) 的单个等时有号协方差积分在乘 $V$ 后发散。没有时标假设。发散时回传还必须在全部零模阈值上给出式 (3) 的尾概率。
* 若物理临界满足下述时间尺度条件，同一个与物理频率无关的、确定系数的四五次观测 $\mathcal R$，须在慢时标上重现零模的涨落。这里无需假定四五次相互独立或正交。

## 1. 等时恒等式

前篇的 $\partial_u\Phi=\Pi L\Phi$ 给出
$$
 L A_u=\partial_u A_u+C_u .                                            \tag{1}
$$
令 $g(u)=E_\mu\|\partial_X A_u\|^2$，有 $g(u)\le K e^{-2\gamma u}$，$\gamma=.001$，$K$ 与盒长和质量无关。对 $A_u^2/2$ 用原稳态生成元，不要求可逆，得到
$$
 -\tfrac12\partial_u E_\mu A_u^2=D g(u)+E_\mu A_u C_u .
$$
积分得
$$
 \boxed{\quad \chi=2\int_0^\infty g(u)\,du
       +2V\int_0^\infty \operatorname{Cov}_\mu(\Phi(u),(L\Phi(u))_{4,5})\,du .\quad}       \tag{2}
$$
第一项非负且体积一致有界。第二项**保留全部符号**，只涉及同一物理时刻的至多八次矩。有限盒可用多项式系数的矩阵指数积分或 Lyapunov 方程生成其系数，无须模拟任何长时路径。具体地，在前篇 (3) 有对称性的系数空间记 $\dot f=Mf$，$f(0)=f_0$。则 $Z=\int_0^\infty f(u)f(u)^Tdu$ 满足 $MZ+ZM^T=-f_0 f_0^T$。只在 $f_0$ 生成的循环子空间上求解，前篇的指数界保证这里的矩阵稳定。用 $Z$ 收缩一至三次测试与四五次剩余之间的协方差双线性型，即得第二项除以 $2V$。

更一般地，定义有号测度
$$
 J(B)=\int_0^\infty E_\mu[(C_u/s)\,{\bf1}_{\{A_u/s\in B\}}]\,du
$$
及有号尾函数 $H(z)=\Pr(Q>z)$ 当 $z>0$，$H(z)=-\Pr(Q<z)$ 当 $z<0$。对任意 Lipschitz 实函数 $h$，
$$
 \boxed{\quad
 \left|\int h(z)J(dz)-\int h(z)H(z)dz\right|
 \le \frac{\operatorname{Lip}(h)}{\chi}\int_0^\infty g(u)du .
 \quad}                                                               \tag{3}
$$
证明时取 $F(x)=\int_0^x h(z)dz$，先令 $h$ 光滑。对 $F(A_u/s)$ 用稳态生成元与 (1)，再对 $u$ 积分，
$$
 E_\mu F(Q)=
 \int h\,dJ+\chi^{-1}\int_0^\infty E_\mu[h'(A_u/s)\|\partial_X A_u\|^2]du .
$$
左侧等于 $\int hH$。按 Lipschitz 常数不增的光滑逼近得到 (3)。固定有限盒有所有所需矩，前篇系数指数衰减允许积分及取极限。取 $h(z)=z$ 正是 (2)。取支撑于正半轴的非负光滑 $h$，只要对应的零模上尾在缩放极限保持，真实四五次回传在该窗口的积分就必须严格为正。负半轴同理反向。没有假设 $Q$ 有非退化弱极限。

## 2. 固定的四五次观测

取
$$
  \Psi=\int_0^\infty A_u\,du,\qquad \mathcal R=\int_0^\infty C_u\,du .
$$
系数由 $-M^{-1} f_0$ 确定，仍只需循环子空间。直接积分 (1) 得
$$
 -L\Psi=q^c-\mathcal R,\qquad
 E_\mu\|\partial_X\Psi\|^2+E_\mu\Psi^2+E_\mu\mathcal R^2\le K_1 .           \tag{4}
$$
说明后两项矩界。写 $K_{\rm sp}=-\Delta$，$U=9\|\nabla X\|^2/2+\int X^4dy/72$，$H_X=\partial_X U$。由 $\langle H_X,X\rangle\ge\int X^4dy/18$ 得 $\|H_X\|^2\ge(\int X^4dy)^{3/2}/324$。带限 Bernstein 不等式给 $\|P|\nabla X|^2\|^2\le C\int X^4dy$，对每个分量用光滑外延卷积也可。噪声项 $D\Delta_X U\le C(1+\|X\|^2)$。把 $b=-H_X+\beta X+aP|\nabla X|^2$ 代入，有 $LU\le-c_0\|H_X\|^2+C$。对 $(1+U)^p$ 用链法，二阶项 $p(p-1)D(1+U)^{p-2}\|H_X\|^2$ 在大 $U$ 上被吸收。固定 $p$、充分大盒使 $D(p-1)\le c_0/2$ 时可在全空间吸收，故由稳态及有限盒多项式矩，$E_\mu (1+U)^{p-1}\|H_X\|^2\le C_p$，用 $\|H_X\|^2$ 的下界吸收右侧 $(1+U)^{p-1}$ 即可。这里只需 $p=1,2$，可在 Young 不等式中取 $c_0=1/4$。

前篇第 4 节给出逐态界 $\|\partial_X\Psi\|\le C(1+\|X\|_4^2)$。从 $X=0$ 沿线积分并中心化得 $E_\mu\Psi^2\le C$。同篇 (5) 逐频上界及总动量为零给 $D|\Delta_X\Psi|\le C(1+|Y_0|)$，因为任意迹收缩一对反号根，最多剩下一个零模。因此 (4) 第一式与 $E_\mu(1+U)\|b\|^2\le C$ 给 $\mathcal R$ 的二矩界。

## 3. 慢时标的联合抵消

对真实平稳过程用 (4) 的 Itô 公式。若 $w$ 是固定紧支有界变差时间权重，$T>0$，则
$$
 \left\|\int w(v)\frac{q^c(X_{Tv})-\mathcal R(X_{Tv})}{s}\,dv\right\|_2
 \le C\left(\frac{\operatorname{TV}(w)}{Ts}
          +\frac{\|w\|_2}{\sqrt{T\chi}}\right).                        \tag{5}
$$
第一项是 $\Psi$ 的端点或分部积分，第二项由原噪声 Itô 等距得到。因而只要 $Ts\to\infty,\ T\chi\to\infty$，两个过程的任意固定有限组这种慢时间平均之差均趋于零。例若 $\chi\asymp R^{2-\eta}$，$T\asymp R^z$，$\chi\to\infty$ 且 $z>(1+\eta)/2$，就满足两条件。这是条件推论，未认定原模型具有这些指数。

具体地，若存在 $T$ 满足上述两条件，且 $T^{-1}\int_0^T E_\mu[q_0^c q_t^c]dt/s^2\to1$，则
$$
 \frac1{Ts^2}\int_0^T E_\mu[q_0^c\,\mathcal R(X_t)]\,dt\to 1,\qquad
 \liminf \frac{\operatorname{Var}_\mu \mathcal R}{\operatorname{Var}_\mu q}\ge1 .
$$
第一式用 (5) 的 $w={\bf1}_{[0,1]}$ 与 Cauchy，第二式再用平稳性。它不要求 $\mathcal R$ 的高频部分很小，也不声称其零时滞相关系数趋于 1。

**余缺。** 若能证明 (2) 第二项有体积一致上界，即排除零模静态发散。若能控制 (5) 的四五次慢分量，则可排除相应时标上的临界。原四阶 Lyapunov 界只给 (4) 的常量二矩，尚未给 $O(1/V)$ 的中心化二矩或所需有号上界。两条未同时或分别解决，故仍不能对原模型的移动临界点作存在性裁决。

