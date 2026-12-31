# 真梯度子空间也有严格的平均质量损失

沿用同目录 BOCHNER_UPPER_ZH.md 的完整模型、$Q_s,M_s,G_s,m=A/6-\beta$。本篇取整个 $0\le\beta\le.234$，$R\ge60$，$.0648\le s\le.15$。$P$ 仍是物理频率球半径 1 的原尖投影。

**定理。** 存在独立于 $R,\beta,s$ 的 $\delta_*>0$，使
$$
 \lambda_s^{\rm grad}:=\inf_{f:\ M_s(\partial f)>0}
 \frac{Q_s(\partial f)}{M_s(\partial f)}
 \le m-\delta_* . \tag{1}
$$
测试可取光滑标量观测的场梯度。即使只要求控制 $\partial P_t f$，也不能对每个标量观测都以零模平均质量 $m$ 作系数为 1 的瞬时指数衰减率。因为 $M_s(\partial P_t f)$ 在零时刻的导数为 $-2Q_s(\partial f)$。这不排除带前因子的长期衰减，也不声称原零模观测本身在初始时刻有更慢的斜率。上篇全向量的显式差 $2.18\times10^{-8}$ 不能移用于此受限子空间。

核心是同时满足两个要求。测试必须是某个标量的真梯度，还要使真实尖投影下的随机势代价一致有界。直接用三次势的导数时，第二点可能会要求尚未获得的局域高阶矩。下面用四次势的 Moreau 包络与有限差分完成这两项。

## 1. 交叉项在空间平滑后仍有一致振幅

记 $T=I-sK/2$，$e_0=1$，$A=E\int X^2$，并定义
$$
 U(z)=\int z^4/72,\quad a_4(z)=Pz^3/18,\quad B(z)u=P(z^2u)/6,\quad
 d(X)=a T^{-1}K G_s X+(A/6)e_0,\quad q(X)=B(X)e_0-d(X).
$$
这里 $a_4=\partial U$，$B=\partial^2 U\ge0$。沿用上篇的极化 $F=Q_s-mM_s$，由其式 (7)，
$$
 F(e_0,e_0)=0,\qquad F(e_0,v)= E\langle Tq,v\rangle . \tag{2}
$$
下文各常数取体积和参数一致的上界。由 R104 的径向不等式，$A\le12$，$E\int X^4\le144$。由上篇第 4 节漂移估计的相同推导，$E\|b\|^2\le C$，故 $E\|a_4(X)\|^2\le C$。原 $P$ 仅用二范数收缩。上篇的平移公式给 $\|K z\|_4\le3\|z\|_4$ 对任何保留空间 $z$ 成立，所以几何级数给 $\|T^{-1}\|_{4\to4}\le(1-3s/2)^{-1}$ 在该空间上一致有界。这里保留 $G_s$，因 $L_0 T=K G_s$，且 $\|G_s\|_{4\to4}\le1+3s$。于是
$$
 E\|q\|^2+E\|d(X)\|_4^4+E\|Td(X)\|_4^4\le C. \tag{3}
$$

取 $L=\lfloor R/4\rfloor$，$b_*=2L+1$，$M=b_*^3$，在物理周期 $2\pi R$ 上写实归一化向量
$$
 e_y(x)=M^{-1/2}\sum_{j\in[-L,L]^3\cap\mathbb Z^3}
 e^{i j\cdot(x-y)/R},\qquad g_y=e_y^2 .
$$
$g_y$ 的带宽至多 $\sqrt3/2$，故仍在原保留空间，且 $\int g_y(x)dx=\int g_y(x)dy=1$。把 $Q_y=\langle q,g_y\rangle$ 当作 $Y=\langle e_y,X\rangle/\sqrt D$ 的函数，固定完整正交余场。这是二次多项式，首项系数
$$
 \alpha=D\int e_y^4/6\ \ge\ D(2/3)^3 M/6\ >.005.
$$
这里单维 Dirichlet 和的四次积分是 $(2b_*^3+b_*)/3$，由卷积后系数 $b_*-|j|$ 的平方和给出。又 $b_*/R\ge1/2-1/60$。

令 $I_y$ 为 $Y$ 给定正交余场后的条件 Fisher 信息。以 $S=\partial\log p$ 表示真实稳态 score，利用上篇式 (2) 的恒等式和格点式 (5)，
$$
 \int E I_y\,dy = D E\int |\langle S,e_y\rangle|^2dy
 \le D E\|S\|^2/M=(N/M)(9\bar k+m)<300.
$$
对任何条件一维密度，最大值至多 $\sqrt{I_y}/2$，由总变差和 Cauchy 得到。任意实首一二次多项式的绝对值不超过 $u$ 的集合长度至多 $2\sqrt{2u}$，由配方即得。因此对 $\zeta=10^{-6}$，
$$
 \int\Pr(|Q_y|\le\zeta)dy\le \sqrt{2\zeta\cdot300/.005}<.4 .
$$
取 $w(X,x)=\int g_y(x)\operatorname{sgn}(Q_y)dy$，便有
$$
 \|w\|_\infty\le1,\qquad E\langle q,w\rangle\ge6\times10^{-7}. \tag{4}
$$
这个 $w$ 仅用于代数对偶，无需对它求导。

## 2. 构造可支付的真梯度

给定 $0<\epsilon,h\le1$，令
$$
 Y(z)=\arg\min_y\{U(y)+\|z-y\|_{T^{-1}}^2/(2\epsilon)\},\qquad
 \Phi_\epsilon(z)=U(Y(z))+\|z-Y(z)\|_{T^{-1}}^2/(2\epsilon).
$$
此处 $Y(z)$ 是新的向量记号。极小点满足 $z-Y=\epsilon T a_4(Y)$，唯一且光滑。直接微分给
$$
 \partial\Phi_\epsilon(z)=a_4(Y),\qquad
 \partial^2\Phi_\epsilon(z)=(I+\epsilon B(Y)T)^{-1}B(Y)
 \le \epsilon^{-1} T^{-1}.
$$
最后的矩阵非负对称，由 $T^{1/2}B(Y)T^{1/2}$ 的谱演算可见。定义标量试探及其梯度
$$
 \begin{aligned}
 f_{\epsilon,h}(X)&=
 \frac{\Phi_\epsilon(X+h e_0)-\Phi_\epsilon(X-h e_0)}{2h}
 -a\langle X,T^{-1}K G_s X\rangle/2-(A/6)X_0,\\
 v&=\partial f_{\epsilon,h}
   =\frac{a_4(Y_+)-a_4(Y_-)}{2h}-d(X),\qquad
 Y_\pm=Y(X\pm h e_0).
 \end{aligned} \tag{5}
$$
对固定 $\epsilon,h$，
$$
 E\|v\|_4^4+D E\|\partial v\|_{\rm HS}^2\le C_{\epsilon,h},\qquad
 |F(v,v)|+M_s(v)\le C_{\epsilon,h}. \tag{6}
$$
确实，最小化给 $\|Y(z)\|_4\le\|z\|_4$，又 $a_4(Y)=T^{-1}(z-Y)/\epsilon$，故 (5) 的空间四阶矩有统一上界。Hessian 界与 $DN\le4.38$ 控制导数。再用带限空间上 $G_s,\nabla$ 的四范数界及 Hölder，$E\langle v,X^2G_sv\rangle$ 与 $E\langle v,\nabla X\cdot\nabla G_sv\rangle$ 均有界。有限维时可对标量观测光滑截断后在二阶 Sobolev 范数中逼近，真实多项式矩足以支付边缘项。

## 3. 正交叉项的体积一致下界

令 $z=X+t e_0$，$|t|\le h$，$Y=Y(z)$，$R_t=(I+\epsilon B(Y)T)^{-1}$。由 $a_4$ 的单调性，
$$
 \|a_4(Y)\|_T\le\|a_4(z)\|_T,\qquad
 \|Y-z\|_4^4\le72\langle z-Y,a_4(z)-a_4(Y)\rangle
 \le72\epsilon\|a_4(z)\|_T^2 .
$$
第一个不等式由 $z-Y=\epsilon T a_4(Y)$ 代入单调性。第二个用实数 $(x-y)(x^3-y^3)\ge (x-y)^4/4$。因 $a_4(X+t e_0)$ 展开后仅增加至多二次的项，$E\|a_4(z)\|^2$ 一致有界。故
$$
 \left(E\|[B(Y)-B(X)]e_0\|^2\right)^{1/2}\le C(\epsilon^{1/4}+h).
$$
在 $T$ 内积中 $R_t$ 收缩，且谱演算给
$$
 \|(I-R_t)d(X)\|_T^2\le\epsilon\langle Td(X),B(Y)Td(X)\rangle .
$$
右端的期望由 (3) 至多为 $C\epsilon$。对 (5) 中的有限差分沿 $t$ 写成导数平均，得到
$$
 \left\|v-\frac1{2h}\int_{-h}^h R_t q\,dt\right\|_{L^2(\mu\times dx)}
 \le C(\epsilon^{1/4}+h). \tag{7}
$$

关键是 $T R_t=(T^{-1}+\epsilon B(Y))^{-1}$。以 (4) 中的有界向量 $w$ 作对偶并用 Cauchy，
$$
 E\langle Tq,R_tq\rangle\ge
 \frac{(E\langle q,w\rangle)^2}{E\langle w,(T^{-1}+\epsilon B(Y))w\rangle}
 \ge c_0>0 .
$$
分母至多 $.925^{-1}+\epsilon E\|Y\|^2/6$，对所有 $h,\epsilon\in(0,1]$ 有界。这个不等式保留了 $R_t,q,w$ 对同一全场的依赖。由 (2)、(3)、(7)，可先固定充分小且体积无关的 $\epsilon,h$ 使 $F(e_0,v)\ge c_0/2$。最后用 (6) 取充分小且体积无关的 $\eta>0$，标量观测 $X_0-\eta f_{\epsilon,h}$ 的梯度满足
$$
 F(e_0-\eta v,e_0-\eta v)\le-\eta c_0+\eta^2 C_{\epsilon,h}\le-\eta c_0/2,\qquad
 0<M_s(e_0-\eta v)\le(1+\eta\sqrt{C_{\epsilon,h}})^2 .
$$
即得 (1)。

这种反上界只说明单个平均对角元会高估最差即时衰减。它没有裁决固定负质量的全场易感度，也没有排除真正的体积一致正底。全程未运行物理积分或接触确认集。
