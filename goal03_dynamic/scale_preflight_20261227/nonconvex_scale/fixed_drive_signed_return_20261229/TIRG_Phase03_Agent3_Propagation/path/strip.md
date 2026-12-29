# 把反对称 Sylvester 回代化成一条带状积分

本节直接承接 [4336666](https://github.com/starpacker/TIRG/commit/4336666759234e5772e11da8b94cc2ae9e416bf5) 的 tirg_actual_A_tensor_skew_sylvester。沿用原物理模型、原四正时距。给出另一套**数学权重**，其边界归一化保留真实 $f''(0)$，能把四个大系数先精确合并。只需一次主动变分，时间微分可以只作用在初始多项式上。没有引入新的测量值。下文的 $\lambda=50$ 与 tangent.md 的 $\omega=50$ 对应的权重不同，不能移用后者的参考中心。

## 1. 从局部反对称源到双时间

记 $\mathcal S_g(y,z)=\Re\langle y,S_g z\rangle_\mu$，$W_g=W-gB_1$ 为协作包的梯度算子，
$$
 Y(x)=e^{-xW_g} D\bar F,\quad Z(y)=e^{-yW_g}D G .
$$
一形式复内积第一槽共轭。$S_0=0$，一、二阶源分别由
$$
 \mathcal S_j(u,v)=\Re\mu\left[
 \mathcal P_{\rm sol}(s_{j-1}V)\cdot
 ((D\bar u)\cdot v-\bar u\cdot Dv)
 +s_{j-1}\bar u\cdot(DV-DV^\top)v\right],\quad s_0=1,\ s_1=s
$$
给出。$\mathcal P_{\rm sol}$ 是真实 $\mu$ 下的无散正交投影。以下公式可以只在 $[g^2]$ 层理解，所需是 $\mathcal S_2(Y_0,Z_0)+\mathcal S_1(Y_1,Z_0)+\mathcal S_1(Y_0,Z_1)$。所涉及的被动臂带非零电荷，长时间收敛与分部积分沿用协作包有限盒论证。

取协作包的 $Q_g W_g-W_g^* Q_g=K_g$。在单个时间的反序差式中代入
$K_g=\int_0^\infty T_g(s)^*S_g T_g(s)ds$，再置 $x=s+t-u,\ y=s+u$，$s\ge0,\ 0\le u\le t$，Jacobian 绝对值为 2。于是
$$
 f(t)=-[g^2]\int_{x,y\ge0}1_{\{|x-y|\le t\le x+y\}}\mathcal S_g(Y(x),Z(y))\,dxdy,\quad
 f''(0)=2[g^2]\mathcal S_g(Y(0),Z(0)).
$$
第二式也可直接由 $Q_gW_g^2-(W_g^*)^2Q_g=S_g$ 得到。特别地，若 $k(v)=\sum_{n=1}^4 w_n1_{\{|v|\le nh\}}/h^2$，整条组合的积分核就是 $k(x-y)-k(x+y)$，无需四次单独估计。

## 2. 选取恰可转移两次微分的权重

令 $z=\lambda h$，$n=1,\ldots,4$。对 $w_n$ 解下面四个实线性条件，所有和均对 $n$：
$$
 \sum w_n(\cosh nz-1)=z^2,\quad
 \sum w_n\sinh nz=0,\quad
 \sum n w_n\cosh nz=0,\quad
 \sum n w_n\sinh nz=2z.
$$
令 $D_\lambda=\partial_t^2-\lambda^2$，
$$
 \Phi(x)=\frac{zx\sinh(zx)-2\cosh(zx)+2}{2z^4},\qquad
 H(t)=h^2\sum_n w_n\Phi((n-|t|/h)_+).
$$
则 $D_\lambda^2 H=k$ 分布成立。事实上 $\Phi$ 在零点到三阶都为零，$(\partial_x^2-z^2)^2\Phi=1$。四条件分别合并为
$$
 H(0)=H'(0)=H'''(0)=0,\qquad H''(0)=1 .
$$
偶延拓故无额外原子项。令 $H_D(x,y)=H(x-y)-H(x+y)$。对 $\lambda=30,50,70,100$，filter.py 在有理区间上核对系数矩阵可逆、$H\ge0$ 且 $\int_0^\infty H<.837 h^3$。在 $\lambda=50$ 时，
$$
 w\simeq(-8.844664,\ 9.666377,\ -4.710138,\ .910914),
 \quad \sum|w_n|<24.133,\qquad \int_0^\infty H<.835 h^3.
$$

证明核非负时，令 $v=t/h$。在 $0\le v\le1$，由初值
$H/h^2=v\sinh(zv)/(2z)+(\sum w_n)\Phi(v)$。$\sum w_n>-4$，而 $\Phi(v)=\sum_{m\ge0}(m+1)z^{2m}v^{2m+4}/(2m+4)! \le v^4/12$，首项之后比率小于 $1/2$。在 $3\le v\le4$ 用 $w_4>0$。中间两段对 $\Phi$ 保留 $m=0,\dots,8$，取 Bernstein 系数最小值后扣掉所有首个遗漏项绝对上端的两倍。$zv\le1.6$ 保证尾界。质量由 $\int H/h^3=\sum n w_n/z^4$ 得到，积分取正半轴。区间计算只用有理数，双曲函数从正级数前 50 个幂次及余量得到。

## 3. 精确提取边界，保留有号误差

记 $A(x)=D_\lambda Y(x), B(y)=D_\lambda Z(y)$，这里的 $A,B$ 仅指两条时间函数。则
$$
\begin{aligned}
 f''(0)-\sum_n w_n f(nh)/h^2
 =[g^2]\Big\{&
 \iint_{\mathbb R_+^2} H_D(x,y)\mathcal S_g(A(x),B(y))\,dxdy\\
 &-2\int_0^\infty H(x)[\mathcal S_g(A'(x),Z(0))+
                     \mathcal S_g(Y(0),B'(x))]\,dx\Big\}.
\end{aligned}                                                     \tag{1}
$$
证明把 $k(x-y)-k(x+y)=D_{\lambda,x}D_{\lambda,y}H_D$ 先对 $x$ 再对 $y$ 积分分部。$H_D$ 在两根轴为零，法向内导数为 $-2H'$，混合导数为 $-2H''(0)=-2$。后者乘局部源正好消去曲率。其余边界各有 $+2H'$，用 $H(0)=0$ 再积分一次即得。无穷远以指数衰减截断再取极限。$A(x)$ 可直接写成 $T_g(x)(W_g^2-\lambda^2)D\bar F$，$A'$ 多乘 $-W_g$，右臂同理。故不必对数值轨迹作时间差分。初值只需常数和一次主动项，真实一次主动误差可用 tangent.md 第 1 节。对带空间导数的 area 配对还需要控制导数，不能把其范数直接换成一形式范数。

对两个独立指数输入，strip_check.py 用 52 位数值积分交叉核对 (1) 的符号和系数，共 20 组，含同速与 $\lambda$ 共振。这是自检，严格正核常数来自 filter.py。

## 4. 在原帧距的定量条件

设 $U$ 为 (1) 方括号内两项**相加后**二阶系数在 $[0,4h]$ 的绝对上界，令 $M$ 上包
$$
 \sup_{|v|\le4h}\int_{\max(0,-v)}^\infty
 |[g^2]\mathcal S_g(A(u+v),B(u))|\,du
$$
和
$\sup_{0\le v\le4h}\int_0^v |[g^2]\mathcal S_g(A(v-u),B(u))|du$
按权 $2/3,1/3$ 的加权平均。则 (1) 右端至多 $.835h^3(3M+2U)$，来自两条正负差线及一条和线。因此在 $\lambda=50$，若
$$
 1.5 M+U\le 18\,000\,000 ,
$$
就有 $\max_n |f(nh)|>4.9\,10^{-8}$，使用 gap/density.md 的 1.999。还可先合并两条差线与和线再取绝对值。**这个末端条件尚未在真实模型上验证。** 它没有二阶密度、二阶主动传播或未控制的四时距系数放大，但仍需定价一阶传播与真实投影后的局部源。
