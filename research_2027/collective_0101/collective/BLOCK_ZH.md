# 同时删除整个红外块后的原模型有号界

零外场，三维 M1，固定 $a=.18\sqrt3$，$0\le\beta=-\tau\le.234$，$D=R^{-3}=1/V$，原物理球 $|k|\le1$，空间 Haar 平均。记 $K=-\Delta$，$P$ 是原球投影，
$$
 b(X)=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2.
$$
所有期望均取原稳态 $\mu$，除非另指初态。本文对 [R162 的集体问题](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_162_COLLECTIVE_STATIONARY_CANCELLATION_AUDIT/REPORT.md) 同时删除一整组波数。证明使用全振幅割线，允许低频轮廓与真实场相互依赖。

## 1. 结论和实际可测的剩余项

任取 $0\le\kappa\le .01$，在 $|k|\le\kappa$ 内选任一包含零且共轭闭合的频率集合，$L$ 为其实正交投影，$n=\mathrm{rank}(L)$。可取整个球，固定正 $\kappa$ 时 $n$ 与 $V$ 同阶。写
$$
 z=LX,\quad Y=X-z,\quad U=P_{|k|\le3\kappa}Y,\quad
 S_L=E\|z-Ez\|^2 .
$$
对实数 $c$ 定义下面两个**只读剩余场**的量
$$
 \begin{split}
 \Xi_c &=L b(c+Y)-E L b(c+Y),\\
 W_c&=P_{0<|k|\le2\kappa}(Y^2+cY/2-6aKY)
       -\tfrac32 P_{|k|\le2\kappa}(U^2).
 \end{split}                                                       \tag{1}
$$
$\Xi_c$ 是在被删块只放一个常数后得到的真实低频力涨落。$W_c$ 由剩余场的差频、主动曲率、以及靠近被删块的频率共同组成。记 $t_-=\max(0,-t)$。

**定理。** 充分大盒存在统一的 $C<\infty,\delta>0$，使
$$
 \boxed{\quad V S_L\le C\left[n+V\sup_{|c|\le5}
    E\left(\|\Xi_c\|^2+\|(W_c+\delta)_-\|^2\right)\right].\quad}    \tag{2}
$$
常数独立于删去的模式数、几何、质量和体积。上确界可换成下面证明给定的一个确定性 $c$。$W_c$ 可加任意在 $|k|\le 2\kappa$ 上投影为零的实函数再取负部。另有更精确、同时保留力与势的[有号变分式](#4-实际稳态的有号界)式 (10)。

例如在零模和所有第一壳同时删除时 $n=7$。若 $V S_L$ 发散，则**只涉及这七个坐标的任意内部协同都不够**。其余场必须产生超热尺度的力涨落或足够负的相关势。特别是不能再把同壳的正交相位或零模当作外加输入。若 $n$ 增长，(2) 直接约束的是每个模式的平均易感度 $V S_L/n$。不能仅凭某个固定物理球的这个平均量有界推断低频峰不存在。

## 2. 删除整个块后的真实热下界

置 $Z=\|X\|^2$，$\ell=(Z+3\|Y\|^2)/24-\beta$。对任一完整初态和一致充分大的盒长及物理时长，有
$$
 E_x\fint_0^T(Z_s+3\|Y_s\|^2)\,ds>24\beta+.004 .                   \tag{3}
$$
引用冻结 [SECANT 第 2 节](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_normal/SECANT_ZH.md) 的任意初态时间平均证明和 [整数脚本](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_normal/check_secant.py)。这里删去的可以是正体积频带，故需另核对删带损失。

沿反例序列 $R,T\to\infty$，舍去首个单位时间。记极限均方减 $6\beta$ 为 $r$，则 $1.04\le r\le4.216$。以上界用违反 (3) 与 $\|Y\|^2\ge0$，下界见该篇。只对 $|k|>.01$ 做同一得分配方，其能量至多为 $\|Y\|^2$。按半径取整壳，所以原各向求和仍成立。原式 (6) 给出的积分下界仅须去掉 $[0,.01]$，积分中每个频率的系数不超过 $6/r<6$。故 $r+3\langle\|Y\|^2\rangle$ 至少为
$$
      4.218456-18(4\pi/3)(.01)^3>4.216 .
$$
与违反 (3) 矛盾。整个证明未投影或替换实际动力学。

如同 SECANT 第 3 节，取统一充分大的固定 $T$ 后取充分大盒。定义
$$
 H(x)=\tfrac14+\int_0^T E_x\exp\left(-2\int_0^t\ell(X_r)dr\right)dt .
$$
有
$$
 1/4\le H\le C_H,\quad \|\partial H\|\le C,\quad
 (\mathcal L-2\ell)H\le-1/3,\qquad |\mathcal L H|\le C(1+Z).         \tag{4}
$$
具体地，(3) 中被积量为权在 1 和 4 间的平方范数。其均方根由原场共同度量对 Brownian 的 Cameron–Martin 平移有 $C_T/\sqrt V$ 一致 Lipschitz 界。由 Gaussian 方差及集中，概率除去 $e^{-c_T V}$ 后该均方超过 $24\beta+.002$。因此 $E_x\exp(-2\int_0^T\ell)\le1/2$。$(\mathcal L-2\ell)H$ 等于这个期望减 $1+\ell/2$。又 $\|\partial\ell\|\le C\sqrt{\ell+\beta}$，固定时长流导数一致有界，同篇求导和停时论证照用。

取 $c=E[H q]/EH$，$q=\int X$。由平移不变性 $E[H(z-c)]=0$，因为 $L$ 与空间平移对易，$H$ 平移不变。为核实 $|c|\le5$，由 $N/V\le5$、$N$ 是原球实维数，空间分部和 Young 给
$$
 \mathcal L Z/2\le 5+.234Z-(1/18-a^2/72)Z^2 .
$$
这里 $a\int X|\nabla X|^2=(a/2)\int X^2KX\le 4.5\|\nabla X\|^2+(a^2/72)\int X^4$。对 $F=\exp(.1VZ)$，$\mathcal LF/(.2VF)=\mathcal L Z/2+.2Z$ 在 $Z\ge20$ 时小于 $-.01 Z^2$，其余处上界为 14。用 $F$ 的单调凹有界截断再令截断增大，得 $E[Z^2;Z\ge21]\le1400 e^{-.1V}$。故 $|c|\le\sqrt{21}+o(1)<5$，只用 (4) 的统一上下界。这个 $c$ 用于证明，式 (2) 可不读取 $q$。

## 3. 同时保留所有模式的割线配方

对任意真实剩余场 $Y$，任意实 $x$ 在 $L$ 的值域，以下令 $z=c+x$，$X=Y+z$，$r^2=\|x\|^2$，$m_x=\int x$，$F_x=x^2+3cx/2$。逐态恒等式
$$
 \begin{split}
 R_c(x)&=\int x^2(z^2+zc+c^2)-\tfrac34 r^2\|z\|^2\\
       &=\operatorname{Var}_{dy}(F_x)+(r^2/2+3cm_x/2)^2\ge0.        \tag{5}
 \end{split}
$$
$\operatorname{Var}_{dy}$ 用空间 Haar 平均。这一步避免逐模式相加时放大常数。定义
$$
 M_c=P_{0<|k|\le2\kappa}(Y^2+2cY-6aKY),\qquad
 \mathcal G_c(x,Y)=\langle x,\Xi_c\rangle-9\|\nabla x\|^2-R_c(x)/18
   -\tfrac16\int(M_c x^2+U x^3)+\tfrac a2\int x^2 Kx .             \tag{6}
$$
则
$$
 \langle x,L b(X)\rangle
   =-\ell(X)r^2+\mathcal G_c(x,Y)+\langle x, E Lb(c+Y)\rangle .    \tag{7}
$$
确实，三次割线中除 (5) 外为 $3Y^2+3Y(z+c)$，$\int zY=0$。主动项用 $2\int x\nabla Y\cdot\nabla x=\int x^2 KY$ 和 $2\int x|\nabla x|^2=\int x^2 Kx$。傅里叶支撑使 $x^2,x^3$ 分别只读至 $2\kappa,3\kappa$，无锋面误差。

令 $F_x^0=F_x-\int F_x$，则 $\int U x^3=\int U x F_x^0-(3c/2)\int U x^2$，因为 $U\perp x$。于是
$$
 -\tfrac16\int UxF_x^0\le \|F_x^0\|^2/36+\tfrac14\int U^2x^2 .
$$
另有
$$
 \tfrac a2\int x^2Kx
 =\tfrac a2\int F_x^0 Kx-\tfrac{3ac}4\|\nabla x\|^2
 \le\|F_x^0\|^2/72+2\|\nabla x\|^2 ,
$$
因 $\|Kx\|\le\|\nabla x\|$ 且 $9a^2/2+15a/4<2$。代入 (6) 得同时消掉全部内部立方及主动增益的有号上包
$$
 \mathcal G_c(x,Y)\le \langle x,\Xi_c\rangle
       -7\|\nabla x\|^2-R_c(x)/72-\tfrac16\int W_c x^2 .             \tag{8}
$$
实际力和差频势仍可共同放大，尚未对它们作独立性假设。

## 4. 实际稳态的有号界

取 $\delta=1/(12 C_H)$，定义
$$
 \mathcal J_c(Y)=\sup_{x=Lx}\{\mathcal G_c(x,Y)-\delta\|x\|^2\}\ge0. \tag{9}
$$
只对有限维实空间作代数优化。由最高次项 $-\int x^4/18+\|x\|^4/24\le-\|x\|^4/72$，上确界有限可达。$\Xi_c$ 中的期望取真实剩余场边缘，所有逐态项可同时评估。

用真稳态生成元作用于 $H\|z-c\|^2$，令 $x=z-c$。由 (7) 和 $E Hx=0$，
$$
 0=E\left[((\mathcal L-2\ell)H)\|x\|^2+2H\mathcal G_c(x,Y)
                   +2DnH+4D\langle x,\partial H\rangle\right].
$$
最后的共用噪声修正由统一稳态二矩和 (4) 为 $O(D)$。在 (9) 取**实际** $x$，再用 (4) 得
$$
 \boxed{\quad S_L\le E\|z-c\|^2\le C\left(Dn+E\mathcal J_c(Y)\right).\quad} \tag{10}
$$
这一步把整块低频状态都从右侧的随机量中删去。$\mathcal J_c$ 中的 $x$ 是同一个试探向量，不能在不同项中分别选择有利方向来声称真实放大。

由 (5) 的直接展开和 Cauchy，写 $v=\|x\|_4^2$，则
$$
 R_c(x)\ge v^2/4-(9/2)|c|rv\ge v^2/8-41c^2r^2 .
$$
故存在统一 $t>0$ 使 $R_c(x)/72\ge t v^2-\delta r^2/4$，只需先用 $R_c\ge0$ 对上一式乘足够小的系数。另一方面 $-\int W_c x^2/6\le \delta r^2/6+\|(W_c+\delta)_-\|v/6$。代回 (8) 并分别在 $r,v$ 上配方得到
$$
 \mathcal J_c(Y)\le C\left(\|\Xi_c\|^2+\|(W_c+\delta)_-\|^2\right).
$$
结合 (10) 即证 (2)。若给定剩余场满足
$$
 \lambda_{\min}\big(L(7K+W_c/6)L\big|_{\mathrm{ran} L}\big)\ge-\delta/2 ,
$$
则 (8) 直接给 $\mathcal J_c(Y)\le \|\Xi_c\|^2/(2\delta)$，无需用负部上包。

## 5. 结果边界

式 (10) 可以排除“仅靠被删的一整组低频彼此作用，剩余场连同其差频势完全在热尺度内”的发散机制。对任意 $n=O(1)$ 它还给出统一的有限块缺口。对 $n$ 增大时只能直接控制总和，右端的 $Dn$ 正是低频直接噪声的总输入尺度。$\mathcal J_c$ 是上包，允许所有真实低频向量也允许并未实际发生的向量。它本身大不能用于反推真实临界。到此尚未判定剩余场能否产生右端所需量级并在同一真实状态抵消回复，两个深负质量点仍未裁决。
