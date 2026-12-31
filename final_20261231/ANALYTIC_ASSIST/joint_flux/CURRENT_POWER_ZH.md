# 用零模方向的对易子加强电流下界

同 [零模有号式](ZERO_CURRENT_ZH.md) 的原 M1 和记号。$B=b_0,\ h=\partial B,\ h_*=\partial_0 b=h-2aKX,\ Y=\langle KX,h\rangle$。$D=1/V$，$J=\|j_0\|_2$。以下无条件、对所有充分大的盒和 $\beta=-\tau\in[0,.234]$ 一致有
$$
 \boxed{\qquad J\ \ge\ c D^{85/72} .\qquad}                  \tag{1}
$$
这是对原 $D^{3/2}$ 下界的幂次改进。在任何 $|EY|$ 有严格正下界的子列，还有
$$
 J\ \ge\ c' D^{85/108}.                                       \tag{2}
$$
后者中 $EY=2aE\|KX\|^2-E\langle X^2,KX\rangle/6$ 可由静态三阶矩检验，目前没有确定它在两个深负点是否远离零。

## 1. 对易子的弱形式

由 $\partial_0 L F=L\partial_0 F+\langle h_*,\partial F\rangle$，沿零模分部并使用 $E L(B F)=0$，对任意多项式 F 有
$$
 E[F LB]=-E[j_0 L F]+D E\langle h_*-2h,\partial F\rangle.       \tag{3}
$$
由 [零模有号式](ZERO_CURRENT_ZH.md) 式 (1)、(3)，
$$
 E[j_0 LB]=-2aD E Y,\qquad
 E[j_0(B LB+D\|h\|^2+2a D Y)]=-\tfrac{2a}3 D^2 E G .           \tag{4}
$$
$G=\int|\nabla X|^2$，有 $EG>.3459$。需要控制 (4) 中与电流相乘的同态量 B 和 LB，不能当成独立随机变量分开。

## 2. 导数的粗体积幂

记 $\alpha=13/36$。对任意固定 $p<\infty$，用状态 $L^p$ 范数，向量内部取欧氏范数，
$$
 \|LB\|_p+\|h\|_p+\|h_*\|_p+\|Y\|_p\le C_p,\qquad
 \|\partial LB\|_p+\|L^2 B\|_p\le C_p D^{-\alpha}.               \tag{5}
$$
第一式见前文。为证第二式，由 [局部内缩](../fixed_local/DILATION_ZH.md) 式 (1) 的确定性估计与 $PX^3$ 的全场二范数的所有状态矩，得到
$$
 \big\|\|X\|_\infty\big\|_p\le C_p R^{13/24}=C_p D^{-\alpha/2}.
$$
空间一阶导数用带限 Bernstein 界同阶。由实际多项式漂移公式，$\|Db\|_{\rm op}\le C(1+\|X\|_\infty^2)$，$\|Dh\|_{\rm op}\le C(1+\|X\|_\infty)$。又 $D\Delta_X B$ 为仿射函数，梯度一致有界。于是
$$
 \partial LB=(Db)^T h+(Dh)^T b+\partial(D\Delta_X B)
$$
满足 (5)。$L^2 B$ 的公式为
$$
 L^2 B=\langle Lh,b\rangle+\langle h,L b\rangle
        +2D\, Dh:Db+L(D\Delta_X B).
$$
$L b=Db\,b+D\Delta_X b$，$L h=Dh\, b+D\Delta_X h$。两个场拉普拉斯乘 D 后至多仿射，且 $DN$ 有界。交叉项可用 $D\|Dh\|_{\rm HS}\|Db\|_{\rm HS}$ 支付。这里不能把两个算子范数的幂相乘。应使用实际 $D\|Db\|_{\rm HS}^2\le C(1+\int X^4)$ 和 $D\|Dh\|_{\rm HS}^2\le C(1+\int X^2)$，由逐基向量求和、P 二范数收缩与 $\sum_i e_i^2=N$、$\sum_i|\nabla e_i|^2=\operatorname{tr}K$ 得到。这证明 (5)。

## 3. 一次和三次测试

在 (3) 先取 $F=LB$，则 (5) 给
$$
 \|LB\|_2^2\le C D^{-\alpha}(J+D).
$$
由 (4) 第一式，若 $|EY|$ 远离零，则 $c D^{2+\alpha}\le J^2(J+D)$。因为 $\alpha<1$，大盒上必有 $J>D$，从而得到 (2)。

为证无条件 (1)，只须处理 $J\le D^{1+\alpha/2}$。记 $M=\|B LB\|_2$。在 (3) 取 $F=B^2 LB$，
$$
 \begin{aligned}
 L F &= B^2 L^2 B+2B(LB)^2+2D\|h\|^2 LB+4D B\langle h,\partial LB\rangle,\\
 \partial F &=2B(LB)h+B^2\partial LB.
 \end{aligned}
$$
以下用 $W$ 统称具有全部固定阶一致矩的非负因子，不同处可以不同。由 (5)，
$$
 M^2\le C E\{|j_0|W[D^{-\alpha}B^2+|B|+D+D^{1-\alpha}|B|]\}
           +CD M + C D^{1-\alpha}E[W B^2].                     \tag{6}
$$
$B=j_0+D S_0$，由真实终端平移 $\|D S_0\|_p\le C_p\sqrt D$。任意上述 W 都满足
$$
 E[W j_0^2]\le C J^{7/4},\qquad E[W B^2]\le C(D+J^{7/4})\le C D.
$$
第一式将 $|j_0|^{7/4}$ 放在 $L^{8/7}$，其余放在 $L^8$。这里 $j_0$ 各固定阶矩有一致上界。再用二次展开与 Cauchy 即有
$$
 E[|j_0|W B^2]\le C(J^{7/4}+JD),\qquad
 E[|j_0|W |B|]\le C(J^{7/4}+J\sqrt D).
$$
代回 (6) 并吸收 $CDM$，注意 $(1+\alpha/2)7/4>2$ 且 $1+\alpha/2+1/2>2-\alpha$，得到 $M^2\le C D^{2-\alpha}$。现在 (4) 第二式迫使
$$
 c D^2\le J(M+C D)\le C J D^{1-\alpha/2} .
$$
故 $J\ge c D^{1+\alpha/2}$，即 (1)。

这些是全态电流零模分量的必要强度，尚未给出它与真实 Poisson 解的配对符号。无新增物理积分或确认集访问。同目录 check_current_power.py 复核指数与吸收条件。
