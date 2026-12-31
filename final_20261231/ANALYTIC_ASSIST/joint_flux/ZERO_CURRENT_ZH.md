# 零模的不可逆电流本身不能消失

原 M1，$a=.18\sqrt3$，零外场，$0\le\beta=-\tau\le.234$。固定实际截断，$D=1/V$，$L=D\Delta_X+b\cdot\partial$，$q=\int X$，$K=-\Delta$，$G=\langle KX,X\rangle$，$Z=\|X\|^2$。真实稳态的全态密度为 $\rho$，$S_0=\partial_0\log\rho$，即使已知边缘零流 $E[j_0\mid q]=0$，仍有全态电流
$$
 b_0=\beta q-\tfrac1{18}\int X^3+a G,\qquad j_0=b_0-D S_0 .
$$

**结论。** 记 $B=b_0,\ Y=\langle KX,\partial B\rangle$，则在每个固定大盒有无条件的有号公式
$$
 \boxed{\qquad
 E\left[j_0\left(\tfrac12 L B^2+2a D\, Y\right)\right]
 =-\tfrac{2a}{3} D^2 E G  .
 \qquad}                                                     \tag{1}
$$
尤其这个零模电流与一个完全已知的多项式观测有严格负配对。对全质量窗存在体积一致正常数使
$$
 \|j_0\|_{L^2(\mu)}\ge c V^{-3/2}.                             \tag{2}
$$
这直接约束隐藏电流的零模方向，与 [全场持续耗散](HODGE_ZH.md) 的总强度下界不同。右端会趋零。第 3 节给出沿实际路径的等价有号检验，不需要得分。

## 1. 标量自身的反对称部分恰为零

对任意多项式增长、导数同样受控的光滑实函数 $F$，有
$$
 E[j_0 L F(B)]=-2aD E[F'(B)Y] .                                 \tag{3}
$$
先沿零模作分部。由 $E L\partial_0 F(B)=0$，
$$
 E[j_0 L F(B)]= E[B L F(B)]+D E\langle\partial_0 b,\partial F(B)\rangle .
$$
取导数为 $tF'(t)$ 的原函数，稳态链式法则给
$$
 E[B L F(B)]=-D E[F'(B)\|\partial B\|^2].
$$
这里不需要生成元自伴。原模型有
$$
 \partial_0 b=\beta e_0-PX^2/6,\qquad
 \partial B=\partial_0 b+2a KX,\qquad \partial_0\partial B=-X/3.
$$
两式相减即证 (3)。有限盒由 [真实密度尾部](../fixed_test/CONDITIONAL_OBSTRUCTION_ZH.md) 作截断分部合法。

取 $F(B)=B^2/2$，再用 $E[j_0 Y]=E[B Y]+D E\partial_0Y$，其中 $\partial_0 Y=-G/3$，立即得到 (1)。固定盒有正密度和非零物理频率，故 $E G>0$。对充分大盒可取 $EG>.3459$，由 [真实热梯度](../fixed_bias/THERMAL_ZH.md) 保证。

## 2. 统一下界

记 $J=\|j_0\|_2$。由 [零模终端平移](../fixed_test/STEIN_CLOCK_ZH.md)、真实漂移矩和场四阶势的各固定阶矩，对固定 $p<\infty$，
$$
 \|D S_0\|_p\le C_p\sqrt D,\qquad
 \|B\|_p+\|LB\|_p+\|\|\partial B\|\|_p+\|Y\|_p+\|j_0\|_p\le C_p .
$$
这里 $LB=\langle\partial B,b\rangle+D\Delta_X B$，末项为仿射函数，故只要求全场矩，不用未投影的局域六阶矩。写 $B=j_0+D S_0$，由 Hölder 和插值，
$$
 \begin{aligned}
 |E[j_0 B LB]|&\le C\sqrt D\,J+C\|j_0\|_{8/3}^2
                 \le C\sqrt D\,J+C J^{4/3},\\
 D |E[j_0(\|\partial B\|^2+2aY)]|&\le CD J .
 \end{aligned}
$$
插值用 $L^2,L^8$，$3/8=(2/3)/2+(1/3)/8$。代回 (1) 得
$c D^2\le C(\sqrt D\,J+J^{4/3})$。除以 $D^2$ 即证 (2)。

## 3. 原过程的可观测有号配对

令 $C=\tfrac12 L B^2+2aD Y$。对任意同类光滑观测 $\phi$，
$$
 \left.\frac{d}{dt}\right|_{0+} E[q_t\phi(X_0)-q_0\phi(X_t)]
 = E[B\phi-q L\phi]=2 E[j_0\phi] .
$$
这只用了 $E L(q\phi)=0$ 和零模分部。因此
$$
 \boxed{\quad
 \left.\frac{d}{dt}\right|_{0+} E[q_t C(X_0)-q_0 C(X_t)]
 =-\tfrac{4a}{3V^2} E G<0 .
 \quad}                                                      \tag{4}
$$
$C$ 完全由当前完整场、原漂移和已知扩散系数构成，没有逆过程或密度估计。它一般不是冻结相机可读的观测。式 (4) 是零时右导数，不能直接外推到预定非零帧距、长时积分或 $E[j_0\psi\mid q]$ 的符号。无新模型积分、无确认集访问。

同目录 check_zero_current.py 核对投影多项式的导数、扩散项、插值指数及配对系数。
