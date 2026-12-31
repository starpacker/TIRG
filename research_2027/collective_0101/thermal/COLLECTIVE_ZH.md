# 原全场集体反馈的有限时检验，消去末窗内任意随状态变化的响应

零场 M1，$a=.18\sqrt3$，$0\le\beta\le.234$，物理尖球和时钟均不变。记 $D=V^{-1}$，$K=-\Delta$，$P$ 为球投影，$\mathcal L$ 为标量生成元，$P_t$ 为原半群，$\mu$ 为实际稳态，
$$
 dX=b(X)dt+\sqrt{2D}\,dW,\qquad
 b=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2,\qquad J=Db .
$$
本文直接处理所有频率和状态依赖的集体向量。[R161](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_161_ADAPTIVE_IR_ENERGY_NECESSITY/REPORT.md) 的确定低频平均方向与 [R164](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_164_POSTERIOR_JOINT_FIELD_GRADIENT_THERMAL_MATRIX/REPORT.md) 的局部条件热矩阵都没有锁定随场变化的整组响应。这里把这一响应在一段真实热历史上的变动消去，只留下作用于**给定起点后一条确定空间向量**的矩阵。全频率参加同一次求逆。起点仍可不利，故判据尚非深质量排除结论。

## 1. 可直接使用的全频率矩阵

固定 $.0648<s<1/4$，$G=I-sK$，工作在实 Fourier 空间，用 $G^{1/2}$ 化为欧氏坐标。定义真正的对称矩阵
$$
 B(X)=\beta I-\operatorname{sym}\big(G^{1/2}J(X)^\top G^{-1/2}\big).
$$
由 [R153 式 (1)](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md) 的逐态配方，$B\succeq0$。这里保留原 $B$，因而主动项和三次力的交叉符号没有被逐坐标丢掉。

设 $g_0=1-.065$，选固定物理时长 $h>0$，使
$$
 \kappa=\frac{g_0}{2\int_0^h e^{2\beta t}dt}>\beta .
$$
例如 $h=1$ 在全窗成立。定义从完整初态 $x$ 出发的矩阵
$$
 A^{(0)}_h(x)=\kappa E_x\big[(B(X_h)+(\kappa-\beta)I)^{-1}\big].          \tag{1}
$$
对任何单位实 Fourier 读出 $f$，$\chi_f=V\operatorname{Var}_\mu f$，有
$$
 \boxed{\qquad
 \operatorname*{ess\,sup}_{x\sim\mu}
         \lambda_{\max}(A^{(0)}_h(x))
 \ \ge\ 1-\frac1{(1-s)(\kappa-\beta)\chi_f} .\qquad}                \tag{2}
$$
更强的 $A_h\preceq A^{(0)}_h$ 见第 3 节，它也满足 (2)。若任一矩阵的一致上界严格小于 1，则原全梯度有体积一致衰减率，所有方向的归一涨落均有界。若有实际发散，则每个上述固定 $h$ 都要求在某些初态达到 $1-o(1)$。这允许任意集体空间轮廓，但轮廓在给定 $x$ 后先选取，不能依赖后来才发生的同段热噪声。

矩阵 (1) 的非交换顺序不可改为先求平均后求逆。即使只有一个标量，$B$ 的均值大于 $\beta$ 也不能保证 (1) 小于 1。

## 2. 末窗热导数支付状态自选的代价

取任意光滑向量函数 $u$，令 $F=u(X_h)$。在给定 $x$ 后的原 Wiener 空间，$\partial_W$ 为对整段噪声的 Cameron–Martin 导数。实际切向 $\mathcal J_{h,r}$ 按前向演化。R153 在参数 $.065$ 的对偶度量给
$\|\mathcal J_{h,r}\|^2\le e^{2\beta(h-r)}/g_0$。于是逐路径有
$$
 \|\partial_W F\|_{\rm HS}^2
 =2D\int_0^h\|\partial_X u(X_h)\mathcal J_{h,r}\|_{\rm HS}^2dr
 \le (D/\kappa)\|\partial_X u(X_h)\|_{\rm HS}^2.                    \tag{3}
$$
此处导数取在全状态，$u$ 已在欧氏坐标下。先取有界导数再闭包，或对有限时原流用截断和二次变分矩界。

写 $C=B(X_h)+(\kappa-\beta)I$。条件 Gaussian 方差不等式给
$$
 E_x\left[D\|\partial_X u(X_h)\|^2+
      F^\top(B(X_h)-\beta I)F\right]
 \ge E_x F^\top C F-\kappa |E_x F|^2 .                              \tag{4}
$$
对右端任一常向量 $v$ 用 $C$ 和 $C^{-1}$ 作 Cauchy，得
$$
 \kappa|v^\top E_x F|^2\le (v^\top A^{(0)}_h(x)v) E_x F^\top C F .
$$
若 $\lambda_{\max}\le1-\epsilon$，(4) 右边至少为
$\epsilon(\kappa-\beta)E_x|F|^2$。该结论允许 $F$ 依赖后来整段噪声，只在 (3) 中使用了末态函数的性质。

令 $u_t=G^{1/2}\partial P_t f$。对上式按 $x\sim\mu$ 平均，由原不变性和梯度演化，
$$
 -\frac12\frac d{dt} E_\mu|u_t|^2
 = E_\mu\left[D\|\partial_X u_t\|^2+
           u_t^\top(B-\beta I)u_t\right]
 \ge \epsilon(\kappa-\beta) E_\mu |u_t|^2 .
$$
固定盒可先取每个有限时段。$E_\mu|u_0|^2\le1$，而
$2\int_0^\infty E_\mu|u_t|^2dt\ge(1-s)\chi_f$ 由原平稳扩散方差公式得到。积分即证 (2)，若上确界不小于 1 则 (2) 自动成立。对一般读出只需将 (2) 中的分子 1 换成 $E_\mu\|G^{1/2}\partial f\|^2$。

## 3. 保留所有噪声次数的更强检验

固定 $x$，$\mathcal N$ 为末窗 Wiener 空间的非负次数算子，$\Pi$ 为常向量子空间的正交投影。令 $i$ 为确定空间向量到常函数的等距嵌入，$i^*F=E_x F$。定义
$$
 \begin{split}
 L &= C+\kappa (\mathcal N-I+\Pi),\\
 A_h(x)&=\kappa i^*L^{-1}i.
 \end{split}                                                       \tag{5}
$$
条件空间只对从 $x$ 运行的这段长 $h$ 的 Brownian 运动积分。$\mathcal N$ 与 $C$ 一般不对易。具体地，在任意正交 Gaussian 坐标的 Hermite 展开中，$\mathcal N$ 在总次数 $j$ 上乘 $j$，正交性及归一 Hermite 导数公式给
$\langle F,\mathcal N F\rangle=E_x\|\partial_W F\|^2$。先取有限柱多项式再按梯度范数闭包。$\mathcal N-I+\Pi$ 在零次和一次上为零，其余次数的系数是 $j-1$。故 $L$ 是两个非负闭二次型之和，定义域交集包含全部柱多项式，且 $L\succeq C\succeq(\kappa-\beta)I$。固定盒有限时长的矩界保证柱多项式在势能型域中。也可把 (5) 通过可分型域的变分上确界定义。

现在 (4) 右边可强化为
$$
 \langle F,L F\rangle-\kappa|E_x F|^2 .                            \tag{6}
$$
同一个 Cauchy 证明给出 (2) 对 $A_h$ 成立。由逆序 $A_h\preceq A^{(0)}_h$。实际上的最小常数满足
$$
 v^\top A_h v=\sup_{F\ne0}
 \frac{\kappa |v^\top E_x F|^2}{\langle F,L F\rangle} .
$$
因此即便使用任意路径函数使费用最小，(5) 也已完成这一无穷维方向选择。它没有把次数按有限阶截断，也没有假设原物理场是 Gaussian。

可用一个范数收敛的级数从上方复核 (5)。设 $L_0=C+\kappa\mathcal N$，
$T=\kappa L_0^{-1/2}(I-\Pi)L_0^{-1/2}$。由
$L_0\succeq(\kappa-\beta)I+\kappa(I-\Pi)$，
$$
 0\preceq T\preceq r I,\qquad r=\frac{\kappa}{2\kappa-\beta}<1 .
$$
故
$$
 A_h=\kappa i^*L_0^{-1/2}\left(\sum_{j=0}^{m}T^j\right)L_0^{-1/2}i+E_m,
 \qquad 0\preceq E_m\preceq
 \frac{\kappa}{\kappa-\beta}\frac{r^{m+1}}{1-r}I .                    \tag{7}
$$
各项无需真正求平方根，可按 $L_0^{-1}[(I-\Pi)L_0^{-1}]^j$ 乘 $\kappa^j$ 计算。为说明关于 $x$ 的可测性，可先将 $C$ 的大特征值在整数高度截断。截断后 $L_0^{-1}$ 由有界乘子及固定次数算子的逆的收敛级数表示，例如从大于乘子上界的常数起作预条件。去掉截断时用单调二次型的强预解收敛。也能直接由变分最小化证明，截断问题的极小者有一致型范数界，取弱子列后逐个固定截断高度用下半连续性，再令高度增加即可。这些均在给定 $x$ 后实施。

## 4. 能证什么，不能证什么

(1) 只用实际有限时转移中的全矩阵静态逆。(5) 还记住整段噪声如何生成同一个矩阵。它们都不要求深负质量下预设稳态长时衰减、候选临界指数或一个低频分块。$A_h$ 和 $A^{(0)}_h$ 中最不利空间向量可以是多个频率的任意组合，向量与后续噪声的适应已计价。仍未证明原 $\beta=.15625,.234$ 的矩阵上确界能一致低于 1。上确界若达到 1 也不能反推临界，因为 (3) 曾上包真实切向，且允许了超出真实末态梯度的方向。式 (7) 只控制预解计算本身的级数余项，不是整个物理结论的误差棒。

## 5. 原模型的短窗反例与多步替代

不能企图把 $h$ 缩到任意小来获得统一符号。对两个深候选 $\beta=5/32,117/500$，$0<h\le.1$ 时，即便 (5) 的上确界也严格大于 1。确实，从原方程的确定初态 $X_0=0$ 出发，$N$ 为保留实坐标数。对非线性项使用
$$
 a\int X|\nabla X|^2=\tfrac a2\int X^2 KX
 \le 4.5\|\nabla X\|^2+\tfrac{a^2}{72}\int X^4 .
$$
故
$$
 E_0\|X_h\|^2\le 2ND\int_0^h e^{2\beta r}dr
 \le \frac{.84}{1-.0468}<6\cdot\frac5{32}\le 6\beta
$$
对充分大盒成立，因 $ND\to4\pi/3<4.2$。对 (5) 的变分式取 $v=F=e_0$，即确定常量单位空间方向，主动项在此对角为零，给出
$$
 e_0^\top A_h(0)e_0\ge
 \frac{\kappa}{\kappa-\beta+E_0\|X_h\|^2/6}>1 .
$$
同一严格不等式在初态的一个开球内成立，用上述径向估计加上 $e^{2\beta h}\|x\|^2$ 即可。该开球在真实有限盒不变律下有正概率，因加性满秩噪声可跟随任意平滑受控路径。该反例只排除短窗的全起点充分条件，原稳态未被替代为零初态。

可以连续对多个原转移消去方向。令 $B_0=B-\beta I$。选 $h_j>0,c_j>0$，$t_j=\sum_{i<j}h_i$，$j=0,\ldots,m-1$，令
$$
 \sum_j c_j e^{2\beta t_j}/g_0\le 1,\qquad
 k_j= c_j g_0/(2\int_0^{h_j}e^{2\beta r}dr),\qquad
 B_{j+1}(x)=\left(E_x[(k_j I+B_j(X_{h_j}))^{-1}]\right)^{-1}-k_j I .    \tag{8}
$$
实际仅要求每步 $k_j I+B_j\succeq\delta_j I$，某 $\delta_j>0$。例如 $k_j>\beta$ 时可直接归纳 $B_j\succeq-\beta I$。各有限步矩存在，由矩阵逆的凸性 $B_{j+1}\preceq P_{h_j}B_j$，也可由带固定均值的最小平方形式看出。令 $u_j=P_{t_j}u$（逐分量）。原真实流导数给
$E_\mu\|\partial u_j\|^2\le e^{2\beta t_j}E_\mu\|\partial u\|^2/g_0$。逐步用 (4) 的带固定均值版本，
$$
 E_\mu\left[D\|\partial u\|^2+u^\top B_0u\right]
 \ge E_\mu[u_m^\top B_m u_m]
      +\sum_j \delta_j E_\mu\big|u_j(X_{h_j})-F_j^*\big|^2,        \tag{9}
$$
其中每步从 $x\sim\mu$ 开始，
$$
 F_j^*=(k_j I+B_j(X_{h_j}))^{-1}(k_j I+B_{j+1}(x))u_{j+1}(x).
$$
这是最小化 $E_x F^\top(k_j I+B_j)F$ 且 $E_x F=u_{j+1}(x)$ 的解。与它的差有零均值，交叉项消失，所以 (9) 直接保留剩余代价。

当 $B_m\succeq\epsilon I$ 一致成立时，(9) 控制 $E_\mu|u|^2$。为看常数是否一致，应直接用最小化解的二次型
$$
 E_x|F_j^*|^2\le \delta_j^{-1} u_{j+1}^\top(k_j I+B_{j+1})u_{j+1}.
$$
记 $D_j=E_\mu(u_j^\top B_j u_j)$，$R_0=D_0+D E_\mu\|\partial u\|^2$。逐步估计给 $D_j\le R_0$ 且每个剩余代价至多 $R_0$，因为 $D_m\ge0$。于是
$E|u_j|^2\le(2/\delta_j)(2 R_0+k_j E|u_{j+1}|^2)$，从 $E|u_m|^2\le R_0/\epsilon$ 倒推。固定步数、统一正余量和有界 $k_j$ 即可得全梯度间隙。该多步方式允许中间起点的短暂不利方向重新平均，未证最终能达到统一正余量。

[精确有理复核](check_collective.py)检查不对易矩阵的消元、级数余量、$h=1$ 的系数范围和短窗反例的不等式。检查中的有限矩阵只是算式测试。
