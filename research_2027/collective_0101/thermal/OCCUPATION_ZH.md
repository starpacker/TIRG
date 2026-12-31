# 消去不利初态，要求整条真实长轨道支持集体反馈

沿用[全频率矩阵](COLLECTIVE_ZH.md)的原 M1 设定。该文第 5 节证明，两个深负质量上，从接近零的场出发的短窗不可能给全起点严格正号。这里去掉全起点要求。若归一涨落真的发散，必须在一条来自**原稳态物理路径**的低熵代价长轨道上维持小回复力。在同一轨道的每个时刻，任意一个新热窗中的所有提前观察时刻还要共同满足同一条有号约束。选择哪一时刻观察可以取决于已看到的真实场。

## 1. 只依赖已知转移的有号函数

对 $s_0>.0648$ 且 $s_0<.25$，用前篇的 $G=I-s_0K$ 和有号矩阵 $B(X)\succeq0$。固定热窗长度 $h>0$，写
$$
 \kappa_r=.935/(2\int_0^r e^{2\beta t}dt),\qquad \kappa_h>\beta .
$$
可以对全质量区间固定 $h=1$。对 $0<r\le h$，以 $\Lambda_r(x)$ 表示前篇全次数式 (5) 的最大特征值，或以更易求的式 (1) 的最大特征值替代。定义
$$
 \eta_r(x)=
 \begin{cases}
  (\kappa_r-\beta)(1-\Lambda_r(x)),&\Lambda_r(x)\le1,\\
  \kappa_r(1/\Lambda_r(x)-1),&\Lambda_r(x)>1 .
 \end{cases}                                                       \tag{1}
$$
$0<\Lambda_r\le\kappa_r/(\kappa_r-\beta)$，所以 $\eta_r\ge-\beta$。两种选择都保留给定起点后的原驱动、初态依赖和整个有号矩阵。下面还会给出 $\eta_h$ 的停止时刻加强版。

**必要条件。** 若真实 Fourier 易感度 $\chi_f\to\infty$，必有同一列 $T\to\infty$ 和相对于原稳态路径律 $\mathbb P_\mu$ 绝对连续的 $\mathbb Q$，使
$$
 \boxed{\quad
 \frac{H(\mathbb Q\mid\mathbb P_\mu)}{2T}
       + E_{\mathbb Q}\fint_0^T \eta_h(X_s) ds \le o(1) .
 \quad}                                                           \tag{2}
$$
总路径相对熵包括初态代价。其中 $H/T\le 2\beta+o(1)$，远小于体积量级。式 (2) 也同时适用于本文第 3 节同一 $h$ 下的所有加强版，$\mathbb Q$ 不随这些选择改变。对于不同的外层时长 $h$ 不要求同一个 $\mathbb Q$。

特别地，若能证明对某个 $\delta,c>0$ 及任一加强后的函数 $\eta$，在所有充分大盒和充分长时间上有
$$
 \mathbb P_\mu\{\fint_0^T\eta(X_s)ds<\delta\}\le e^{-(2\beta+c)T},
                                                                    \tag{3}
$$
即足以排除相应质量处所有 Fourier 易感度发散。这一判据允许大量瞬时不利状态。证明见下节。条件 (3) 尚未验证。

## 2. 有号量与真实稳态梯度的精确关系

对 $u_t=G^{1/2}\partial P_t f$，定义
$$
 W_t=P_h|u_t|^2,\qquad
 D_t=D\|\partial u_t\|_{\rm HS}^2+u_t^\top(B-\beta I)u_t,\qquad
 a_{r,t}(x)=\frac{P_rD_t(x)}{P_r|u_t|^2(x)} .
$$
分母在所需时段严格正。确实，只要 $E_\mu|u_T|^2>0$，对 $0\le t\le T$ 的 $u_t$ 不可能恒为零，否则半群性质使其后也为零。满秩噪声的真转移具有全支撑。

令 $\rho_{r,t}=|P_r u_t|^2/(P_r|u_t|^2)\in[0,1]$。由前篇 (4)–(6) 和 Cauchy，
$$
 a_{r,t}\ge \kappa_r\rho_{r,t}(1/\Lambda_r-1),\qquad
 a_{r,t}+\beta\ge\kappa_r(1-\rho_{r,t}).                           \tag{4}
$$
当 $\Lambda_r>1$，第一式使用 $\rho\le1$。当 $\Lambda_r\le1$，直接用前篇 (4)–(6) 的下界 $(1-\Lambda_r)(\kappa_r-\beta)$。两种情况都给 $a_{r,t}\ge\eta_r$。

由真实梯度演化及 $P_h$ 与 $\mathcal L$ 对易，
$$
 (\partial_t-\mathcal L)W_t=-2P_h D_t=-2a_{h,t} W_t .              \tag{5}
$$
原热窗在此处仅来自对同一梯度平方的半群作用。对实际原轨道用标量乘法公式，从 $W_0=|u_0|^2=:c_f\in[1-s_0,1]$ 得
$$
 E_\mu|u_T|^2=c_f E_{\mathbb P_\mu}
      \exp\!\left(-2\int_0^T a_{h,T-s}(X_s)ds\right).               \tag{6}
$$
固定盒上有限时流导数由 R153 一侧界控制，二次和更高变分依次有多项式矩界，可先局部化求导。$W$ 有界，$a\ge-\beta$，故停时乘积鞅可去停。式 (6) 立即说明，若有 (3)，右边至多为 $e^{-2\delta T}+e^{-cT}$，短时用 $e^{2\beta T}$ 即可统一积分。

若 $\chi_f\to\infty$，则 $\int_0^\infty E_\mu|u_t|^2dt\to\infty$，可取子列 $T\to\infty$ 使 $E_\mu|u_T|^2/c_f\ge e^{-o(1)T}$。例如对整数 $j$，$[0,j]$ 上积分有一致上界，而 $e^{-t/j}$ 在 $[j,\infty)$ 上可积，选充分大盒必在某个 $T\ge j$ 超过后者。令 $d\mathbb Q/d\mathbb P_\mu$ 为 (6) 指数除以其期望，取对数再按 $\mathbb Q$ 平均即得 (2)，且其中可用真正的 $a_{h,T-s}$ 代替 $\eta_h$。从而
$$
 E_{\mathbb Q}\fint_0^T\rho_{h,T-s}(X_s)ds
 \ge 1-\frac{\beta}{\kappa_h}
       +\frac{H(\mathbb Q\mid\mathbb P_\mu)}{2\kappa_h T}-o(1).
$$
这说明在同一目标路径上还有一部分在开始末窗时就能预测的梯度。它是整组空间向量的可预测比例，方向允许随窗前完整场变化。

## 3. 同一热窗可自选观察时刻

给定外层状态 $x$、剩余时间 $t$。在从 $x$ 出发的原长度 $h$ 转移 $Y$ 上引入概率
$$
 \frac{d\nu}{d\mathbb P_x}=\frac{|u_t(Y_h)|^2}{P_h |u_t|^2(x)} .
$$
这是由真实半群梯度给出的偏置，不把 $u_t$ 与热噪声拆开。给定任意网格 $0=s_0'<s_1'<\dots<s_m'<h$，设 $\tau$ 为只取这些值、相对于 $Y$ 的停止时刻。由 Markov 性，
$$
 E_\nu a_{h-\tau,t}(Y_\tau)=a_{h,t}(x),\qquad
 E_\nu\eta_{h-\tau}(Y_\tau)\le a_{h,t}(x).                         \tag{7}
$$
事实上在每个停止事件内，分子 $P_{h-\tau} D_t$ 和分母 $P_{h-\tau}|u_t|^2$ 都是同一终时变量在该时刻的条件期望。式 (7) 同时覆盖所有允许时刻，不能在看完未来后逆选。

现在消掉 $\nu$。标准 Gaussian 对数 Sobolev 不等式应用于 $F=|u_t(Y_h)|$，结合前篇 (3) 及 $B\succeq0$，
$$
 H(\nu\mid\mathbb P_x)\le
    \frac{2 E_x\|\partial_W F\|^2}{E_x F^2}
 \le \frac2{\kappa_h}(a_{h,t}(x)+\beta).
$$
可先取有限 Gaussian 坐标条件期望，用链式法则与 Jensen 控制梯度，再由熵下半连续性取极限。对 $p>0$，由熵不等式、(7) 得
$$
 (p+2/\kappa_h)(a_{h,t}(x)+\beta)
 \ge -\log E_x\exp[-p(\eta_{h-\tau}(Y_\tau)+\beta)] .
$$
因此可在 (2) 和 (3) 中取
$$
 \eta(x)=\max\left\{\eta_h(x),\,
 -\beta-\frac{\log V_0(x)}{p+2/\kappa_h}\right\},\qquad
 V_0(x)=\inf_\tau E_x\exp[-p(\eta_{h-\tau}(Y_\tau)+\beta)] .          \tag{8}
$$
$V_0$ 只用原转移计算。设 $g_j=\exp[-p(\eta_{h-s_j'}+\beta)]$，倒序使用 $V_m=g_m$、$V_j=\min\{g_j,P_{s_{j+1}'-s_j'}V_{j+1}\}$ 即得。所有函数有界可测，固定网格上 $V_j$ 还有正下界。可对可数多个预定网格和 $p$ 取上确界，因为它们在每个外层场点都受同一个 $a_{h,t}$ 控制。

**剩余问题。** 此处没有针对各个坐标分别选最有利方向。长轨道、真实全模转移和停止策略的有号约束必须共同成立。瞬时冷起点已不能单独支撑必要条件。然而在大盒中，空间上的不利小区域也可能沿长时间持续存在，矩阵最大特征向量能随外层场改变。尚未证明这些区域在原模型中使 (2) 不成立，或构造真正发散的原稳态序列。该结果不改变 Gate D 的冻结裁决。

## 4. 同时保留响应方向的演化，含反对称部分

式 (1) 只跟踪最不利特征值，方向间的转动会损失信息。下面对投影前的整组可预测向量 $m_t=P_h u_t$ 另给一条独立检验。记
$$
 J_* =G^{1/2}J^\top G^{-1/2},\qquad
 B=\beta I-\operatorname{sym}J_* .
$$
取对称正定矩阵函数 $Y(x)$，有一致的正下界及上界，二次连续可微，固定盒导数至多多项式增长。设 $\eta(x)$ 有界且 $\eta(x)\le\kappa_h-\beta-\delta$，$\delta>0$。在完整起点 $x$ 冻结 $\eta(x)$，置
$$
 C=B(X_h)+(\kappa_h-\beta-\eta(x))I,\qquad
 A=E_x C^{-1},\quad R=E_x[J_*(X_h)C^{-1}],\quad
 S=E_x[J_*(X_h) C^{-1}J_*(X_h)^\top].
$$
若逐态矩阵满足
$$
 \boxed{
 -\tfrac12\mathcal L Y-\eta Y-\kappa_hY^2
 +(Y-R/2) A^{-1}(Y-R^\top/2)-S/4\succeq0 ,
 }                                                                  \tag{9}
$$
则
$$
 E_\mu|u_T|^2\le
 (1+\|Y^{-1}\|_\infty)c_f E_{\mathbb P_\mu}
          e^{-2\int_0^T\eta(X_s)ds} .                               \tag{10}
$$
因此同样有 (3) 的充分性和 (2) 对这个 $\eta$ 的必要性，但此处的路径律允许依赖 $Y,\eta$。这是利用同一段真实转移的有号矩阵条件。特别是 $J_*$ 在 $R,S$ 内用全矩阵，不能先去掉其反对称部分。反馈三项可合并为
$$
 Y(A^{-1}-\kappa_h I)Y
 -\operatorname{sym}(R A^{-1}Y)
 -\tfrac14(S-R A^{-1} R^\top) .
$$
最后括号半正定，是同一随机系数下未被均值解释的实际矩阵二阶量。该式没有把不同频率的最不利事件分别相加。

**证明。** 写 $T_*=Y^{-1}$，$\widehat W_t=W_t+m_t^\top T_*m_t$。真实梯度方程给
$(\partial_t-\mathcal L)m_t=P_h(J_*u_t)$。对 $\widehat W_t$ 用生成元乘积公式，记 $F=u_t(X_h),m=E_xF$，将 $\partial_i m$ 和 $(\partial_i T_*)m$ 交叉项配方，得到
$$
 -\tfrac12(\partial_t-\mathcal L)\widehat W_t
 \ge P_hD_t-m^\top T_* E_x[J_* F]
          -\tfrac12 m^\top T_*(\mathcal L Y)T_*m .
$$
这里 $J_*$ 在期望内总取末态。确实，留下的平方为
$D\sum_i\|T_*^{1/2}\partial_i m+ T_*^{-1/2}(\partial_i T_*)m\|^2$，
且
$\mathcal L T_*/2-D\sum_i (\partial_i T_*)Y(\partial_i T_*)=-T_*(\mathcal L Y)T_*/2$。
把 $\eta \widehat W_t$ 从右边扣掉，对 $P_hD_t$ 用前篇 (4)。余下随机二次型中，设 $v=T_*m$，则
$$
 E_x(F^\top C F-v^\top J_* F)
 \ge (m-R^\top v/2)^\top A^{-1}(m-R^\top v/2)-v^\top S v/4 .
$$
先减掉 $C^{-1}J_*^\top v/2$，再让剩余向量的均值固定，即得此式。代入 $m=Yv$，得到恰好是 (9) 对 $v$ 的二次型。因此
$(\partial_t-\mathcal L)\widehat W_t\le-2\eta\widehat W_t$，由初值上界和标量比较得 (10)。当 $\chi_f$ 发散，仍可选第 2 节的长时子列，此时用 (10) 右边指数项作倾斜即可得到 (2) 的必要性，常数前因子的对数除以 $T$ 消失。

此判据只含给定场上的 $Y,\mathcal L Y$ 和有限物理时长热转移的三个矩阵。它没有假定实际响应会自动追随瞬时最不利空间方向。本文未构造使 (9) 与 (3) 同时闭合的真实深质量 $Y$。随附[有理核验](check_occupation.py)对不对易矩阵的约束最小二次型、交叉配方、矩阵余项和有限停止网格逐项复算。
