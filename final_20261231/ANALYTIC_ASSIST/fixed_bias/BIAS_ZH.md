# 原零外场固定驱动强制产生严格正的平均场

**结论。** 对原三维 M1、物理球截断、$a=.18\sqrt3$、外场为零、$\beta=-\tau\in[0,.234]$，任意完整初态 $x$，存在与初态、质量、体积无关的 $R_0,T_0<\infty$，使 $R\ge R_0,T\ge T_0$ 时

$$
 \mathbb E_x\frac1T\int_0^T q(X_s)\,ds>m_0,\qquad q(X)=\int X .
$$

右端可按下表选取，重叠处取较强的一项。特别，**稳态真平均在 $\tau=-.234$ 严格超过 .04，在 $\tau=-.15625$ 严格超过 .47**。这是有偏相互作用系统的原场均值。没有更换场变量，没有加入共轭外场。

| 负质量幅度 β | 排除的均值上端 $m_0$ | 证书下界 $E_*$ | 小 β 端的矛盾上界 | 大 β 端的矛盾上界 |
|---|---:|---:|---:|---:|
| [.215,.234] | .04 | −1.222 | −1.282743 | −1.228081 |
| [.200,.215] | .19 | −1.199 | −1.245847 | −1.211273 |
| [.175,.200] | .29 | −1.209 | −1.252816 | −1.221776 |
| [.15625,.175] | .41 | −1.122 | −1.149493 | −1.137218 |
| [.14,.15625] | .47 | −.887 | −.913861 | −.904797 |
| [0,.15625] | .06 | −.887 | −.928678 | −1.494754 |

旧的真实均值包络 [mean envelope](../../../goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/tirg_actual_mean_envelope_uv_signed_response_20261230/README.md) 仍允许负均值。这里对场在空间一点的任意非线性函数做终端分部积分，用一个经有理数验证的四次势同时限制偏度、四阶矩与噪声。只做原方程推导和确定性算术，不读取确认集、不新增物理积分。

## 1. 统一处理任意初态

沿用 [R104](https://github.com/starpacker/TIRG/blob/1d4a1f39f20d6435494888085a0eabccc301c3af/final_20261231/ROUND_104_TRUE_RANDOM_KILLING/REPORT_ZH.md) 与 [R108](https://github.com/starpacker/TIRG/blob/1d4a1f39f20d6435494888085a0eabccc301c3af/final_20261231/ROUND_108_CONDITIONAL_EXPONENTIAL_DRIFT_FORM/REPORT_ZH.md) 的归一化。空间积分均取单位 Haar 平均，$V=R^3$，$K=-\Delta$，$P$ 为物理半径 1 的正交投影，$D=1/V$。实际漂移与噪声为

$$
 b=-9KX+\beta X-PX^3/18+aP|\nabla X|^2,\qquad
 dX=b\,ds+\sqrt{2D}\,dW .
$$

用反证法。若某一闭区间不能统一选 $R_0,T_0$，则存在 $R,T\to\infty$、任意变化的初态和区间内的 $\beta$，平均场不超过表中值。取子列使 $\beta$ 收敛。R104 的 Riccati 比较给 $\mathbb E_x\|X_s\|_2^2\le C(1+s^{-1})$，所以首个时间单位的平均场积分期望绝对值一致有界。R108 对 $s\ge1$ 给 $\mathbb E_x\int X_s^4\le C$。因此下文可先在 $[1,T]$ 均匀取终态，再去掉任意固定长度的起始段，所得极限相同。

以下尖括号含状态的概率平均、均匀时间平均与空间平均。取同一子列，使

$$
 m=\langle X\rangle,\quad z=\langle X^2\rangle,\quad C_3=\langle X^3\rangle,
 \quad Q=\langle X^4\rangle,\quad G=\langle|\nabla X|^2\rangle
$$

均收敛，右边记极限值。$N/V\to n=4\pi/3$。对原过程用 $q$ 与 $\|X\|_2^2/2$ 的 Itô 公式，端点差除以 $T$ 趋零，得

$$
 C_3=18aG+18\beta m,\qquad
 Q+162G=18n+18\beta z+9a\langle X^2 KX\rangle .                 \tag{1}
$$

最后一项用了 $2\int X|\nabla X|^2=\int X^2 KX$。此处 $P$ 的消去由测试函数在保留空间内保证。无稳态、热平衡或多时独立假设。

## 2. 原噪声提供的两个联合投影

每个实 Fourier 基向量 $e_i$ 满足 $K e_i=k_i e_i$，$0\le k_i\le1$。取 128 个按半径等分的球壳，每壳固定正数 $d_i,\omega_i$，同壳相同。对每个均匀终时 $s\ge1+L$，使用最后一段长度 $L$ 的真实布朗运动。令 $\theta(u)=\sinh(\omega_i u)/\sinh(\omega_i L)$，

$$
 Z_i=\sqrt{V/2}\int_0^L
  [\theta'(u)e_i-\theta(u) Db(X_{s-L+u})e_i]\cdot dW_{s-L+u} .
$$

R104 的终端平移恒等式给 $\mathbb E[Z_i F(X_s)]=\mathbb E[\partial_i F(X_s)]$。这也可由变分方程直接验证，适应控制 $\theta'e_i-\theta Db\,e_i$ 诱导的扰动为 $\theta e_i$，终值恰为 $e_i$，再作布朗积分分部。用有限维截断和矩界推广至多项式。$Z_i$ 可能随整段历史变化，以下不将它当成只依赖终态的函数。

写

$$
 U=V^{-1}\sum_i d_i Z_i e_i,\quad
 J_0=V^{-1}\sum_i d_i,\quad g_0=V^{-1}\sum_i k_i d_i.
$$

同一壳内 $\sum e_i^2$ 是模数，$\sum e_i\nabla e_i=0$，$\sum \nabla e_i\otimes\nabla e_i$ 是该壳 $\sum k_i$ 乘以单位矩阵的三分之一。因此在**任意初态**下有

$$
 \langle U f(X)\rangle=J_0\langle f'(X)\rangle,\quad
 \langle U KX\rangle=g_0,\quad \langle X^2 K U\rangle=2m g_0 .      \tag{2}
$$

这里先用有限时间窗平均，随后按第 1 节取极限。固定 $L$ 时从 $[1,T]$ 改成 $[1+L,T]$，以及沿末窗平移时间，都只改变 $o(1)$。

对各壳的 $\mathbb E Z_i^2/V$ 取壳内平均。以 $y=9k-\beta$ 记，真实
$Db\,e_i=-y e_i-P(X^2 e_i)/6+2aP(\nabla X\cdot\nabla e_i)$。
在 Itô 等距的平方中去掉整体正交投影只会增大上界，交叉项按壳逐点求和。线性项系数为 $y+z/6$，平方项系数上端为 $y^2+yz/3+Q/36+4a^2 kG/3$。先取第 1 节的极限，再令 $L\to\infty$，用 $\int\theta'\theta=1/2$、$\int\theta'^2\to\omega/2$、$\int\theta^2\to1/(2\omega)$。于是每壳的上端函数为

$$
 I(k)=\frac{(y+\omega)^2}{4\omega}
       +\frac{y+\omega}{12\omega}z+\frac{Q}{144\omega}
       +\frac{a^2 k}{3\omega}G .                                  \tag{3}
$$

式 (3) 用于壳内按同一 $k$ 等简并度求和后再对球壳积分。对固定 $L$ 的时间截边误差在壳平均中一致趋零，因所有系数在有限壳集合上有界、$k\le1$，不必有单个 Fourier 方向的独立极限。格点归一化求和对固定分段连续有界函数收敛到 $\int_* F(k)=4\pi\int_0^1 r^2 F(r^2)dr$。同样记 $J_0=\int_*d$，$g_0=\int_* k d$。得到两个仿射形式

$$
 B(z,Q,G)=\frac{\int_*d^2 I}{J_0^2},\quad
 H(z,Q,G)=2g_0-\int_*k d^2 I,\qquad
 \langle U^2\rangle/J_0^2\le B,\quad
 \langle|\nabla(X-U)|^2\rangle\le G-H .                          \tag{4}
$$

式 (4) 左侧含 $U$ 的不等式均指前述两重极限下的上极限。特别有 $G\ge H$。

## 3. 梯度和单点非线性检验共用同一噪声

令 $Y=Q-z^2$，$w=X-U$。由 $K$ 的谱在 $[0,1]$，

$$
 \langle X^2 KX\rangle
 =2m g_0+\langle(X^2-z)K w\rangle
 \le 2m g_0+\sqrt{Y(G-H)} .
$$

在有限窗先写不等式再取极限即可。以
$9a\sqrt{Y(G-H)}\le162(G-H)+cY$，$c=a^2/8$，消掉 (1) 两侧的 $162 G$，得

$$
 (1-c)Q+162 H+c z^2 \le18n+18\beta z+18a m g_0.                \tag{5}
$$

另一方面，对任何平滑有界实函数 $f$，由 (2) 和平方非负，

$$
 \langle 2f'(X)-f(X)^2\rangle
 =\langle U^2\rangle/J_0^2-\langle (U/J_0-f(X))^2\rangle
 \le B .
$$

这一步将实际单点分布的非线性形状纳入同一组状态矩约束。若四次多项式 $P_4(x)=\sum_{j=1}^4 p_j x^j$ 满足逐点证书
$2f'-f^2+P_4\ge E_*$，则

$$
 E_* \le B+(p_1+18\beta p_3)m+p_2 z+p_4 Q+18a p_3 G.            \tag{6}
$$

下节实际构造两个证书，第二个同时将 $p_2$ 加 .25、$E_*$ 加 .425。于是 (6) 的右端还能加上 $\min(0,.25z-.425)$。两项检验只用真场的同一单点分布。

## 4. 可审计的纯整数 Riccati 证书

同目录 `check_bias.py` 的 TRIALS 每行指定表中区间、$m_0$、选择权函数的参考常数、$10^4(p_1,p_2,p_3,p_4)$ 和 $E_*$。令 $f=0$ 于 $[-5,5]$ 外，该处由最高次项支配即有 $P_4\ge0>E_*$。区间内用网格 $x_i=i/4096$，逐点构造分母 $10^{14}$ 的节点值，左端为 0，右端值 ≤0。节点间线性插值。对每格 $[x_i,x_{i+1}]$，斜率 $d_f$ 固定，程序用整数精确核对两个端点 $x$：

$$
 2d_f-f(x)^2+P_4(x)\ge E_*+\frac{\sup_{[-5,5]}|P_4''|}{8\cdot4096^2}.
$$

程序用 $2|p_2|+30|p_3|+300p_4$ 上包二阶导数。$-f^2$ 在各段凹，势函数低于端点连线的幅度至多为支付的余量，所以整格成立。右端向上跳跃只在分布导数中增加非负测度。严格使用平滑测试时可卷积非负紧支光滑核，平方的凸性使同向不等式对卷积后的势成立。先在固定平滑宽度下取两重极限，再令宽度趋零，四阶矩上界保证势的误差趋零。无需预设单点密度的尾部形状或做数值本征值近似。

## 5. 消元与区间覆盖

每个半径小区间中点取 $k=r^2$、$y_*=9k-\beta_{\max}$，$z_*=2.85$，$G_*=.44$，$Q_*$ 见脚本。取

$$
 \omega=\left\lfloor\sqrt{y_*^2+y_*z_*/3+Q_*/36+4a^2 kG_*/3}\right\rfloor_6,
 \qquad d=\left\lfloor\frac2{y_*+z_*/6+\omega}\right\rfloor_6 .
$$

下标 6 指向下保留六位小数。它们仅选择合法测试函数，不约束真实 $z,Q,G$。各段上积分 (3) 为多项式有理积分乘 $4\pi$。代码中以 $B$ 的逐系数上端、$H$ 的逐系数下端及 $g_0$ 的上端作外包。因 $z,Q,G\ge0$、$m\le m_0$ 且 $m_0>0$，上取 $m_0$ 后这些替换方向均保守。

将 $B,H$ 的系数按 $(1,z,Q,G)$ 排列，下标为 $0,1,2,3$。假设 $m\le m_0$，由于 $p_1+18\beta p_3\ge0$，式 (6) 上端的系数可取

$$
 v=B+((p_1+18\beta p_3)m_0,p_2,p_4,18a p_3).
$$

定义 $e=(H_0,H_1,H_2)/(1-H_3)$，所以 $G\ge e_0+e_1 z+e_2 Q$。向 (6) 上端加 (5) 右减左的非负差乘

$$
 \gamma=\frac{v_2+v_3 e_2}{1-c+162e_2}.
$$

脚本核实 $\gamma>0$ 且 $v_3-162\gamma H_3<0$。此时才用 $G$ 下界，恰好消掉 $Q$。得到必要条件

$$
 E_*\le b_0+b_1 z-\gamma c z^2+\min(0,.25z-.425),\quad z\ge0 ,
$$

$$
 b_0=v_0+\gamma(18n+18a m_0g_0)+(v_3-162\gamma)e_0,\qquad
 b_1=v_1+18\gamma\beta+(v_3-162\gamma)e_1.
$$

上界分别在 $[0,1.7]$ 与 $[1.7,\infty)$ 上求凹二次函数最大值，顶点在区间外则截至端点。无搜索漏点。对固定 $z$，$B_0$ 对 $\beta$ 凸，$H_0$ 凹，$B_1,H_1$ 仿射，其余系数、$\gamma$ 均不依赖 $\beta$。因此上界对 $\beta$ 凸，只需对区间两端作有理数向外包围。等价地，先对 $B,H$ 的常数项和一次项取两端证书的线性插值，得到区间内同向的系数界，再消元。表中上界均严格低于 $E_*$，反证完成。

## 6. 对真实临界判定的约束

从稳态初始化即得表中的均值结论。若 $s^2=\mathrm{Var}(q)\to0$，则 $m/s\to+\infty$。所以原零场不可能满足要求 $|m|/s=O(1)$ 的居中临界分支，R89、R92 等使用该条件的推论不能直接套到原深负质量。固定驱动确实强制原场偏向正值，微观偏度无法独自抵消正源。仍允许在**非零的偏置中心**发生连续临界，也没有用均值正号推断相关长度有界。Gate D 未由该证书通过。
