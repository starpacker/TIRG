# 每个起点、每个单位原转移都必须支付的主动热方差

把[主动张量](ACTIVE_TENSOR_ZH.md)用于[全局重置](RESET_ZH.md)之前的单段转移。以下不需初态稳态、不需已知长时衰减，也不按整段历史作熵倾斜。

## 1. 定量结论

沿用两篇的记号，$h=1,\ \tau\ge1$。给定任意场点 $x$，令从 $x$ 出发的原轨道为 $X_s$。写
$$
 U_s=\partial P_{\tau-s}f(X_s),\qquad H_s=\sigma\partial^2 P_{\tau-s}f(X_s),
 \qquad L_x=E_x\|U_1\|_G^2,\qquad
 I_J(F)=\frac{1}{L_x}E_x\int_J F_sds.
$$
$J$ 为空间矩量的时间积分区间，省略表示 $[0,1]$。下文 $Db$ 表示漂移导数，避免记号混淆。设 $L_x>0$。$S$ 为任意固定实偶光滑乘子，支撑紧含原开球。则在所有充分大盒上，有
$$
 \begin{aligned}
 \mathcal A_x&=I_{[1/3,2/3]}\!\left[\left(\int |SU_s|dy\right)^2\right],\qquad
 \epsilon_x=I(\|H\|^2),\\
 \boxed{\qquad c_S\mathcal A_x^6\le\epsilon_x
           \le C(a_x+b_x).\qquad}                                    \tag{1}
 \end{aligned}
$$
第一行的平方在 $I_{[1/3,2/3]}$ 内取，即先取每时每场空间一范数的平方，再作时间和路径平均。常数与 $x,\tau,V,\beta,e$ 无关，$c_S>0$。这里 $a_x,b_x$ 是[离散公式](RESET_ZH.md)的实际切向缩短与联合热方差。

因此在 $r_\tau(x)>0$ 时，重置上包中的费用 $C_{\tau,1}(x)\ge c'_S\mathcal A_x^6$。第一定量下界使用 $a=.18\sqrt3\ne0$。它来自同总波数异分拆消掉三次力后的精确源，不是把割线势换成独立噪声所得。

## 2. 反向梯度沿正向原轨道

取 $r=\|U\|_G$。由[张量方程 (3)](ACTIVE_TENSOR_ZH.md)，沿所选路径
$$
 \begin{aligned}
 dU&=-(Db)^\top U\,ds +H\,dW,\\
 dH&=-[((Db)^\top_1+(Db)^\top_2)H+\mathcal F(U)]ds
                       +\sigma\partial H\,dW .
 \end{aligned}
$$
因此 $e^{2\beta s} r_s^2$ 的漂移恰为 $e^{2\beta s}(2B(U)+\|H\|_{G\otimes I}^2)$。从起点积分到 1，得
$$
 a_x+b_x
  = I\!\left(e^{-2\beta(1-s)}[2B(U)+\|H\|_{G\otimes I}^2]\right).
                                                                    \tag{2}
$$
的确左边等于 $1-e^{-2\beta}r_\tau(x)^2/L_x$。由此得到 (1) 的上界，以及
$$
 I(B(U)+r^2+\|\mathcal F(U)\|^2)\le C.
                                                                    \tag{3}
$$
其中 $E_x r_s^2\le e^{2\beta(1-s)} L_x$。若 $\epsilon_x\ge1$，(1) 下界由 (3) 及 Cauchy 直接成立。以下令 $0\le\epsilon=\epsilon_x<1$。

对 $H$ 的 $G\otimes G$ 平方范数使用 Itô 公式，乘一个非负光滑时间截断，支撑在 $(0,1)$，在 $J_0=[1/4,3/4]$ 等于 1。漂移含正的 $2B_2(H)$ 和 $\sigma^2\|\partial H\|_{G\otimes G}^2$。截断导数及零阶项由 $C I(\|H\|^2)$ 控制，源项由 (3) 和 Cauchy 支付，于是
$$
 I_{J_0}(B_2(H)+D\|\partial H\|^2)\le C\sqrt\epsilon .
                                                                    \tag{4}
$$
无需末时 Hessian 的先验矩界。有限盒每个给定有限时长和初态的 Itô 局部化由多项式矩与有限时流导数界保证。

同样，取[高场半径截断](ACTIVE_TENSOR_ZH.md)的 $\rho=\|X\|^2,\chi_M$，对 $\chi_M r^2$ 用 Itô。左端的期望增量至多 $L_x$。右端的 $\chi_M[2B(U)+\|H\|_{G\otimes I}^2]$ 非负，负零阶项与交叉二次变差由 (3)、$\|\partial\chi_M\|\le C/\sqrt M$、$I(\|H\|^2)\le1$ 支付。因此 $I(r^2\mathcal L\chi_M)\le C$。与[张量第 3 节](ACTIVE_TENSOR_ZH.md)相同，$M\ge1$ 时
$$
 I(r^2|\mathcal L\chi_M|)\le C,\qquad
 I(r^2\mathbf1_{\rho\ge M})\le C/M .                               \tag{5}
$$

## 3. 追踪截断参数

取[张量第 4–5 节](ACTIVE_TENSOR_ZH.md)的 $\mathcal T,\theta$ 与
$$
 0<l\le1,\qquad \psi_l(z)=l\tanh(z/l),\quad
 A=SU/r,\quad C_1=\mathcal T^*H/r,\qquad
 F=r^2\int\theta(A)\psi_l(C_1)dy .
$$
$F$ 的正则化和微分均如前文。逐项看 $l$ 依赖，有
$$
 |F|\le l r^2,\quad \|F'\|\le C_S r,\quad
 \|F''\|_{\rm op}\le C_S/l .
$$
用 $|\psi_l'|\le1,\ |\psi_l''|\le C/l$ 以及 $|z\psi_l'|+|z^2\psi_l''|\le C l$ 即可。在 $\rho\le3M$ 上，前文 (8)、(9) 的常数均可取 $C_S\sqrt M$，因为仅由 $1+\|X\|$ 产生半径依赖。

取光滑非负时间截断 $\omega\le1$，支撑于 $J_0$ 内部且在 $[1/3,2/3]$ 等于 1。对 $\omega\chi_M F$ 用 Itô 后积分。$H$ 方程中的源项带负号，移到另一侧即为正贡献。按上述常数与 (3)–(5)，得到
$$
 I\!\left(\omega\chi_M r^2
      \int A\theta(A)\psi_l'(C_1)dy\right)
 \le C_S\left(l\sqrt M+\sqrt M\,\epsilon^{1/4}
                         +l^{-1}\sqrt\epsilon\right).               \tag{6}
$$

具体地，时间与场截断的漂移项为 $O(l)$，截断交叉二次变差由 (3)、(4) 为 $O_S(\epsilon^{1/4})$。$F''$ 项为 $O_S(\sqrt\epsilon/l)$。$F_U$ 与前文计算相同，因 $|z\psi_l'|\le C l$，由 (9) 型界得 $O_S(l\sqrt M)$。$F_H$ 对两槽漂移的配对用 $|\theta\psi_l'|\le1$、(8) 型界及 (4)，得 $O_S(\sqrt M\,\epsilon^{1/4})$。实际源只剩 (6) 左边，因为 $\mathcal T^*\mathcal F(U)=SU$。

由 $|1-\psi_l'(z)|\le C|z|/l$、(3) 及 $I(r^2\|C_1\|^2)\le C_S\epsilon$，在 (6) 左边去掉 $\psi_l'$ 的误差至多 $C_S\sqrt\epsilon/l$。由 (5) 去掉 $\chi_M$ 的误差至多 $C_S/M$。最后用
$(\int|A|dy)^2\le C_S\int A\theta(A)dy$
得到
$$
 \mathcal A_x\le C_S(l\sqrt M+\sqrt M\,\epsilon^{1/4}
                            +l^{-1}\sqrt\epsilon+M^{-1}).
$$
取 $l=\epsilon^{1/4},\ M=\epsilon^{-1/6}$ 即得 (1)。$\epsilon=0$ 时先令 $l\downarrow0$ 再令 $M\to\infty$ 即可。

这一必要付费对每一原转移都有效，包含任意强烈的初态偏置。它没有给出 $\mathcal A_x$ 的统一正下界，也没有证明费用超过 $\beta$。
