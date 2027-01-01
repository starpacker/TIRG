# 两个深质量点的联合下界与有号修正

设 $V=R^3$，$D=1/V$，$X=x+Y$，其中 $x$ 是删去的长波块，$Y$ 是剩余场。沿用[原始双帧定理](../../collective_0101/analysis/RAW_ZH.md)的真实稳态、三维尖球、驱动 $a=.18\sqrt3$ 和方向 KL 增量 $\Delta_B$。块的实维数满足 $1\le n\le n_*$，频率模长至多 $.15$，可同时含零模和第一壳。记
$$
 m=E[x\mid Y],\quad h=x-m,\quad P_B^{\rm snap}=V E\|m-Ex\|^2,\quad
 H_B=V E\|h\|^2,\quad \chi_B=P_B^{\rm snap}+H_B .
$$
以下简写 $P_*=P_B^{\rm snap}$，以免与 Fourier 投影混淆。

**结论。** 对原场 $0\le\beta=-\tau\le .234$，特别是 $\beta=.15625,.234$，以下各式在充分大盒上成立，常数只依赖固定参数范围及 $n_*$。
$$
 \boxed{\quad H_B\le C\sqrt{H_B\Delta_B}+C\sqrt{P_*},
 \qquad c\le P_*+\Delta_B\asymp\chi_B .\quad}                         \tag{1}
$$
还可将 $\Delta_B$ 换成[少量读数定理](../../collective_0101/analysis/INCREMENT_ZH.md)中的 $K_B$ 或校准量 $a_0^2\widetilde K_B$。因而两个非负项不能同时趋零。若 $\Delta_B\le c_0 H_B$，其中 $c_0>0$ 足够小，则 $P_*\ge c H_B^2$。下界仍是常数量级，不能据此判定任一项发散，也未得到次体积上界。

## 1. 为逆矩阵构造可分部的延拓

记 $b$ 为原漂移，$s=\partial\log\rho$ 为完整稳态得分，$v=b-Ds$ 为概率流速度，$z^\circ=z-E[z\mid Y]$。使用[概率流定理第 2、3 节](../../collective_0101/analysis/CURRENT_ZH.md)的 $J_Y$，其引入的好事件 $G$ 仅依赖 $Y$，$\Pr(G^c)\le C e^{-c\sqrt V}$。在 $G$ 上 $J_Y(b(X)-b(Y))=x$，在 $G^c$ 上 $J_Y=0$。不能直接对带这个指示函数的逆矩阵求导。

具体地，记该文光滑测试为 $\eta_i=T w_i$，矩阵为 $B_Y=(\langle\eta_i,\mathcal A_Y e_j\rangle)_{ij}$，维数 $d\le n_*+n_*^2$。$\mathcal A_Y$ 的列是光滑测试前的热环漂移系数
$$
 S[-Y^2\alpha/6-Y\gamma/6+2a\nabla Y\cdot\nabla\alpha],
$$
$e_j=(\alpha,\gamma)$ 取固定规范实 Fourier 基。$G$ 上 $B_Y$ 在可逆矩阵的固定紧集内。确实最小奇异值有正下界，元素上界由 $\|Y\|\le C$ 和 $\|\eta_i\|_\infty\le C$ 给出，且 $S\eta_i=\eta_i$。取光滑紧支映射 $\Phi$ 在该紧集等于逆矩阵，在奇异矩阵邻域为零，例如在求逆前乘一个支撑紧含于可逆矩阵集的光滑截断。$\Phi$ 和其一阶导数一致有界。

用 $\Phi(B_Y)$ 的前 $n$ 行代替原来的截断逆，得到光滑延拓 $\widehat J$，在 $G$ 上与 $J_Y$ 一致。对其任一行 $j=\sum_i c_i(Y)\eta_i$，定义
$$
 Z_j=\operatorname{div}_Y j+j\cdot s_Y,\qquad
 \zeta_j(Y)=E[Z_j\mid Y],\qquad s_Y=Hs
$$
其中 $H$ 投影到剩余场。则
$$
 E|Z_j|^2\le CV .                                                     \tag{2}
$$
证明用乘积法则。$\sum_i c_i(\operatorname{div}_Y\eta_i+\eta_i\cdot s_Y)$ 的二矩由概率流定理式 (4) 和系数有界得到。余项 $\sum_i\partial c_i[\eta_i]$ 只需估计 $\partial B_Y[\eta_i]$。导数落在测试上时，$\|\partial\eta_\ell[\eta_i]\|\le C$，原列二范数至多 $C(1+\|Y\|_4^2)$。导数落在列上时，$\|Y\eta_i\|\le C\|Y\|$，$\|\nabla\eta_i\|\le C$，故相同上界成立。由原稳态四矩以及固定维 Fourier 投影 $\|x\|_\infty\le C\|X\|$ 有 $E\|Y\|_4^4\le C$。因此余项的二矩只需常数上界。此法没有把散度本身当成热尺度。

## 2. 将有号误差转给静态预测量

令 $Z,\zeta$ 为所有行组成的向量。由于每行无 $x$ 分量，完整稳态分部给出
$$
 E\langle x-Ex,Z\rangle=0,\qquad
 E\langle h,\widehat J s_Y^\circ\rangle
   = E\langle h,Z\rangle=-E\langle m-Ex,\zeta\rangle .              \tag{3}
$$
第一式可在有限盒先加径向截断，再用 (2)、$j$ 有界及原场二矩去掉截断。第二式利用 $h$ 与所有 $Y$ 函数正交，无须对条件均值做微分。

取 $C_B=V E\|J_Y v^\circ\|^2=a_0^2\widetilde K_B$。在好事件上 $J_Y v^\circ=h-D\widehat J s_Y^\circ$。在坏事件上 $J_Y v^\circ=0$。由 (2) 得 $E\|\widehat J s_Y^\circ\|^2\le CV$。由四矩和坏事件概率得 $E[\|h\|^2\mathbf1_{G^c}]\le C e^{-c\sqrt V}$。于是对有号配对只需 Cauchy 即得
$$
 \boxed{\quad
 V E\langle h,J_Y v^\circ\rangle
 =H_B+E\langle m-Ex,\zeta\rangle+O(e^{-c\sqrt V}).
 \quad}                                                             \tag{4}
$$
公式中的正号来自 (3) 与 $v=b-Ds$ 的双重负号。进一步平方有
$$
 C_B=H_B+2E\langle m-Ex,\zeta\rangle
         + D E\|J_Y s_Y^\circ\|^2 + O(e^{-c\sqrt V}).                \tag{5}
$$
最后保留了原 $J_Y$ 而非延拓的平方项，故无需对坏事件上的得分另证高阶矩。

由 (2)、(4) 和 Cauchy，
$$
 H_B\le \sqrt{H_B C_B}+C\sqrt{P_*}+C e^{-c\sqrt V}.
$$
[热平移下界](../../collective_0101/analysis/OBSERVER_ZH.md)给出 $H_B\ge cn$，故在大盒可将最后一项吸收到左侧。又 $C_B\le C K_B\le C\Delta_B$，由行空间投影和算子范数上界即得。这证明 (1) 的第一个不等式及其各个版本。利用 $\sqrt{P_*}\le C\sqrt{H_B P_*}$，先除以 $\sqrt{H_B}$ 再平方，得到 $\chi_B\le C(P_*+C_B)$。反向用原始双帧定理 $\Delta_B\le C H_B+C\le C' H_B$。最后，$\Delta_B\le c_0 H_B$ 时吸收第一项即可。以上逐盒先取短时极限，全程没有假设相唯一或低模有效方程。

[核验脚本](check_joint.py)用显式多项式读数和相关的条件 Gaussian 样例检查 (3)–(5) 的符号和归一化。它只核对代数，未用 Gaussian 替换原稳态。
