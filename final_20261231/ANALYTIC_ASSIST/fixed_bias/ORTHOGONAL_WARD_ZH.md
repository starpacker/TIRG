# R113 的改进与正交形变恒等式

原 M1、$a=.18\sqrt3$、$\beta=-\tau\in[0,.234]$、$D=1/V$，全态真稳态。沿用 [R113](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md) 的 $q,m,s,k,\chi,\Omega,J_\psi$。此处记 $Z=\int X^2,\ G=\int|\nabla X|^2$，$K=-\Delta,\ A=P|\nabla X|^2,\ B=PX^2-Ze_0$，$e_0=1$。固定盒的 $\psi=(-L)^{-1}(q-m)$ 和 $u=\partial\psi$ 见 [静态存在性](../fixed_test/RESPONSE_WARD_ZH.md)。

**两个结果。** 原 R113 的全局正规分支下界 [4.5866](STEIN_TAIL_ZH.md) 可加强到 **5.9913792**，且无需 $E_f\int X^2|\nabla X|^2$ 的上界。另用一个恒等变换，可将标量载荷改成逐场非负形式，在没有正规慢分支假设时仍得到全局严格正的体积一致系数。后者伴随反馈项的相应变化。

## 1. 原磁性项的平方

由投影保留 $KX$ 和 $\int KX=0$ 得
$2\int X|\nabla X|^2=\langle B,KX\rangle$。令
$$
 \Lambda=18G+\tfrac16\|B\|^2-2a\langle B,KX\rangle
 =18G-6a^2\|KX\|^2+\tfrac16\|B-6aKX\|^2
 \ \ge\ (18-6a^2)G.                                             \tag{1}
$$
原稳态不需要点态满足径向平衡。保留该误差的精确条件关系为
$$
 \Omega(q)=E[\Lambda+(Z-6\beta)^2/6+LZ\mid q]-4D(1+qS_q).           \tag{2}
$$
这里 $S_q=(\log p)'$。代入 $LZ=2n-18G+2\beta Z-Q/9+2a\int X|\nabla X|^2$ 与 $Q=\int X^4$ 即得 (2)。

因此在 R113 正规窗口，只用 $E_f LZ=o(1)$、$E_f G\ge .344-o(1)$ 和其已证边缘得分平均消失，就有 $E_f\Omega\ge17.4168\cdot.344-o(1)$。配合 [尾部定理](STEIN_TAIL_ZH.md) 同一局部密度收敛和标准化二阶矩一致可积，得到
$$
 \liminf E[\Omega k]/s^2\ge5.9913792.                             \tag{3}
$$
在无权稳态中 $E LZ=0$ 且 $E(1+qS_q)=0$，所以无权版本 $E\Omega\ge(18-6a^2)EG+E(Z-6\beta)^2/6$ 无需正规窗口。由 [全质量均方下界](ENERGY_ZH.md) 及主线无权 $EG\ge.344-o(1)$，还可加上 $.8^2/6$。

## 2. 消掉条件径向转移与得分

回到 [R111](https://github.com/starpacker/TIRG/blob/ace94b77aca83b5c1e8bf2c54c492b834b7f84d9/final_20261231/ROUND_111_MAGNETIC_RESPONSE_WARD/REPORT_ZH.md) 的生成元对易子，直接选取高分量 $\Phi=B$，常量分量严格为零。令 $P_\perp$ 为保留空间中去掉零模的投影，$u_0=\langle e_0,u\rangle,\ u_H=P_\perp u$，$\lambda(q)=E[\Lambda\mid q]$。定义
$$
 \mathcal H_B=E\langle18P_\perp A+LB-P_\perp Db B,u_H\rangle
             +2D E[\partial B:\partial u_H].
$$
这里 $LB$ 逐坐标作用，冒号指整个场导数矩阵的 Frobenius 配对。$B$ 的场导数在输出端也严格处于高分量。固定盒在有限时间先作恒等式再取极限，得
$$
 E\langle LB-Db B,u\rangle+2D E[\partial B:\partial u]=0.
$$
因为 $(LB-Db B)_0=\|B\|^2/6-2a\langle B,KX\rangle$，加到 $18R_a$ 就得到
$$
 18R_a= E[\Lambda u_0]+\mathcal H_B
 = V E[\lambda k] -V E[\lambda J_\psi]
   + E[(\Lambda-\lambda)(u_0-E[u_0\mid q])]+\mathcal H_B.          \tag{4}
$$
最后一步恰用原非可逆条件通量。等式没有 $\partial_q\log p$、条件径向误差或时间端点。将所有乘性噪声留在高分量，不能随意删除。

由 [直接条件主动载荷定理](../fixed_test/CONDITIONAL_ACTIVE_ZH.md) 对任意固定紧区有 $E[G\mid q]\ge c_M>0$，且 $E[k\,\mathbf1_{|q|>M}]=o(s^2)$ 对充分大的固定 M 成立。由 (1)
$$
 \liminf_{R\to\infty}\inf_{0\le\beta\le.234} E[\lambda k]/s^2>0 .
$$
这一条完全不需要 $s\to0$、极限密度收敛或典型窗口控制。若有 R113 的 $G_f$ 正规下界及标准化极限密度局部一致收敛到正连续单位方差分布，则下极限也至少为 5.9913792，且不需要 $E_f LZ=o(1)$。

## 3. 修正量中不会出现的发散项

$\Lambda,\lambda$ 由 $1+Q$ 控制，故对任意固定有限阶有体积一致状态矩。特别
$$
 |E[(\Lambda-\lambda)(u_0-E[u_0\mid q])]| \le C\|u_0-E[u_0\mid q]\|_{L^2(\mu)}.
$$
又 $D E\|\partial B\|_{\rm HS}^2\le4n E Z$。因 $u$ 为真梯度，$\partial u_H$ 包括所有高输出的场导数。用完整共同度量能量式与 $-(L+Db^T)u=e_0$ 得
$$
 .935 D E\|\partial u\|_{\rm HS}^2
 \le\beta E\|u\|^2+R_F,\qquad R_F=E u_0 .
$$
故 Hessian 项至多 $4\sqrt{n E Z}\sqrt{D E\|\partial u_H\|_{\rm HS}^2}$。未将 $\|X B\|$ 或未投影六阶项暗设为一致有界。实际上，上一节的总高分量修正还有
$$
 |\mathcal H_B|\le C\|u\|_{L^2(\mu)}
$$
直接由第一等式及 $A,\Lambda$ 的一致二矩给出。这条合并估计并不控制它的符号，也没有声称其只按 $\|u_H\|$ 的二范数控制。

式 (4) 提供了检验同一 $R_a$ 的新分解。它与 (3) 的两项正载荷不能相加。较大的正系数本身不保证较大的物理响应，必须同时约束该分解的高分量与电流记忆。
