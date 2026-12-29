# 固定物理锐边界的有号缺口与三阶创新

承接 [D-B01](../../TIRG_Phase03_BOUNTIES_20261229/B01_SHARP_BOUNDARY_GAIN.md) 和 [原损失第 5 节](../../fn_field_actual_filter_retained_quartic/REPORT_ZH.md)。使用 [gain.md](gain.md) 的同一假设、符号和指数小例外停止时刻 $\sigma$。特别地，物理驱动固定，工程变量下的隐藏实子空间在原球内的固定宽度 $w$ 最外层，$r_R/R^2\ge-1$ 且一致有界。按 [B10](../../fn_field_B10_explicit_shell_scope/REPORT_ZH.md) 可取 $R\ge25000 w$ 并令 $R$ 充分大。局部移频估计另要求加上固定移频后仍落入其相对宽度窗。取任意固定 $\kappa\asymp R^2$，$k=e^{2\kappa t}$，写
$$
 \mathcal B(X)=\sup_\tau\left\|E_\tau\int_\tau^0
          1_{t<\sigma} k(t) X_t\,dt\right\|_\infty,\qquad l=\log(eR).
$$
对有号 $X$，绝对值在条件积分外。$\tau$ 为低历史停时。以下均为实际前向滤波，$G_j$ 表示 $G$ 的第 $j$ 列。对确定性实对称 $M=P_H eP_H$，$e$ 为原固定频移的实乘子，$\|M\|\le1$。记
$$
 \xi=H-m,\quad q=\xi^TM\xi,\quad a=\pi q,\quad
 B_m=\langle(1-P_H)(e\xi),
 b_{\rm nl}(\Phi_m+\xi)-b_{\rm nl}(\Phi_m)\rangle,\quad \Phi_m=L+m .
$$
这里 $b_{\rm nl}$ 在**原球投影之前**。结论为
$$
 \boxed{\mathcal B(\pi[(q-a)B_m])\le C_w l.}                  \tag{28}
$$
这保留完整越界项。方向中心用真实条件均值，允许完全绕过另一个优化中心。证明也给原优化器的增益及其完整漂移的有号价格。没有断言原优化器单独的裸缺口取逐时绝对值后满足同一价格。

## 1. 三阶创新矩阵

令 $T_{p,j}=\operatorname{Cov}_\pi(\xi^{\otimes p},b_{L,j})$，其中 $T_{1,j}=G_j$。将 $T_{3,j}$ 按两腿对一腿展平，$T_{4,j}$ 按两腿对两腿展平。记 $t_p^2=\sum_j\|T_{p,j}\|_1^2$，矩阵取核范数，向量用二范。已有 $\mathcal B(t_1^2)\le C$、$\mathcal B(t_2^2)\le Cl$。还有
$$
                 \mathcal B(t_3^2+t_4^2)\le Cl^2.           \tag{29}
$$
特别地可以任意取一个收缩矩阵 $M$，在 $T_3$ 的两腿上收缩，保留一个向量输出而不损失维数。确实对单位 $v$，把 $v_iM_{jk}$ 按 $ij$ 对 $k$ 展平，算子范数至多一。对称性允许这样选取展平。

**证明。** 在实空间 $H\oplus(H\otimes H)$ 记 $Z=(\xi,\xi\otimes\xi)$，$D=\pi ZZ^T$。维数 $O(R^4)$，停前迹有常数界。对任一矩阵值多项式 $f(\xi)$，条件 Itô 公式给
$$
\begin{aligned}
 \operatorname{drift}(\pi f)={}&
 \pi[D f(b_H-\pi b_H)+\Delta f]
 +\tfrac14\sum_j\pi D^2f[G_j,G_j]
 -\tfrac12\sum_j\operatorname{Cov}_\pi(Df[G_j],b_{L,j}),\\
 \sqrt2\,\operatorname{gain}_j(\pi f)={}&
 \operatorname{Cov}_\pi(f,b_{L,j})-\pi D f[G_j].
\end{aligned}                                                     \tag{30}
$$
这里 $Df$ 表示对自变量的导数。对 $f(H-m)$ 先固定 $m$ 再加入 $dm=\pi b_Hdt+GdI/\sqrt2$ 和交叉变差，得到末项的负号。$D$ 的第二行系数记作 $U_j$，即 $dD$ 的随机项为 $\sum U_jdI_j/\sqrt2$。因此
$$
 t_3^2+t_4^2\le C(\sum_j\|U_j\|_1^2+t_1^2).                      \tag{31}
$$
取右上及右下块即可，$\pi Df[G_j]$ 的核范数由 $C|G_j|$ 控制。

对 $D$ 使用 [gain.md](gain.md) 的谱熵，把平滑参数改为 $R^{-4}$，对数中的上端取 $C_w R^4$，常数够大。仍有 $0\le F(D)\le Cl$，正半定 $W=F'(D)$ 与 $D$ 对易且 $\|W\|\le Cl$，二阶代价从下控制 $c\sum_j\|U_j\|_1^2$。分解 $b_H-\pi b_H=A\xi+N-\pi N$，$A=D_H b_H(\Phi_m)$。线性漂移贡献为
$$
 2\operatorname{tr}\left[
   \operatorname{diag}(A,A\otimes I+I\otimes A)\,D W\right]\le0 .
$$
剩余项对 $W$ 的配对绝对值至多
$$
 Cl\left[n+\pi((1+|\xi|^3)|N|)+t_1^2+t_1(t_1+t_2+t_3)\right],
 \qquad n=\dim H.                                                \tag{32}
$$
具体地，二阶方向导数由秩一外积组成，核范数为 $O((1+|\xi|^2)|v|^2)$，对正交基求和得 $n$。一阶导中含 $N-\pi N$ 的项用条件 Hölder 和停前矩。交叉项逐个替换一条腿为 $G_j$，若在二腿块上替换，则另一边至多二腿，余下对应 $T_2$ 或 $T_3$ 的核范数。若在一腿块上替换，则另一边至多二腿，展平为向量，Frobenius 范数由核范数控制。对 $j$ 求和即得 (32)。

利用 [drift.md](drift.md) 第 1 节的
$R^{-2}|N|\le C(\|\psi_m\xi\|_2|\xi|+|\xi|^3+|\xi|^2)$
和停前矩，得到
$\pi[(1+|\xi|^3)|N|]\le C R^2(1+\sqrt{\pi\|\psi_m\xi\|_2^2})$
。结合迹耗散，该项条件积分为 $O(1)$。用 (31) 及 Young 将 $Cl\, t_1 t_3$ 的平方项吸收入熵的 Hessian，剩余 $Cl^2 t_1^2$。其余项使用已有两项增益。积分终端熵非负，$k'$ 总质量至多 1，故 $\mathcal B(\sum_j\|U_j\|_1^2)\le Cl^2$，得到 (29)。所有过程在固定盒先局部化，再用矩和非负费用去局部化。

## 2. 在真实均值处定价缺口

用 $\Delta b=b_H(L,H)-b_H(L,m)$。先由 (30) 取 $f=|\xi|^4$。主漂移为
$4\pi|\xi|^2\xi^T\Delta b$，由收缩和线段积分至多
$-cR^2\pi[|\xi|^2\|\psi_m\xi\|_2^2]$。去掉的均值力 $\pi\Delta b=\pi N$ 在 (32) 已付。扩散和二次变差的绝对费用为 $C(n+t_1^2)$，交叉项为 $Ct_1t_3$，使用第 1 节的展平收缩。故对任意停时积分，使用停前四矩和 $k'$ 总质量，得到
$$
 \mathcal B(R^2\pi[(1+|\xi|^2)\|\psi_m\xi\|_2^2])\le Cl .       \tag{33}
$$
其中常数权的部分直接来自迹耗散。若窗口起点已触发停止，积分定义为零。其余情形在首次触及阈值时用连续性取得同一端点界。

再对 $V=\pi q^2-(\pi q)^2$ 使用 (30)。写 $a_M=\operatorname{Cov}_\pi(q,b_L)$，其 $j$ 分量为 $\operatorname{tr}(M T_{2,j})$。精确漂移为
$$
\begin{aligned}
 &4\pi[(q-a)\xi^TM(\Delta b-\pi N)]
    +8\pi|M\xi|^2+2\sum_j\pi(\xi^TMG_j)^2\\
 &\qquad -2\sum_j \operatorname{Cov}_\pi((q-a)\xi^TMG_j,b_{L,j})
    -\tfrac12 |a_M|^2 .                                         \tag{34}
\end{aligned}
$$
例如 $\pi Dq=0$ 消去均值移动对 $da$ 的创新修正，只在 $d(a^2)$ 留下最后一项。交叉项绝对值至多 $Ct_1(t_3+t_1)$，全体费用均已控制。由 (29)、(32)、端点界得
$$
 \mathcal B(\pi[(q-a)\xi^TM\Delta b])\le Cl.
$$

动能和质量项在该壳上逐点为 $O(R^2|\xi|^2)$。对局部三次势和主动项，沿用原损失文档的移频极化，逐场有
$$
 |\langle e\xi,b_{\rm nl}(\Phi_m+\xi)-b_{\rm nl}(\Phi_m)\rangle|
 \le C R^2(|\xi|^2+\|\psi_m\xi\|_2^2+R^{-1}\|\xi\|_4^4).
$$
这里空间四范由薄壳 (3) 控制。三次势直接展开，主动项以 $(1\pm e)\xi$ 极化 $\int vD\psi\cdot Dv$，对 $\psi=\psi_m,\xi/\sqrt R$ 分别用移频后壳界和 Young。导数落在 $e$ 上的项作一次分部积分，代价为 $C R^{-1}\|\psi\xi\|_2|\xi|$。因此乘 $|q-a|\le C(1+|\xi|^2)$ 后可用 (33) 绝对定价。局部减投影正是 $B_m$，证明 (28)。这一证法对固定乘子成立，未把变化的符号函数放进时间分部积分。

## 3. 交回原优化中心的精确范围

取原上游的损失 $f_{z,a}=A_0|\delta|^2+|\delta|^4+\lambda(R_z-a)^2$，$\delta=H-z$，$R_z=\delta^TM\delta$，$A_0\ge1$，$0<\lambda\le1$ 固定。停前在 $m$ 处比较给 $|z-m|\le C$，$|a|\le C$。于是
$$
 \mathcal B(|\operatorname{Cov}_\pi(R_z,b_L)|^2)
 \le C\,\mathcal B(t_2^2+t_1^2)\le Cl.
$$
这给出了 D-B01 的目标增益，连 $A_0$ 的幂也不需要。再记 $\mathcal H=\pi \partial^2_{z,a} f_{z,a}$，
$D_*=\operatorname{Cov}_\pi(\partial_{z,a} f_{z,a},b_L)/\sqrt2$。
Schur 补在 $z$ 方向至少 $2A_0 I$，消元系数有界，$aa$ 元是 $2\lambda$，故 $\|\mathcal H^{-1}\|\le C_\lambda$。展开三次梯度并用 (29) 给
$$
 \mathcal B(\operatorname{tr}D_*^T\mathcal H^{-1}D_*)
 \le C_\lambda(A_0^2+l^2).
$$
由实际优化包络公式，完整的动力学项有
$$
 \mathcal B\left(\pi[
 (2A_0+4|\delta|^2)\delta^T\Delta_z b+
 4\lambda(R_z-a)\delta^TM\Delta_z b]\right)
 \le C_\lambda(A_0^2+l^2),                                    \tag{35}
$$
其中 $\Delta_z b=b_H(L,H)-b_H(L,z)$。常力由优化条件消掉，端点损失为 $O(A_0)$，拉普拉斯为 $O(n A_0)$。式 (35) 在原始优化中心保留径向部分和缺口的联合符号。拆开时，局部方向项要**减去** $4\lambda\pi[(R_z-a)B_{\rm def}]$，不可把 (35) 误读为该单项的绝对值。取 $A_0$ 次幂任意小或对数增长即可。$m$ 自身方向 $2m^TMG$ 仍属于 D-B02。

以上结果均未使用相机噪声下的隐藏后验代替连续低历史。工程量到物理二次量的转换仍除 $R$。
