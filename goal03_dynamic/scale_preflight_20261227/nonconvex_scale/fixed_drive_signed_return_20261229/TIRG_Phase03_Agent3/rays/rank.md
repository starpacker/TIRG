# 一　同一相机内排除二次抵消

## 1.1　模型与输入

三维 M1 原实正交 Galerkin 坐标，保留零模、原球 $|k|\le R$ 和两相机全部正余弦分量。$K_k=9|k|^2$，空间积分按体积归一，$P$ 是原投影。在被动基点附近考虑两个裸漂移方向
$$
 L=L_0+V\cdot\nabla,\quad L_0=\Delta-\nabla U\cdot\nabla,\quad
 U=U_2+U_4=\tfrac12\langle\phi,(K+r)\phi\rangle+\tfrac{u}{24}\int\phi^4,\qquad u>0,
$$
$$
 V=jV_J+\ell V_\lambda,\quad V_J=-2P(\phi K\phi),\quad
 V_\lambda=2P(\phi K\phi)-\beta=\nabla_\phi\int\phi|\nabla_x\phi|^2,\quad
 \beta=P|\nabla_x\phi|^2=-V_J-V_\lambda .
$$
$r$ 固定，外场为零。原物理方向为 $j=\ell=-g_R$。$j$ 为裸源系数，$J_B=\sqrt{H_B}$ 为观测统计量。$a=(1,0,0), b=(1,1,0), c=(1,2,0), e=(0,1,0)$。A 取 $abc$，B 在空间轴置换后取 $ebc$。这是两相机各自的边际检验。

用到协作分支 76df5ee 的 [被动分数导数渐近](https://github.com/starpacker/TIRG/blob/76df5ee1d622f109eff897e7edc7a209d19e7b19/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_field_actual_sum_leg/ACTUAL_PASSIVE_SCORE_DERIVATIVE_TAIL_CAMERA_ZH.md) 和 [R4–6 隐藏图计算](https://github.com/starpacker/TIRG/blob/76df5ee1d622f109eff897e7edc7a209d19e7b19/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/fn_field_actual_sum_leg/ACTUAL_R4_WEAK_A_HIDDEN_GRAPH_DECOMPOSITION_ZH.md)。本包复算其 $(c,b)$ 行，新增同一台 A 的 $(c,a)$ 行，并在 B 的纯 $c$ 射线上求到四阶。

令 $\mu\propto e^{-U}$。稳态密度相对 $\mu$ 的一阶项为 $s$，二阶项写成 $q+s^2/2$。记 $k=V-\nabla s$。稳态方程给
$$
 L_0 s=\operatorname{div}_\mu V,\qquad
 \operatorname{div}_\mu k=0,\qquad L_0 q=k\cdot\nabla s .
$$
按齐次多项式记项，二次项包含 Taylor 因子。概率流除以 $\mu$ 的一、二阶项分别为 $k$ 和 $sk-\nabla q$。第二节证明系数存在，以上微分可先对紧支测试取弱形式，再用椭圆正则性识别。对合 $\mathscr R\phi(x)=-\phi(x+\pi e_1)$ 在角坐标下固定 A，交换驱动号。故 A 的一阶分布和一阶流均为零。二阶流除以被动边际密度恰是
$$
 v_A^{[2]}=E_\mu[(sk-\nabla q)_A\mid X_A] .
$$
纯 $V_\lambda$ 可逆，所以只有 $j^2,j\ell$ 两列。要排除相消须证明两列线性无关。

## 1.2　从相互作用被动基点到齐次方程

记 $G=\nabla U_4,H=DG$，$\dot\Phi=-G(\Phi)$。两个非零三角多项式之积不恒零，有限维紧性给 $H(x)\succeq c_R |x|^2 I$。定义
$$
 S(x)=\int_0^\infty \langle V,G\rangle(\Phi_\tau x)\,d\tau,\qquad
 Q(x)=-\int_0^\infty [(V-\nabla S)\cdot\nabla S](\Phi_\tau x)\,d\tau .
$$
$S,Q$ 为三次和二次齐次。以 $D\to\infty$ 表示场振幅。被动分数渐近为
$$
 D^{-3}s(Dx)\longrightarrow S(x)\quad(C^2_{\rm loc}),\qquad
 D^{-2}q(Dx)\longrightarrow Q(x)\quad(C^1_{\rm loc})\qquad (x\ne0).
$$
说明这一输入为何适用于所有二次源。对首个中心化 Poisson 源 $f=\operatorname{div}_\mu V$ 取 $s=-\int_0^\infty P_t^0 f\,dt$。五次项为 $-V\cdot G$。在 $t=\tau/D^2\le1$ 用 $Z_\tau=X_t/D$，线性漂移和噪声各带 $D^{-2}$。径向矩不等式 $L_0|X|^{2p}\le C_p-c_p|X|^{2p+2}$ 给紧初值上 $\|Z_\tau\|_p\le C_p(1+\tau)^{-1/2}$。一阶初值变分有界，二阶由 $\int_0^\tau C|Z_v|dv$ 控制。故缩放被积式 $D^{-5}E f(DZ_\tau)$ 至二阶导数依次受 $C(1+\tau)^{-5/2},C(1+\tau)^{-2},C(1+\tau)^{-3/2}$ 控制。紧时间局部化后取极限。物理时间 $t\ge1$ 的尾项先以四分之一时长把多项式变成有界函数，径向矩界和球内正转移密度给全空间共同小概率分量，故中心化余段指数衰减。对另两段用初值变分的 Bismut 公式，二阶项只需一阶平滑和二阶流变分的二矩，后者由 $\int_0^{1/4} C t^{-1/2}dt$ 控制。这部分在缩放后为零。第二个源增长至多四次，一阶导数至多三次，同理得到 $Q$ 的结论。先在真实被动点取响应，再作大场极限。

确定性 $S$ 在环带上为 $C^3$。沿 $\Phi_\tau$ 有 $|\Phi_\tau|\asymp(1+\tau)^{-1/2}$，一阶传播从 $v$ 到 $\tau$ 至多 $C[(1+v)/(1+\tau)]^\eta$，某个 $0<\eta<1/4$。二、三阶变分依次为 $O((1+\tau)^{1/2-2\eta})$、$O((1+\tau)^{1-3\eta})$。五次被积式的三阶导数为 $O((1+\tau)^{-1-3\eta})$。同理，$Q$ 的四次被积式在球面上 $C^2$，二阶初值导数受 $C(1+\tau)^{-1-2\eta}$ 控制，故 $Q\in C^2$。

给定非零可见场 $Dz$，记 $x_*(z)=z+y_*(z)$ 为 $U_4$ 在该切片的唯一极小点，$h$ 下标指隐藏空间。$P_hG(x_*)=0$ 且 $H_{hh}>0$。被动隐藏偏移 $D(X_h-D y_*)$ 的极限为协方差 $H_{hh}^{-1}$、均值 $-H_{hh}^{-1}P_h\nabla U_2(x_*)$ 的高斯。沿切片 $\|x\|\ge\|z\|$ 给矩支配。A 的 $x_*$ 为 $\mathscr R$ 偶，记偶、奇空间为 $E,O$，分别含第一动量指标奇、偶的模。极限偏移的奇块均值为零。$s,k_A$ 在整个偶空间为零。沿隐藏偏移展开，利用上述导数界和矩收敛有
$$
 \lim_{D\to\infty}D^{-1}v_{A,i}^{[2]}(Dz)
 =F_i=\langle i,DV[w]\rangle-\langle D_i d,w\rangle-\partial_iQ,\qquad
 d=P_O\nabla S,\quad w=H_O^{-1}d .
 \tag{1}
$$
$i$ 为相机内测试方向，右侧在 $x_*$ 取值，偏导在全场固定隐藏坐标下取。B 则直接给静态分数极限 $S(x_*)$ 和一阶流除以被动边际后的极限 $P_B(V-\nabla S)(x_*)$，缩放分别为 $D^{-3},D^{-2}$。

## 1.3　A 的两条独立限制

设 $C_i=\cos(i\cdot x)$，内部运算用 $u=6$，故 $G=P\phi^3$。$R=3,4,5,6$ 时 $3c$ 都在球外，$x=C_c$ 满足 $G(x)=\alpha x,\ \alpha=3/4$。考虑 $z=C_c+tC_i,\ i=b,a$，分别保留 A 的全部模。隐藏极小图为
$$
 x_*(z)=x+t k_i+t^2 l_i+O(t^3),\quad
 k_i=C_i-H_{hh}^{-1}P_h H C_i,\qquad l_i=-H_{hh}^{-1}P_h(3x k_i^2).
$$
$R=3$ 时 $b,c$ 的切片图恒为零，因为 $2b-c=a$ 可见。对 $a,c$ 切片或较大截断重新求图。

令 $W=Q+\tfrac12\langle d,H_O^{-1}d\rangle$。把 (1) 加上可见梯度 $\nabla_z(W\circ x_*)$ 后，得到同旋度的一次齐次向量
$$
 B_i=\langle i,DV[w]\rangle-\tfrac12\langle w,(\partial_i H_O)w\rangle+
 \langle P_h\nabla W,\partial_i y_*\rangle .
 \tag{2}
$$
纯 $c$ 点的 $P_h\nabla W=0$。平移和反射对称性使偶空间内梯度只能含平行 $c$ 的奇数倍余弦，$3c$ 起全在球外，$c$ 本身可见。程序也逐模核验。图为一次齐次，故 $\partial_c y_*=-t^2 l_i+O(t^3)$，(2) 最后一项对 $c$ 分量的二次系数无贡献，导数为 $O(t^2)$。前两项仍须保留 $k_i,l_i$ 对 $x_*$ 的改动。

对每个 $i$ 都有保持 $c$ 且翻转 $i$ 的平移。令 $C_{c,i}=[t^2]B_c(C_c+tC_i)$。$B_c$ 去图项后为 $C^2$ 且为偶，$B_i$ 为 $C^1$ 且为奇。因此
$$
 \partial_i B_c=2C_{c,i}t+o(t),\qquad \partial_c B_i=B_i-t\partial_i B_i=o(t).
$$
任一系数非零即否定 (1) 在全相机上恒零。只在极限向量上取旋度，没有交换真实流的导数与大场极限。

求值用 $G\cdot\nabla S=V\cdot G$。在偶空间上
$$
 H_Od+Dd\,G=R_d=H_OV+P_O(DV)^*G .
$$
记 $L=Dd,T=D^2d$。在纯射线上
$$
\begin{aligned}
 (H_O+2\alpha I)d_0&=R_d,\\
 (H_O+\alpha I)L+L H_E&=R_d'-H_O'd_0,\\
 H_O T(v,w)+T(H_Ev,w)+T(v,H_Ew)
 &=R_d''(v,w)-H_O''(v,w)d_0\\
 &\quad -H_O'(v)Lw-H_O'(w)Lv-LD^2G(v,w).
\end{aligned}
$$
最后一式只需 $d\in C^2$。先写 $Dd(y)G(y)=2\alpha d(y)+Dd(y)(G(y)-\alpha y)$，括号在基点为零，取二阶 Taylor。取 $d_1=Lk_i,\ d_2=Ll_i+T(k_i,k_i)/2$，逐阶解 $H_Ow=d$ 并代回 (2)。转置用真实余弦内积，常数模权重为 1，其余为 $1/2$。反射与第三轴平移使这些输入的导数都留在平面余弦空间。所有乘法按物理顶点最后截断。

下表行依次为 $(c,b),(c,a)$，列依次为 $j^2,j\ell$，后者含两种放置。换为 $\sqrt2\cos$、$u=1$ 后系数乘 $12$，一般 $u$ 再除以 $u$。由 graph.py 得

| $R$ | 第一行 | 第二行 | $\det M_A$，$u=1$ |
|---|---|---|---:|
| 3 | $(105246/25,-10206/5)$ | $(11202,-5328)$ | $10887372/25$ |
| 4 | $(481657887/19600,-213597/14)$ | $(11202,-5328)$ | $48970363104/1225$ |
| 5 | $(-1761495174/13175,78003)$ | $(-107917380/289,3459348/17)$ | $430231721721948/223975$ |
| 6 | $(-534737061747/3822025,157533012/1955)$ | $(-107917380/289,3459348/17)$ | $105221655552723444/64974425$ |

独立算法 two_rays.py 在 $R=3$ 用 $(c,b),(b,c)$，第二行换成 $(371160/1519,4104/7)$，行列式为 $16095573504/5425$。两行分别会在 $\ell/j=1949/945,-5155/12369$ 处消失，无法一起消失。纯 $b$ 点的 $a,c$ 被 Hessian 耦合，必须同时计算。上表任一盒的两列若在实际 A 的二阶流中相关，则 (1) 的相同线性组合恒零，故 (2) 两个系数的相同组合均零，违背行列式非零。被动边际处处正，乘回密度后依然线性无关。这里没有把 A 改成仅测两模的相机。
