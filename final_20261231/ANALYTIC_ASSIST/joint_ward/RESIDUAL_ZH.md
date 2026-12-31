# 真实得分代表的梯度误差与四阶涨落联合上界

在原零外场 M1、原尖球、$a=.18\sqrt3$ 下，可以用全态真稳态的得分显式构造场 $U$，使 $\nabla X$ 与 $\nabla U$ 的均方差在整个质量窗小于 .022452。该误差可与同一全场的四阶涨落联合约束，供真实响应的配对使用。未改变物理场或动力学。

## 1　变量及结论

空间归一化，$D=1/V$，$K=-\Delta$，$\partial$ 为保留模的实坐标微分。记真实稳态密度 $\rho$，$S_i=\partial_i\log\rho$，$K e_i=k_i e_i$，$e_i$ 为归一化实 Fourier 基。定义
$$
 U=-D\sum_i d_i S_i e_i,\qquad
 g=D\sum_i k_i d_i,\quad J_2=D\sum_i k_i d_i^2,\quad J_4=D\sum_i k_i^2 d_i^2.
$$
$d_i$ 在每个半径壳恒定。记
$$
 (m,z,C_3,Q,G)=E\int (X,X^2,X^3,X^4,|\nabla X|^2),\qquad
 d=Q-z^2,\qquad \epsilon=E\|\nabla(X-U)\|^2.
$$
$d$ 是单点平方的方差，和壳权 $d_i$ 分开。对充分大的盒长，全部下述不等式严格成立。

| 质量 $\beta=-\tau$ | $g$ 下界 | $J_2$ 上界 | $J_4$ 上界 | $\epsilon$ 上界 | $\epsilon+.004d$ 上界 | $\epsilon+.006d$ 上界 |
|---|---:|---:|---:|---:|---:|---:|
| $[0,.234]$ | .419621 | .097887 | .044547 | .022452 |  |  |
| .234 | .419621 | .089837 | .042463 | .022421 | .064415 | .086347 |
| .15625 | .423254 | .092292 | .043159 | .016527 | .046445 | .061929 |

权的选取见 [check_residual.py](check_residual.py) 中的 ROWS。取大于等于 $\beta$ 的最小表列值 $t_*$，128 个等宽半径壳分别用中点半径的平方 $k$ 选权。令 $y=9k-t_*, z_*=1.7+9t_*, Q_*=5+70t_*$，将
$$
 \omega=\sqrt{y^2+yz_*/3+Q_*/36+4a^2 k\cdot .45/3},
 \qquad d_i=2/(y+z_*/6+\omega)
$$
依次向下截到六位小数。$z_*,Q_*,.45$ 仅选权。各积分仍在整壳上进行。

## 2　噪声分部与同一余项

以下在任意质量和体积子列上取收敛子列，固定选权行，极限记号不变。$n=4\pi/3$，$\int_* f=4\pi\int_0^1 r^2 f(r^2)\,dr$。沿用 [单点 Fisher 与 virial](../fixed_bias/BIAS_ZH.md) 第 1–3 节。
在真稳态上，该文末窗布朗积分 $Z_i$ 的条件均值 $E[Z_i\mid X]=-S_i$ 由任意光滑紧支撑测试分部得到。故将整段末窗的代表换成 $U$，平方代价只减不增。直接分部有
$$
 E\langle U,KX\rangle=g,\qquad E\langle X^2,KU\rangle=2mg,\qquad
 E\int U f(X)=\left(\int_* d_i\right) E\int f'(X).
$$
前两式在每个固定盒也成立，末式固定盒时将积分常数换成 $D\sum_i d_i$。令 $Y=(1,z,Q,G)$，按实际 $\beta$ 写
$$
 I(k)=\frac{(9k-\beta+\omega)^2}{4\omega}
 +\frac{9k-\beta+\omega}{12\omega}z+\frac{Q}{144\omega}
 +\frac{a^2 kG}{3\omega}.
$$
定义仿射式的系数 $B,H$ 使
$$
 B\cdot Y=\frac{\int_* d_i^2 I}{(\int_* d_i)^2},\qquad
 H\cdot Y=2g-\int_* k d_i^2 I.
$$
先按固定末窗取大盒极限，再取窗长趋于无穷。条件投影和原文式 (3)–(4) 给
$$
 0\le\epsilon\le h=G-H\cdot Y,\qquad E\int U^2\le(\int_* d_i)^2 B\cdot Y.
$$
允许将 $B$ 逐项上包、$H$ 逐项下包。真实 virial 和平均漂移等式保持
$$
 Q+162G=18n+18\beta z+9a E\langle X^2,KX\rangle,
 \qquad C_3=18\beta m+18aG .
$$
因 $K$ 谱至多为 1，
$$
 E\langle X^2,KX\rangle\le2mg+\sqrt{d h}.
$$
保留 $h$ 的代价，按任一 $r>0$ 取 $\ell=81a^2/(4r)$，则
$$
 Q+162G\le18n+18\beta z+18amg+r h+\ell(Q-z^2).             \tag{1}
$$
原文式 (5) 使用 $r=162$，这里为控制余量另选约 30。

## 3　同时消去原场矩

取表中四次势 $P(x)=\sum_{i=1}^4 p_i x^i$ 及通过整数 Riccati 检查的 $E_*$。原单点检验给
$$
 E_*\le B\cdot Y+(p_1+18\beta p_3)m+p_2 z+p_4 Q+18a p_3 G .   \tag{2}
$$
令 $\alpha=(1-H_3)^{-1},\ e=\alpha(H_0,H_1,H_2)$，故
$G=e\cdot(1,z,Q)+\alpha h$。取
$$
\begin{aligned}
 v&=(18n,18\beta,\ell-1)-162e,\quad a_0=162\alpha-r,\\
 c&=B_3+18a p_3,\qquad
 f=(B_0-E_*,B_1+p_2,B_2+p_4)+c e,\quad a_1=c\alpha .
\end{aligned}
$$
给定 $\delta=0,.004,.006$，选
$$
 \lambda=-\frac{v_2+\delta a_0}{f_2-\delta a_1},\qquad
 A=a_0-\lambda a_1,\qquad M=(18ag+\lambda(p_1+18\beta p_3))_+ .
$$
程序逐项验证 $\lambda,A>0$。将 (1) 与 $\lambda$ 倍 (2) 的非负剩余相加，$Q$ 系数变成 $-\delta A$。由已证 $0<m\le\sqrt z\le.75+z/3$，得到
$$
 \boxed{\quad
 \epsilon+\delta d\le h+\delta d\le
 \frac{v_0+\lambda f_0+.75M+(v_1+\lambda f_1+M/3)z-(\ell+\delta A)z^2}{A}.
 \quad}                                                       \tag{3}
$$
保留 $z$ 时可直接用脚本 cap 的第二个返回值 $(c',b',q')$，右端即 $c'+b'z-q'z^2$。第一节的表用实轴上抛物线最高点。

## 4　闭区间与算术

固定选权时 $I(k)$ 对 $\beta$ 凸。将 $B,H$ 在每段端点作定向有理外包后线性内插，仍分别是上界、下界。第 2、3 号系数与 $\beta$ 无关，故 $\alpha,\lambda,A$ 及二次项系数全段不变。固定 $z\ge0$ 时 (3) 的右端为仿射式加非负系数乘仿射式的正部，只须核验端点。额外 $\delta>0$ 的两列只用给定质量点。所有外包先计算 $c$ 的上界，再在代入 $G$ 前作为固定系数，不根据 $e_i$ 的符号重复放松。积分用每壳上述多项式的精确原函数，复用单点证明的 $\pi,a$ 外包和 [均方场证书](../fixed_bias/check_energy.py) 的整数验证。严格余量由子列反证返回充分大有限盒。

复算用 python3 -B joint_ward/check_residual.py，在本组解析材料根目录执行。检查只含有理算术和确定性单点不等式，没有新增物理积分或访问确认集。得分场可以和实际响应任意相关，使用这些二矩时仍需控制同位置的响应乘子。
