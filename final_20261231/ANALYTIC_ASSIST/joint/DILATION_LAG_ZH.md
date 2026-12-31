# R116 伸缩方向给出联合反馈的单个精确有号判据

**静态主动响应只需一个等时协方差、一条正向相关积分与原均值。** 在原零外场 M1 的每个固定盒上，真实条件电流与全部跨模反馈的和可以一次读出。这个公式直接给出零频消磁的充要条件。这里没有证明原大盒数据落在哪一侧。

保持原参数 $a=.18\sqrt3,\ \beta=-\tau,\ D=1/V$，$A=P|\nabla X|^2,\ q=\int X,\ f=q-m,\ m=Eq,\ s^2=E f^2,\ \chi=Vs^2$。定义三个当前完整场的标量
$$
 S=\tfrac12\int X^2,\quad
 B=9\int|\nabla X|^2-\beta\int X^2+\tfrac1{18}\int X^4,\quad
 C=\int X|\nabla X|^2 .
$$
原生成元给出两个显式多项式
$$
 \begin{split}
 LS&=-B+a C+N/V,\\
 LB&=\left\langle b,\ 18KX-2\beta X+\tfrac29 PX^3\right\rangle
       +D[18\,{\rm tr}K-2\beta N+\tfrac23 N\|X\|^2].
 \end{split}                                                   \tag{1}
$$
N 为实模数，$K=-\Delta$，$b$ 为原漂移。令 $C_F(t)=E[F(X_0)f(X_t)]$，$I_H(F)=\int_0^H C_F(t)\,dt$，$I=I_\infty$。方向固定为**初态的 F 对未来的 q**。

## 1. 原静态极限，允许同时沿质量曲线

对任意实数 $\sigma$ 定义 $B_\sigma=B-3a\sigma S$。则
$$
 \boxed{\quad
 6a\frac{R_a+\sigma R_\tau}{\chi}
   =\frac{C_{B_\sigma}(0)-I(LB_\sigma)-2D m}{s^2}.
 \quad}                                                       \tag{2}
$$
$\sigma=0$ 即用户关心的固定负质量、固定物理主动参数处的微扰。等式不需要外场响应恢复、时钟上界、边缘密度或任何隐藏流假设。在 $\chi\to\infty$ 时，$2Dm/s^2=2m/\chi=o(1)$，所以 $R_a=o(\chi)$ **当且仅当**
$$
 I(LB)=\operatorname{Cov}(B,q)+o(s^2).
$$
只要按 $s^2$ 归一后的等时协方差减有号滞后积分有严格正下极限，就排除两个反馈联合消磁。即使其他静态门槛无法使用，此式依旧成立。没有对 $I$ 取绝对值。

证明用[主线 R116](https://github.com/starpacker/TIRG/blob/200ac43962dae65b4bf9b95ed1f93533788ba455/final_20261231/ROUND_116_JOINT_SCHUR_MULTIPLE_WARDS/REPORT_ZH.md)式 (2) 的伸缩关系。注意该式去掉主动向量后恰为完整梯度 $\partial B$。于是
$$
 3a(R_a+\sigma R_\tau)=E\langle\partial B_\sigma,u\rangle-m,
 \qquad u=\partial(-L)^{-1}f .
$$
代入[正向分部](POLARIZED_ZH.md)式 (1) 立即得到 (2)。式 (1) 的 Laplacian 由实 Fourier 基的平方和精确给出。本证明将伸缩恒等式用于特定梯度配对，未将一般壳形变中的电流丢弃。

## 2. 直接检查条件电流与跨模项的和

令 $G=\int|\nabla X|^2$，$\bar G(q)=E[G\mid q]$，$k$ 为真实边缘 Stein 核，$J_\psi=E[j_0\psi\mid q]$，$w=u-E[u_0\mid q]e_0$。由[条件恢复公式](POLARIZED_ZH.md)和 (2)，
$$
 \boxed{\quad
 E[\bar G J_\psi]-D E\langle A-\bar G e_0,w\rangle
 =E[\bar G k]-\frac{C_B(0)-I(LB)-2Dm}{6a}.
 \quad}                                                       \tag{3}
$$
这一差式在同一个真实过程内成立，没有让隐电流和高模分别选择最坏符号。若要分开报告，先用正向分部式 (2) 恢复 $E[\bar G J_\psi]$ 再相减即可。$\bar G$ 可先用光滑有界测试逼近，固定盒由条件矩、Stein 二阶矩及 u 的二阶可积性成立。

## 3. 不取无穷窗，导数也能消掉

记 $u_t=\partial P_t f,\ F_t(W)=E\langle\partial W,u_t\rangle,\ A_t=E\langle A,u_t\rangle$。时长 H 的真实阶跃为 $A^{[H]}=\int_0^H A_tdt$。在每个 $H\ge0$，
$$
 \boxed{\quad
 6a D A^{[H]}= C_B(0)-2D m
 - E[S(X_0)b_0(X_H)]-a C_C(H)-I_H(LB).
 \quad}                                                       \tag{4}
$$
其中 $b_0=Lq$。所有量均是完整原场的标量观测，不需要宽度趋零的差分。给定时间网格时 $I_H$ 依旧是连续时间积分，需要单独的求积误差界。

证明取 $T=X\cdot\partial$，有 $[L,T]=(b-Db\, X)\cdot\partial+2D\Delta_X$。用 $E L(TP_t f)=0,\ E L P_t f=0$，并按漂移各项的次数分组，得
$$
 3a A_t=\tfrac d{dt}F_t(S)+F_t(B),\qquad F_0(S)=m .
$$
由乘积公式 $2D F_t(W)=-C_W'(t)-C_{LW}(t)$。积分后代入 (1)，$C_B(H)$ 恰好消掉，并用 $C_S'(H)=E[S(X_0)b_0(X_H)]$ 得 (4)。在 $H=0$ 右侧严格为零，可直接由 $E L(S f)=0$ 复核。固定盒混合使两个末端项趋零，返回 (2)。原三维尖球的 Jacobian 公共度量、矩与截断正则性见[原响应](../fixed_test/RESPONSE_WARD_ZH.md)。

## 4. 只有区间或有限历史时如何判定

若 $C_B(0),I_H(LB),m$ 分别有已认证区间，并有任何尾界 $|I-I_H|\le t_H$，则充分条件为
$$
 \underline C_B(0)-\overline I_H(LB)-2D\bar m-t_H>0 .
$$
为排除相对 $\chi$ 消失，左侧还须至少为 $\epsilon s^2$，$\epsilon>0$ 与体积无关。可取 $t_H=P_*e^{-H/P_*}\sqrt{{\rm Var}(LB)s^2}$，但当前 $P_*$ 在固定深负点不保证实用。若使用 (4) 作有限时间判定，必须保留两个末端量。冻结相机五帧不自动提供 B 或 LB，也没有提供这条时间积分的严格包络。

[check_dilation_lag.py](check_dilation_lag.py) 复核齐次次数、尖球迹、端点及缩放符号。未新增物理积分、未读取确认集。式 (2) 把大盒有号问题归到一个标量差，实际体积一致的差额仍未知。

