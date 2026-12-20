# 保留符号的传播损失与真实旋度的加权能量界

原连续稳态 A 的五帧读出满足 $F=S-\mathrm{Re}\,\mu(v\cdot r)$。在已列明的条件下 $S>3.88218\,10^{-6}$。$r$ 是真实生成元的有限时间非线性余项，仍未证明足够小。这里的静态正号不能推成 $F>0$。

## 一、两种精确消去

用[三角积分](../local/PROOF.md)式 (1) 选取一形式代表 $\alpha_h,\alpha_*$。下文 $a,d,c$ 同时表示动量 $(1,0,0),(-1,-1,0),(1,2,0)$ 和复坐标，$\mathrm d$ 为实场空间外导数。$k_i=9|i|^2$，$K$ 为对应算子。$L=\Delta+B\cdot\nabla$ 取真实漂移，$v=B-\nabla\log\mu$。定义

$$
\delta_B=-\sum_i(\partial_i+B_i)\iota_i,\quad
\mu(v\cdot\delta_B H)=\mu\langle\mathrm dB,H\rangle .
$$

求和用实正交基，$\iota_i$ 是内乘。第二式由分部，$v\wedge v=0$ 且 $\mathrm dv=\mathrm dB$。对恰当微分 $\mu(v\cdot\mathrm dG)=0$。在二形式上内积计 $i<j$，复数双线性延拓，估绝对值用 Hermitian 范数。由 $a+c+2d=0$ 且无相反腿，

$$
\alpha_*=2cd(B_d\,\mathrm da-B_a\,\mathrm dd)
=\delta_B(2cd\,\mathrm da\wedge\mathrm dd),\qquad
\langle\mathrm dB,\mathrm dX_i\wedge\mathrm dX_j\rangle
=2g(k_i-k_j)X_{i+j}.
$$

最后一项在球外取零，$g=.02$。故 $K_{00}=\mathrm{Re}\,\mu(v\cdot\alpha_*)=-.72\mathrm{Re}\,\mu(cdX_{a+d})$，与[原曲率](../../goal03_sigma/static/AUDIT.md)相同。

仅为构造试探解，令 $B^0=-Q(X-.824 e_0)$，$q_i=k_i+2.974$。在 $\alpha$ 的定义中用此 OU 生成元得上标 0。对 $f=(a,d,ad,d^2)$ 写速率 $p=(q_a,q_d,q_a+q_d,2q_d)$，$P=q_a+2q_d+q_c$。每个 $g_{ij} f_j$ 都是无收缩单项式，速率恰为 $P-p_i$。用原权 $W$，$h=.004$，

$$
H_{ij}=\sum_{uv}W_{uv}\int_0^1 e^{-uh[(1-t)p_i+t(P-p_i)]}dt
 \int_0^1 e^{-vh s p_j}ds.
$$

于是 $\alpha_*^0-\alpha_h^0=Acd^2\,\mathrm da+Dacd\,\mathrm dd$，其中

$$
A=-2q_d+q_d(3H_{12}+H_{32}+2H_{14})/3,\quad
D=2q_a-(3q_a H_{21}+(q_a+q_d)H_{23}+2q_a H_{41}-q_dH_{32})/3.
$$

取 $H=xcd\,\mathrm da\wedge\mathrm dd+y d^2\,\mathrm dc\wedge\mathrm da$ 及 $G=zacd^2$。要求上述差等于 $\delta_{B^0}H+\mathrm dG$，给出 $-q_d x+q_c y+z=A,\ q_a x+2z=D,\ -q_a y+z=0$。解为

$$
y=(A+q_d D/q_a)/P,\quad x=D/q_a-2y,\quad z=q_a y .
$$

[逐腿有理包围](trial.json)给 $x\simeq.01988589,\ y\simeq-.00075018$，对单个指数沿线段的积分使用 28、29 阶 Taylor 上下包，积分用精确单项式矩。定义

$$
r=\alpha_*-\alpha_h-\delta_B H-\mathrm dG
=(\alpha_*-\alpha_h)-(\alpha_*^0-\alpha_h^0)+\iota_{B-B^0} H .\tag{1}
$$

这里 $\delta_B$ 已放回全部真实漂移。因此**所有传播段与零时滞的线性比较项在余项内部一起消失**。没有把 $\mu$ 替换成高斯，也没有对真实非线性半群做无限 Taylor 展开。再次用分部，

$$
F=\mathrm{Re}\,\mu(v\cdot\alpha_h)
=(1-x/2)K_{00}-1.44y\,\mathrm{Re}\,\mu(d^2 X_{-2d})-\mathrm{Re}\,\mu(v\cdot r).\tag{2}
$$

第二个三模使用[固定边缘耦合](../t228/PROOF.md)的 $|T_{228}|<.00135534$。沿用 $K_{00}>5.4\,10^{-6}$，(2) 前两项的下端为 $3.88218816\,10^{-6}$。试探解的选取与比较高斯的拟合好坏无关，(2) 对原稳态是精确恒等式。

## 二、整个历史积分的稳态范数

设 $R=\|X\|^2,\ A_s=\langle X,KX\rangle,\ w=e^{\lambda R}$，$\lambda=.02634,\ \eta=.30$。对二形式，写 $D_{ij}=2-123\lambda+(1-\eta)(k_i+k_j)$。最小值 $5.06018$，因只有一个零模。对[真实平均拉回](../current/PROOF.md)的生成元 $\mathcal L^{(2)}$，有

$$
\mathrm{Re}\,\mu\langle\bar\psi,\mathcal L^{(2)}\psi\rangle/w
\ \le\ -\mu[w|\nabla(\psi/w)|^2]-\mu\!\sum_{i<j}D_{ij}|\psi_{ij}|^2/w . \tag{3}
$$

式中除以 $w$ 均在积分号内。逐分量对 $L(|\psi|^2/w)$ 用乘积法则，标量部分给 $Lw/(2w)$ 和负梯度项。$LR\le246-2R-1.9757 A_s$ 故 $Lw/w\le246\lambda-1.9757\lambda A_s$。在 $DB$ 对称部分加 $(1-\eta)K$，取两个正交单位向量的迹。用[正交卷积](../current/PROOF.md)常数 $C_*=35512/455$，上界

$$
 -2-\eta J+g\sqrt{C_* A_s J}\le -2+g^2 C_* A_s/(4\eta),
$$

$J$ 为这两个向量的空间梯度平方和。对实对称矩阵在二形式上的作用，对角化得最大特征值为两个最大特征值之和，故适用于任意复二形式。$1.9757\lambda\ge g^2 C_* /(2\eta)$ 给 (3)。

在 $L^2(\mu/w)$ 中拉回半群遂以至少 $\min D$ 的速率收缩。先对有限区间上的光滑数据求范数导数，使用[流导数和局部化](../current/PROOF.md)的指数矩去掉截断，再依稠密性延拓。令 $\Psi_T=\int_0^T\mathcal P^{(2)}_u b\,du$。由 $-\mathcal L^{(2)}\Psi_T=b-\mathcal P^{(2)}_T b$，(3) 和加权 Cauchy 后取极限，得

$$
\|\mathcal R b\|_{D,\mu/w}\le \|b\|_{D^{-1},\mu/w},\qquad
\mathcal R=\int_0^\infty\mathcal P_u^{(2)}du .
$$

这里 $\|b\|_{D,\mu/w}^2=\mu[\sum_{i<j}D_{ij}|b_{ij}|^2/w]$。结合[回溯恒等式](../current/PROOF.md)，对任意合格二形式试探 $k$，令 $b=\mathrm dr+\mathcal L^{(2)}k$，则

$$
|\mu(v\cdot r)-\mu\langle\mathrm dB,k\rangle|
\le C\|b\|_{D^{-1},\mu/w},\quad
C^2=\mu\left[w\sum_{i<j}|\mathrm dB_{ij}|^2/D_{ij}\right].\tag{4}
$$

这把整个无限回溯转化为真实稳态的单时刻余项范数。取 $k=0$ 时没有额外静态费用。

## 三、可检验的充分条件

[有理复算](coercive.py)将 $C^2$ 写成 $\sum_l m_l\,\mu[w|X_l|^2]$，其中 $m_l=\sum_{i+j=l}2g^2(k_i-k_j)^2/D_{ij}$，按有序对计且跳过同指标。取 $M=\max m_l$。由[得分投影](../../goal03r7/THEORY.md)应用到中心化坐标，$\operatorname{Var}X_l\ge p_l=(1+k_l+4.313/2+1.631/4)^{-1}$。这里按每个复模的两实向平均，零模则用实均值。用[均值和总功率](../../goal03r14/REPORT.md)及 $m_0=0$，

$$
 C^2\le M(\mu[wR]-.654^2)-\sum_l(M-m_l)p_l .
$$

[六阶耦合](../ten/PROOF.md)给 $\mu R^3\le[(E_\gamma R^3)^{1/6}+.4762]^6<275.507$，高斯三阶原点矩按累积量直接计算。二阶用 Cauchy，四阶起用[径向递推](../../goal03_sigma/static/AUDIT.md)，指数和 64 项以外分奇偶作几何上包。得 $\mu[wR]<5.407,\ C<2.061044$，无权二范费用乘子小于 .916230。

由 (2) 和 (4)，$\|\mathrm dr\|_{D^{-1},\mu/w}<1.88360\,10^{-6}$ 足以判正。亦可用 $\|\mathrm dr\|_{L^2(\mu)}<4.23713\,10^{-6}$ 或 $\|r\|_{L^2(\mu)}<3.03770\,10^{-6}$，最后用 $\|v\|_2\le\sqrt{1.631}<1.278$。允许先将 $r$ 按立方群平均并取实部，因符号期望不变。三条均为本试探解的充分条件，未证明任一满足。没有把足够精度当成必需精度。

本节采用原曲率及六阶耦合的条件事件，见[统计与数值保护](../REPORT.md)。无新抽样。回溯积分未截断，真实非线性余项未清偿。初态与时间步仍见[三律账](../budget.json)，式 (2) 只对连续稳态成立。
