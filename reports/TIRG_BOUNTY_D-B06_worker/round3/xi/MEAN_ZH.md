# D-B06　零外场的主动均值不能在一段负质量窗内消失

原正驱动 M1 的均匀平均场在一个包括负质量的区间有严格正下界。此处不假定三点偏度小、反馈自平均、Gibbs 定态、低模混合或薄壳收缩。非零均值仍可能叠加发散的中心化涨落，故这只排除了该区间内均值为零或负值的临界候选。

## 1　定理

沿用 D-B06 前轮 SCALE_ZH.md。实 Fourier 球 $|k|\le R$，空间 Haar 平均写作 $\int$，$D=\nabla/R,\ K=-9D^2,\ V=R^3,\ a=9\sqrt3(.02)$。正号主动臂的原连续稳态为
$$
 d\psi=(-K\psi-\tau\psi-\Pi\psi^3/18+a\Pi|D\psi|^2)ds+\sqrt{2/V}\,dB,
 \qquad \tau=r_R/R^2.
$$
沿任意 $\tau_R\in[-.075,1]$，
$$
 \liminf_{R\to\infty}m_R>.015,\qquad m_R=E\int\psi .
 \tag{1}
$$
负号臂由反场得相反上端。$m_R$ 是本篇的主动平均，不能混用 D-B04 的参照精度。$R$ 是 UV 截断指标，未用来代替 $\xi$。以下括号 $\langle\cdot\rangle$ 表示真联合期望再作空间积分。

## 2　同噪声比较恒等式

在同一布朗噪声上加一个仅用于比较的 OU 场 $y$，漂移 $-(K+r)y$，噪声相同，$r>0$。两个边缘取各自稳态，联合稳态可由时间平均取弱极限构造。有限维扩散由四次径向负漂移排除爆炸，联合 Feller，两个固定边缘保证紧性。有限矩足以对多项式用 Itô。$y$ 与 $\psi$ 不独立。令 $w=\psi-y$，$m=m_R$，$A=18a$。因为 $w$ 的噪声严格抵消，用 $(w-1)^2/2$ 作稳态测试，得
$$
 \langle(w-1)(\psi^3+18\tau\psi-18r y)\rangle+162\langle|Dw|^2\rangle
 = A\langle(w-1)|D\psi|^2\rangle .
 \tag{2}
$$
$w-1$ 在原球内，两项正交投影在配对中均可严格去掉。这里的 1 只是测试常数，没有向原动力学加入均匀源。

记 $v_R=\langle y^2\rangle$，$g_R=\langle|Dy|^2\rangle$。由精确 OU 方差与 Riemann 极限，
$$
 v_R\longrightarrow v=\frac{4\pi}9[1-\sqrt{r/9}\arctan(3/\sqrt r)],\qquad
 g_R\longrightarrow g=(4\pi/3-rv)/9<.466.
$$
写 $H=|Dy|^2-g_R$。单点梯度在比较律下是各向同性三维高斯，故 $\langle H^2\rangle=2g_R^2/3<.145$（充分大 $R$）。右侧分解为
$$
 A(m-1)g_R + A\langle wH\rangle +
 2A\langle(w-1)Dy\cdot Dw\rangle + A\langle w|Dw|^2\rangle-A\langle|Dw|^2\rangle .
 \tag{3}
$$

## 3　梯度能量与零均值源

令 $d=A^2/648=.0486$，$i=.30,\ j=.54,\ k=.16,\ u=.055$。三项按 $i+j+k=1$ 分配 $162\langle |Dw|^2\rangle$。首先
$$
 \langle w|Dw|^2\rangle=-\tfrac12\langle w^2 D^2w\rangle,\qquad
 \langle |D^2w|^2\rangle\le\langle|Dw|^2\rangle.
$$
故其费用为 $d\langle w^4\rangle/(4i)$。其次，混合项费用为
$$
 \frac{4d}j\langle(w-1)^2|Dy|^2\rangle
 \le\frac{4d}j\left\{g_R(\langle w^2\rangle-2m+1)-2\langle wH\rangle+
 u\langle(w^2-1)^2\rangle+\frac{.145}{4u}\right\}.
$$
这一步使用 $\langle H\rangle=0$。保留 $-2\langle wH\rangle$ 后，余下同一项的系数变成 $A-8d/j>0$。

记 $H_p$ 为 $H$ 的 Fourier 系数。$E|H_0|^2=O(1/V)$ 由 OU 模功率平方求和得，故 $\langle wH_0\rangle=o(1)$，因为原稳态二阶径向矩在所给窗内一致有界。非零部分用
$$
 B_R=\sum_{0<|p|\le R}\frac{R^2}{|p|^2}E|H_p|^2.
$$
由高斯四次配对及 $|k\cdot l|^2\le|k|^2|l|^2$，
$$
 E|H_p|^2\le\frac2{81V^2}\#\{k,l\in B(0,R)\cap\mathbb Z^3:k+l=p\}.
$$
格点用单位立方体增厚，交体积除 $V$ 一致为两个单位球交体积加 $O(R^{-1})$ 的上界。$|p|\le\delta R$ 的非零部分贡献 $O(\delta)$，用单位厚度壳点数 $O(j^2)$ 即得。其余 Riemann 求和，以两球帽公式得
$$
 \limsup B_R\le\frac{8\pi^2}{81}
 \int_0^1 (4/3-t+t^3/12)\,dt
 =\frac{8\pi^2}{81}(4/3-1/2+1/48)<.85.
$$
壳 $B(0,R)$ 在此为闭球。于是 $|\langle wH\rangle|\le\sqrt{B_R\langle|Dw|^2\rangle}+o(1)$，其余费用为 $(A-8d/j)^2 .85/(648k)$。

取 $G=.466,\ A_+=5.6121$，
$$
 c_0=\frac{4d}j\left(G+u+\frac{.145}{4u}\right)+\frac{(A_+-8d/j)^2 .85}{648k},
 \quad c_2=\frac{4d}j(G-2u),\quad c_4=\frac d{4i}+\frac{4du}j,\quad \beta=1-c_4.
$$
合并 (2) 与 (3)，丢弃 $-A\langle|Dw|^2\rangle$，得
$$
 \left\langle (w-1)(\psi^3+18\tau\psi-18r y)-c_4 w^4-c_2 w^2 \right\rangle
 \le [A-8d/j]g_R m-A g_R+c_0+o(1).
 \tag{4}
$$

## 4　三维矩阵证书

令 $L$ 为待选实数。把式 (4) 左端被积函数加 $Lw$，去掉纯 $y$ 奇多项式（其边缘均值严格为零），得到
$$
 P=\beta w^4+(3y-1)w^3+(3y^2-3y+18\tau-c_2)w^2+
 [y^3-3y^2+18(\tau-r)y+L-18\tau]w .
$$
取 $x=(w^2,wy,w)^T,\ z=(y^2,y,1)^T$。取有理正定 $M$ 与 $D_*$ 使
$P=x^T M x+2 x^T D_* z$。具体构造如下，$a_0,b_0,f_0,e,l,h$ 六数取自 sync.py 的 data 行。
$$
 M_{1,:}=(\beta,3/2,-1/2),\qquad
 M_{2:3,2:3}=
 \frac{M_{2:3,1} M_{1,2:3}}\beta+
 \begin{pmatrix}a_0&0\\b_0&f_0\end{pmatrix}
 \begin{pmatrix}a_0&b_0\\0&f_0\end{pmatrix},
$$
$$
 D_*=\begin{pmatrix}
 (3-M_{22})/2&-3/2-M_{23}&(18\tau-c_2-M_{33})/2\\
 1/2&e&l\\
 -3/2-e&9(\tau-r)-l&h
 \end{pmatrix},\qquad L=2h+18\tau .
$$
逐项相乘即可核对，$a_0 f_0\ne0$ 保证正定。令 $J=D_*^T M^{-1}D_*$。完成平方得 $P\ge-z^TJz$，所以
$$
 [L+(A-8d/j)g_R]m\ge
 A g_R-c_0-[3v_R^2J_{11}+v_R(2J_{13}+J_{22})+J_{33}]+o(1).
 \tag{5}
$$

| $\tau$ 端点 | 比较率 $r$ | 右端极限下端除左系数上端 |
|---:|---:|---:|
| $-.075$ | $.08$ | $.015521$ |
| $.25$ | $.08$ | $.070912$ |
| $.25$ | $.6$ | $.019577$ |
| $1$ | $.6$ | $.029150$ |

所有端点 $L>0$，左系数上端取 $L+(A_+-8d/j)G$。sync.py 只做有理算术、整数根号、反正切交错界和三阶矩阵配方，端点结果向下舍入。对同一个 $r$ 的两个端点，取两份逐场下界 $P\ge-z^T J z$ 的凸组合。$P$ 对 $(\tau,L)$ 仿射，故该界可用在中间质量的真实同步联合稳态。无需对不同 $\tau$ 的稳态分布插值。由此得到 (1)，舍入与渐近留量已保留。

这项推导对真实主动场给出零外场平均的非零下端。辅助 OU 是相同噪声下的数学测试，未使用高斯替代真实稳态，也没有新的物理积分、实验或确认数据。它尚未证明中心化的 $\xi$ 是否发散。

