# 单独零模的时序算子能分开真实主动项、三次项与外场

**主结论。** 原 M1 的完整连续零模时序律里，存在只用“乘零模”和“对时差求导”的有限算式，单独提取真实的 $a\|\nabla X\|^2$、$\int(X-q)^3$、$\|X-q\|^2$，并精确给出独立外场。公式在作用到常函数之前已是全场上的算子恒等式。因此任意隐藏分布、起始时刻及观测前后的权都适用。它还给出任一固定盒内，原热驱动向整个零模历史的投影在任意有界频带上严格非零的证明，见[驱动下界](VISIBLE_ZH.md)。

提取的对象是多时刻联合矩中插入的物理量，不能由此声称能在单条低轨道上逐点反演高场。本文仅作生成元证明，不调用实际档案，也不把连续高阶时差导数当作冻结相机的测量。

## 1. 让原生成元和乘法保留顺序

全场扩散系数 $D=R^{-3}$。作正交分解
$$
 X=q+z,\quad q=\int X,\quad \int z=0,\qquad
 Z=\|z\|^2,\quad G=\|\nabla z\|^2,\quad T=\int z^3 .
$$
这里 $z$ 是空间场，与频率无关。考虑可加、空间均匀的测试外场 $\theta(t)$，原模型取 $\theta=0$。所有质量和主动参数保持原值。置 $c=1/18$，并以 $H$ 表示去掉零模后的正交投影。真实漂移的两块恰为
$$
 \begin{aligned}
 h&=A+Bq-cq^3,\qquad A=\theta(t)+aG-cT,\quad B=\beta-Z/6,\\
 g&=g_0+g_1 q+g_2 q^2,\qquad
 g_1=-H z^2/6,\quad g_2=-z/6,\\
 g_0&=(-9K+\beta)z-H z^3/18+aH|\nabla z|^2 .
 \end{aligned}
$$
$H$ 包含原尖球截断。记扩展生成元及乘法算子为
$$
 \mathcal L=\partial_t+D\Delta_X+h\partial_q+g\cdot\partial_z,
 \qquad Q=M_q,\quad M_f u=f u .
$$
$\partial_z$ 是有限维状态梯度。下面的算式只需 $\mathcal L,Q$、单位算子和已知 $\beta,D$。定义 $[A_1,A_2]=A_1A_2-A_2A_1$，并置
$$
 P=[\mathcal L,Q],\qquad \mathcal D S=[P,S]/(2D),
 \qquad C_j=\frac{4D}{j!}\mathcal D^j\mathcal L .
$$

首先构造
$$
 V_4=C_4+\frac{15}{324}Q^2,\qquad
 V_3=C_3-4Q V_4+\frac{20}{324}Q^3 .
$$
它们都是纯乘法算子，精确值为
$$
 \boxed{\quad
 V_4=M_{\beta/9-5Z/108},\qquad
 V_3=M_{\theta/9+aG/9-5T/81}.
 \quad}                                                              \tag{1}
$$

## 2. 严格验算三种联合贡献

令 $U=A q+Bq^2/2-cq^4/4$，$U_q=h$。只在微分算子恒等式中作代数共轭 $\widetilde S=e^{U/(2D)} S e^{-U/(2D)}$。这一步不改变概率律，无需指数的矩界。由 $P=M_h+2D\partial_q$ 得 $\widetilde P=2D\partial_q$。另一方面，
$$
 \begin{aligned}
 \widetilde{\mathcal L}
 &=\partial_t+D\Delta_X+w\cdot\partial_z+M_v,\\
 w&=g-\partial_z U=g_0-2a q K z,\\
 4D v&=\|w\|^2-h^2-\|g\|^2-2D\Delta_X U-2\partial_t U .
 \end{aligned}                                                       \tag{2}
$$
关键抵消在第二行。$\partial_z A=2aKz-H z^2/6$，$\tfrac12\partial_z B=-z/6$，所以隐藏一阶微分的系数只剩至多一次的 $q$。$\Delta_X U$ 关于 $q$ 至多二次，即便外场变化，$\partial_t U$ 也只有一次。于是 $4D v$ 的六次至三次系数依次是
$$
 -1/324,\qquad 0,\qquad 2cB-\|g_2\|^2,\qquad
 2cA-2\langle g_1,g_2\rangle .
$$
因 $\|g_2\|^2=Z/36$，$\langle g_1,g_2\rangle=T/36$，后两项正是 (1)。在共轭下 $\mathcal D$ 对系数取普通 $q$ 导数。所以 $C_4,C_3$ 已是乘法，逆共轭不再改变它们。扣除六次污染以及三阶导数中的四次污染，得到 (1)。

## 3. 用真实热噪声产生的径向微分分离外场

由 (1) 先恢复 $M_Z=(108/5)(\beta I/9-V_4)$。再定义
$$
 \mathcal E S=\frac{1}{4D}[[\mathcal L,M_Z],S] .
$$
对任意乘法算子有 $\mathcal E M_f=M_{z\cdot\partial_z f}$，因为 $[\mathcal L,M_Z]=M_{\mathcal L Z}+4D z\cdot\partial_z$。扩散给出精确的 $4D$，全部漂移乘法部分在第二层对易子中消失。$V_3$ 中三项的径向次数是 $0,2,3$，所以
$$
 \boxed{
 \begin{aligned}
 M_\theta &=9\,\frac{(2-\mathcal E)(3-\mathcal E)}6 V_3,\\
 M_{aG} &=9\,\frac{\mathcal E(3-\mathcal E)}2 V_3,\\
 M_T &=-\frac{81}{5}\frac{\mathcal E(\mathcal E-2)}3 V_3 .
 \end{aligned}}                                                      \tag{3}
$$
同一算式能恢复 $M_h$ 和 $2D\partial_q=P-M_h$。无需使用可逆近似、稳态密度得分或高维矩闭合。全过程有理系数见[精确核验](check_scalar.py)。

## 4. 时差导数的含义

将 (3) 展开成有限个只含 $\mathcal L,Q$ 的有序乘积及其线性组合。每个乘积至多用 17 个 $\mathcal L$ 和 13 个 $Q$。以作用于常函数 1 为例，乘积中每个 $\mathcal L$ 用 $(\mathcal P_\epsilon-I)/\epsilon$ 替换，$\mathcal P_\epsilon$ 为包含时间前移的真实转移算子。逐项展开后，Markov 性给出仅由该段 $q$ 轨道构造的有限线性组合，其条件期望为替换后算子作用于 1。每一项的系数只依赖 $D,\beta,\epsilon$，每个时刻都在长度 $17\epsilon$ 内。所有 $\theta$ 依赖来自所观测路径自身的分布。

固定盒，对多项式终态测试同样成立，令 $\epsilon\downarrow0$ 即得原乘积作用。严格的差分逼近和外场导数误差见[驱动下界](VISIBLE_ZH.md)第 1 节。若要插入多个等时的隐藏物理量，先相乘对应乘法算子的表达式，再对整个有序乘积作上述极限即可。对时间分开的插入点，可在相邻表达式之间保留真实转移算子。验证多时间计算可用每个固定盒的光滑半群对多项式及其有限阶状态导数的有限时矩界。具体地，一阶流导数有确定性单边界，任意更高阶流导数按变分方程由低阶导数、状态多项式和一阶传播子积分得到，逐阶用有限时矩界归纳。故固定插入点数时，按时间倒序逐个取右导数合法。

特别是 (3) 第一行给出**与起始状态完全无关**的 $\theta(t)$。即使某一标量均值响应被隐藏电流恰好抵消，整个零模轨道律也不能在固定盒内完全抹去外场。高阶时差算式不保证对有限采样误差稳定，体积一致性需另证。
