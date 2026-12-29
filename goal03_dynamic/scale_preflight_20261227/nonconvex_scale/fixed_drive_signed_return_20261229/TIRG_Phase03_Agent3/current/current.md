# 固定帧距的完整功率反序差：两列概率流的行列式界和等时矩证书

**用途。** 在原三维 M1 连续主动稳态上，给出原始功率反序差的两种界。第一种把所有未展开的传播误差压到两列概率流的 Gram 行列式，且给出单个线性组合控制整个信号的条件。第二种对四个时距同时给出只依赖等时矩的半正定约束，连真实稳态分数也无需输入。最小版本只用八阶及以下矩。尚未证明这些量沿临界族达到目标幂，也未收窄 R3 已有的数值区间。

## 1. 定义和分析域

实正交工程坐标，原硬球、零模、所有相互作用与驱动均保留。令 $b=(1,1,0),c=(1,2,0)$，$S_i=|X_i|^2$，$f_i=S_i-\mu S_i$，$i=b,c$，$\mu$ 为真实正驱动连续稳态。下文 $f$ 为以这两项作**列**的算符，$\langle f,g\rangle_{ij}=\mu(f_i g_j)$，$\Sigma=\langle f,f\rangle$，$\delta M=M_{12}-M_{21}$。目标是

$$
 F(T)=\delta\langle f,P_T f\rangle,
 \qquad T=T_n=nh,\quad h=.004,\quad 1\le n\le4 .
$$

平稳性消掉常数平移，独立跨帧的检测噪声不改这个均值。以下所有中间时间和隐藏坐标均用于证明，未添加相机读数。

写 $L=\Delta+\mathfrak b\cdot\nabla=-D+J$，$-D=(L+L^\dagger)/2$ 表示闭 Dirichlet 型的生成元，$J=v\cdot\nabla$，$v=\mathfrak b-\nabla\log\mu$。这里 $D$ 是非负算子，$J$ 是概率流，和上游同名字母的功率差、信息量无关。记

$$
 \mathcal E(a,b)=\mu(\nabla a\cdot\nabla b),\quad
 Q_t=e^{-tD},\quad K=D+\lambda I,\quad \lambda>0 .
$$

$Q$ 是真实**全场**稳态的对称比较传播，保留所有模。它一般不同于被动模型、径向压缩或正反预测的平均。$K^{-1/2}$ 可作用在能量空间 $V=\mathrm{Dom}(K^{1/2})$ 的对偶上。所有时域 Gram 取 $L^2(dt\,d\mu)$ 内积，记成 $[a,b]$。$R_T x(t)=x(T-t)$ 在 $[0,T]$ 上反射。

固定有限盒只用平稳正密度、有限多项式矩、$v\in L^4(\mu)$ 及原生成元在多项式上的作用，适用上游固定盒分数估计（angular 包内 prior/prior/prior/thermal/score.md）。尤其无关于盒大小的一致谱隙前提。因 $\mathrm{div}(\mu v)=0$，

$$
 \langle a,Ju\rangle=-\mu[u v\cdot\nabla a],\qquad
 \|K^{-1/2}Ju\|_2\le\|u\|_4\|v\|_4.
$$

在 $u,a\in V\cap L^4$ 上以截断、紧支光滑逼近得到反对称配对。$f_i$ 属于正反生成元与 $D$ 的域，由多项式及分数矩配合空间截断可见。$P_t f_i,P_t^\dagger f_i,Q_t f_i$ 的时间导数在固定窗内属 $L^2$，平稳收缩和耗散给 $L^4$ 与积分能量。以下链式法则只在这些域或光滑多项式试探上使用，可先对紧支测试写弱式，再按上述范数逼近。

## 2. 一条弱方向即可控制完整信号

设

$$
 x_i(t)=e^{-\lambda t}K^{-1/2}JQ_t f_i,\qquad
 G_T=[x,x]_{[0,T]},\quad A_t=\tfrac12(P_t+P_t^\dagger).
$$

任意实列 $a,d\in\mathbb R^2$，令 $p=fa,q=fd$。有

$$
 \boxed{
 |\det(a,d) F(T)|^2\le 2e^{2\lambda T}
 \big(\|p\|_2^2-e^{-2\lambda T}\|A_Tp\|_2^2\big)\, d^\top G_T d .
 }\tag{1}
$$

证明取 $P_T-P_T^\dagger$ 两个 Duhamel 公式，相减得到

$$
 \det(a,d) F(T)=2\int_0^T\langle A_{T-t}p,JQ_t q\rangle\,dt .
$$

例如对 $\langle P_{T-t}^\dagger p,Q_t q\rangle$ 求导，得到 $-\langle P_{T-t}^\dagger p,JQ_tq\rangle$。正反两式符号相反。对 $e^{-\lambda t}P_t p$ 的平方范求导给 $-2\|K^{1/2}e^{-\lambda t}P_t p\|_2^2$，反向同理。对平均取凸性，再配对 $x d$ 即得 (1)。若只想使用时间偶的二点矩，令 $C_s=\langle f,A_T f\rangle$，则 $\|A_Tp\|^2\ge a^\top C_s\Sigma^{-1} C_s a$。

特别取 $a,d$ 为 $\Sigma^{-1/2}$ 乘一对正交单位向量，并让第二个沿最小本征方向，得

$$
 \boxed{|F(T)|^2\le 2e^{2\lambda T}\det(\Sigma)\,
 \lambda_{\min}(\Sigma^{-1/2}G_T\Sigma^{-1/2}).}\tag{2}
$$

令 $P_i=\mu S_i$，$t_*=\mathfrak p\sqrt{H_B}$。若标准化功率二矩至多次幂、$\lambda T_4=O(1)$，只需在 $T_4$ 上找到满足 $\|fd\|_2=1$ 且 $d^\top G_{T_4} d\le t_*^2R^{o(1)}$ 的**一个**线性组合，四时距就同时满足 $|F|/(P_bP_c)\le t_* R^{o(1)}$。这里用 $G_T\preceq G_{T_4}$ 和 $\det\Sigma\le\Sigma_{11}\Sigma_{22}$。这是充分条件。所需小量是全场对称传播下的流，不能用裸三角的一个零系数代替。

## 3. 有符号参考项和完整余量

定义

$$
 F_1(T)=2\int_0^T\langle Q_{T-t} f_b,J Q_t f_c\rangle\,dt.
$$

它在实际稳态取值，即使 $J$ 的线性插入形式简单，也没有把 $g$ 作微扰展开。对任意 $\lambda>0$ 有

$$
 \boxed{|F(T)-F_1(T)|\le e^{\lambda T}\sqrt{\det G_T}.}\tag{3}
$$

**证明。** 令 $E(t)=e^{-\lambda t}(P_t f-Q_t f)$，$z=K^{1/2}E$，$w=x-2z$。由 $E'=(L-\lambda)E+K^{1/2}x$、$E(0)=0$ 及 $J$ 反对称，有精确等距式

$$
 [w,w]+2\langle E(T),E(T)\rangle=[x,x].\tag{4}
$$

这只对有限窗作能量计算，允许 $L$ 非正规。对 $\langle e^{-\lambda(T-t)}Q_{T-t}f,E(t)\rangle$ 求导并积分，取反对称部，有

$$
 e^{-\lambda T}(F-F_1)=-\delta[R_T x,z]=\tfrac12\delta[R_T x,w].
$$

最后用 $[R_T x,x]$ 对称。若 $G_T$ 可逆，右乘 $G_T^{-1/2}$ 后两列反射向量正交归一，输出两列按 (4) 构成收缩。反对称差至多 2，变回原坐标乘 $\sqrt{\det G_T}$。奇异情形由连续性或列依赖直接得到。(3) 计入所有未显式展开的返回，无需对高壳或其他低模分别取绝对值。若两列在整段时空中严格共线，(2) 还给 $F=0$。

**四个间距共用一个误差方向。** 在 $[0,T_4]$ 取 $x,w$，对实数 $c_n$ 定义
$Y(t)=\sum_n c_n\mathbf1_{t\le T_n}x(T_n-t)$。由 (4)，

$$
 \left|\sum_n c_n e^{-\lambda T_n}(F(T_n)-F_1(T_n))\right|
 \le \tfrac12 \Psi([Y,Y],G_{T_4}),\qquad
 \Psi(A,B)=\sqrt{\operatorname{tr}((\operatorname{adj}A)B)+2\sqrt{\det A\det B}} .\tag{5}
$$

所用二列不等式是：若 $\left(\begin{smallmatrix} A&C\\ C^\top&B\end{smallmatrix}\right)\succeq0$，则 $|\delta C|\le\Psi(A,B)$。事实上 $C=A^{1/2}U B^{1/2}$，$\|U\|\le1$。对 $\delta$ 代表的二维反对称单位矩阵用迹范对偶，两个奇异值之和的平方正是根内表达式。奇异情形加 $\epsilon I$ 后取极限。单独一个 $T_n$ 时可缩短到该窗，即 (3)。

## 4. 只用前向生成元和等时矩的四帧距约束

为免先解真实 $Q$，取任意两组试探列 $U(t),V(t)$，满足 $U(0)=V(0)=f$。可用时间分段光滑、连续拼接的空间多项式。$V$ 近似正向预测，$U$ 用作对偶测试，二者可以不同。记 $\widetilde V(t)=e^{-\lambda t}V(t)$，在 $[0,T_4]$ 定义

$$
 \begin{aligned}
 p(t)&=(L-\lambda-\partial_t)\widetilde V(t),\\
 U_n(t)&=\mathbf1_{t<T_n}e^{-\lambda(T_n-t)}U(T_n-t),\\
 B_n(t)&=\mathbf1_{t<T_n}(L-\lambda-\partial_t)U_n(t).
 \end{aligned}
$$

$B_n$ 仅取开区间的导数，不含端点原子。将 $B_1,\ldots,B_4,p$ 拼成十列 $Z$，定义

$$
 H=[K^{-1/2} Z,K^{-1/2} Z],\qquad
 \Delta_{nm}=2\big(\langle U_n(0),U_m(0)\rangle-
                      \langle U_n(\tau^-),U_m(\tau^-)\rangle\big),\quad
 \tau=\min(T_n,T_m).
$$

约定 $H_{BB}$ 有八行八列，$H_{pp}$ 为两行两列，$C$ 有八行两列，$C_n$ 是其第 $n$ 个两行块。**存在同一个 $H,C$** 使四个实际值满足

$$
 \boxed{\begin{aligned}
 \begin{pmatrix} H_{BB}+\Delta&C\\ C^\top&H_{pp}\end{pmatrix}&\succeq0,\\
 F(T_n)&=\delta\langle f,V(T_n)\rangle-
 \tfrac12e^{\lambda T_n}\delta(H_{B_n p}+C_n).
 \end{aligned}}\tag{6}
$$

**证明。** 在 (4) 中换成 $E=e^{-\lambda t}(P_t f-V(t))$、$x=K^{-1/2}p$，等距式仍成立。令

$$
 Y_n=K^{-1/2}(L^\dagger-\lambda+\partial_t)U_n
     =-2K^{1/2}U_n-K^{-1/2}B_n
$$

其中仍取开区间，窗外置零。用 $L+L^\dagger=-2D$ 并对交叉项分部积分，得 $[Y_n,Y_m]=H_{B_n B_m}+\Delta_{nm}$。具体地，除去 $H_{B_n B_m}$ 后的被积函数为
$4\langle U_n,K U_m\rangle+2\langle U_n,B_m\rangle+2\langle B_n,U_m\rangle
=-2\partial_t\langle U_n,U_m\rangle$。
取 $C_n=[Y_n,w]$，用 Gram 正性和 (4) 即得矩阵式。最后

$$
 \begin{aligned}
 \langle f,E(T_n)\rangle
 &=[U_n,p]+[Y_n,z]\\
 &=[U_n,p]+\tfrac12[Y_n,x-w]
 =-\tfrac12(H_{B_n p}+C_n).
 \end{aligned}
$$

这里第一步从 $\langle U_n(t),E(t)\rangle$ 在开窗内积分并取端点得到，$E(0)=0$。这还给出未取 $\delta$ 的完整二点矩关系。若只用一个间距，可缩短全窗。

**去掉未知逆算子。** 任取等时 Ritz 基 $\phi=(\phi_1,\ldots,\phi_d)$，令 $M=\lambda\langle\phi,\phi\rangle+\mathcal E(\phi,\phi)>0$，$N(t)=\langle\phi,Z(t)\rangle$。逐时间作能量空间正交投影，有

$$
 \boxed{H_-=\int N(t)^\top M^{-1}N(t)dt\ \preceq H\preceq\ H_+=\lambda^{-1}[Z,Z].}\tag{7}
$$

空基令 $H_-=0$。真实 $H$ 满足 (6)–(7)，所以用它们的可行域取任意线性目标的上、下端均是外界。逆稳态密度、$L^\dagger$、真实 $Q$ 和动态抽样均未出现在输入中。若静态数据只有区间，须同时保证 $H_+$ 的矩阵上包、$H_-$ 的矩阵下包和端点误差，上游各项分别取点估计不能作证明。

**不调用优化器的显式界。** 设 $H_0=(H_++H_-)/2$，$B(c)=\sum c_n B_n$，相应下标表示块的双线性组合，$\Delta(c)=\sum c_n c_m\Delta_{nm}$。记 $M_n=\delta\langle f,V(T_n)\rangle$。则

$$
 \begin{aligned}
 &\left|\sum c_ne^{-\lambda T_n}(F(T_n)-M_n)+\tfrac12\delta(H_0)_{B(c)p}\right|\\
 &\quad\le\tfrac14\Psi((H_+-H_-)_{B(c)B(c)},(H_+-H_-)_{pp})
 +\tfrac12\Psi((H_+)_{B(c)B(c)}+\Delta(c),(H_+)_{pp}).
 \end{aligned}\tag{8}
$$

首项因 $-A\preceq H-H_0\preceq A$，$A=(H_+-H_-)/2$，故以 $A$ 作两个对角块、$H-H_0$ 作非对角块得到正半定矩阵，再抽取两对列。第二项直接按 (6) 将对角块扩大。固定盒固定 $U$ 时，若 $V$ 在前向生成元图范和时间导数范下逼近 $P_t f$，则 $[p,p]\to0$，式 (8) 半径趋零。这是对具备该逼近的序列的结论，未证明给定低阶基可跨盒一致逼近。

## 5. 原模型的最小输入和验算

取 $U_i(t)=V_i(t)=e^{-a_i t}f_i$，$a_i$ 是任意正常数。则

$$
 p_i(t)=e^{-(\lambda+a_i)t}(Lf_i+a_i f_i),\qquad
 (B_n)_i(t)=\mathbf1_{t<T_n}e^{-(\lambda+a_i)(T_n-t)}
         (Lf_i-(2\lambda+a_i)f_i).
$$

因此 $H_+$、$\Delta$、$M_n$ 和取 $\phi=f$ 的 $H_-$ 只需
$\langle f,f\rangle,\langle f,Lf\rangle,\langle Lf,Lf\rangle,\mu S_i$。
$Lf_i=2+x_i\cdot\mathfrak b_i$，其中 $x_i=\sqrt2(\Re X_i,\Im X_i)$，$\mathfrak b_i$ 为同实坐标漂移。它至多四次，$\mathcal E(f_i,f_j)=2\delta_{ij}\mu S_i$。所需最高总次数八，且 $\langle f,Lf\rangle+\langle Lf,f\rangle=-2\mathcal E(f,f)$ 可独立核对。初始协方差不必对角。增加 $V_i=f_i+tLf_i$ 时 $p_i=e^{-\lambda t}tL^2 f_i$，最高总次数升至十二，可减少短窗正向残差。常数平移可改为任意预设中心并同步使用相同 Gram。

随附 check.py 检查非对称有限状态链的全时传播、式 (1)–(8)、四窗交叉块、端点和标准化弱方向，另用两列近共线例子检查行列式的收益。复算仅检验算符代数和数值实现。没有使用该链替换 M1，也未把没有八阶矩输入的临界族判为通过。目标 $\mathfrak p J_B$ 的下端、完整相机其余方向、KL 尾与临界校准另需论证。

### 复算入口

在本目录运行 `python3 -B check.py`（NumPy、SciPy）。六条七态非正规链检验 24 个单时距和 96 个联合方向。若已有等时 Gram，按下列接口可独立计算式 (8) 的浮点区间。

```python
from static_bounds import exponential_data, combination_interval
import numpy as np
# gram 的行列顺序须为 f_b, f_c, Lf_b, Lf_c
lam = 60.
data = exponential_data(gram, [41.948, 95.948], lam)
for c in np.eye(4):
    print(combination_interval(*data, lam, c))
```

这里选用的两个指数率沿用 R3 开发盒的比较率，仅作调用示例。不同盒可重新选取试探；对真实等时矩，式 (6)–(8) 对每个选择均成立。若使用统计置信区间选取参数，需要对所用矩统一控制覆盖率。
