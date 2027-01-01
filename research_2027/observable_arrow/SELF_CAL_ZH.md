# 看不到时间方向的三帧，能否自己标定耗散？

**答案是可以，在这里给定的旋转四次格点模型类中。** 相机的两条空间行分别读中心站点和近邻和，每条同时读两个内部分量。整条记录有一个均匀、未揭示、固定不变的反射符号。只需同一台相机的等时矩和泊松时钟下相隔一、两步的矩，就能恢复每站真实耗散。相机看到的正放与倒放电影在每个体积、每个长度上却完全同分布。

这一步不要求给定 $H,T,\Gamma,g$ 的数值，也不要求给出模型响应曲线。必须知道模型结构、空间行、时钟速率和噪声标定。对足够快但精度无关的一个固定时钟，使用单条平稳记录上重叠的三帧窗口，固定置信度下的帧数为 $\Theta(\epsilon^{-2})$，常数与总体积无关。三帧指总体律所需的窗口长度，单个窗口没有精确识别的统计保证。

## 1. 物理尺度和观测条件

沿用 [M2 与指数时钟](M2_ZH.md) 的周期格点、双分量时间反演均为偶、固定驱动的耗散约定。沿用 [R165 的整片反射](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_165_M2_HANDEDNESS_CALIBRATION/REPORT.md)，将其同一个全局符号用于两条空间行。相对单行方案，这里增加了近邻和读数。固定维数 $d\ge1$，每边至少 3 点。记
$$
 \Psi=H/T,\quad D=\Gamma T,\quad b=gT,\quad
 a=r/T,\quad c=\kappa/T,\quad v=u/T,
 \qquad
 d\phi=(-D I+bJ)\nabla\Psi\,dt+\sqrt{2D}\,dW .
$$
这里 $D$ 是标量扩散系数。$a,v,D$ 在正的紧区间内，$c\ge0$ 和 $|b|$ 有固定上界。参数界供统一选时钟和误差常数使用。在给定盒中，只要下文两个矩阵可逆，代数辨识本身不需要这些界。物理平稳律是 $\mu\propto e^{-\Psi}$。设 $i$ 为固定站点，
$$
 z=\phi_{i1}+\mathrm i\phi_{i2},\quad
 \zeta=\sum_{j\sim i}(\phi_{j1}+\mathrm i\phi_{j2}),\qquad
 p=\theta_1 z+\theta_2\zeta+\theta_3 z|z|^2,
 \quad \theta=(a+2dc,-c,v).
$$
$p$ 是该站点的 $\nabla\Psi$ 两个分量写成的复数。第二空间行可先除以 $\sqrt{2d}$ 归一，再在计算时乘回。硬件每帧测量 $(z,\zeta)$，整部电影同时对两者取复共轭的概率为 $1/2$，取原值的概率也为 $1/2$，符号不对外提供。加独立的已知方差、正方差、零均值高斯读出噪声，各帧独立。等候时间独立于场且独立同分布为 $\operatorname{Exp}(\alpha)$，可只记录顺序。

复共轭将驱动变号，恰好得到平稳反演动力学。对两种共轭状态混合后，每部电影与其倒放同律。在一个给定反射符号下的条件律通常能辨方向，混合后的观测实验才严格盲。下面只使用反射不变多项式。故即使同一反射符号贯穿整部电影，也不会给这些多项式的时间平均增加一个不消失的符号方差。

## 2. 没有动力学输入的静态标定

记 $x=\operatorname{Re} z,\ l=\operatorname{Re}\zeta,\ m_2=E x^2$，$F=(x,l,x|z|^2)^\top$。对 $x$ 作 Gibbs 分部，
$$
 G\theta=(1,0,4m_2)^\top,\qquad
 G=E FF^\top=
 \begin{pmatrix}
 m_2&E[x l]&\frac43 E x^4\\
 E[x l]& E l^2&\frac43 E[l x^3]\\
 \frac43 E x^4&\frac43 E[l x^3]&\frac85 E x^6
 \end{pmatrix}.                                                       \tag{1}
$$
右端第三项来自 $E(3x^2+(\operatorname{Im}z)^2)$。为核对交叉项，令 $z=R e^{\mathrm i t}$，$\zeta=S e^{\mathrm i(t+\delta)}$，按共同旋转平均 $t$。此操作无需假定两站独立。$l x|z|^2$ 和 $l x^3$ 的角平均分别为 $SR^3\cos\delta/2$ 和 $3SR^3\cos\delta/8$。$x^2|z|^4$ 和 $x^6$ 分别给 $R^6/2$ 和 $5R^6/16$，$x^2|z|^2$ 和 $x^4$ 分别给 $R^4/2$ 和 $3R^4/8$。因此只读第一分量也足够计算 (1)。

$G$ 最小特征值在上述参数类中有体积一致正下界。固定中心和近邻组成的有限区域，外边界场同时落在一个固定大球内的概率至少 $1/2$，由强凸性 $E|\phi_j|^2\le2/a$ 及并集界得到。给定这样的边界，区域内 Gibbs 条件密度在单位立方体上有统一正下界。包含区域坐标的能量在此有上界，条件配分函数由只留正质量项的高斯积分上界控制。三个多项式 $x,l,x|z|^2$ 在立方体上线性独立，故其 Lebesgue Gram 矩阵严格正定。小周期盒涉及的有限种区域几何可取最小值。边界为空时直接用全盒密度。

再用 Gibbs 分部和各站等价得到
$$
 J_0=\tfrac12 E|p|^2=E(\operatorname{Re}p)^2=\theta_1+4\theta_3 m_2,\qquad
 s_N=\frac{2 b^2 J_0}{D}.                                            \tag{2}
$$
为避免依赖绝对能量单位，所有未知量都以 $\Psi,D,b$ 表示。$H,T$ 的绝对尺度不由这些观测确定。

## 3. 三帧恰好给出两个动力学未知量

令 $L$ 为真动力学生成元，$K=\alpha(\alpha-L)^{-1}$ 为单个到达间隔的隐状态转移。设 $\langle f,h\rangle=E[\overline f h]/2$，记
$$
 \mathcal U_n=\langle z,K^n z\rangle,\qquad
 \mathcal V_n=\langle z,K^n p\rangle,\qquad
 \mathcal W_n=\langle p,K^n p\rangle .
$$
各自实部记作 $U_n,V_n,W_n$。实部是两分量普通内积的一半，对全局反射逐样本不变。特别有 $V_0=1$（Gibbs 分部）和 $W_0=J_0$。

**消去不可读的虚部。** 令 $\lambda=-D+\mathrm i b$。真实生成元满足 $Lz=\lambda p,\ L^* z=\bar\lambda p$。对 $n=1,2$，用 $L K=\alpha(K-I)$ 得到
$$
 \lambda\mathcal V_n=\alpha(\mathcal U_n-\mathcal U_{n-1}),
 \qquad
 \lambda\mathcal W_n=\alpha(\mathcal V_n-\mathcal V_{n-1}).
$$
第二式把 $L^*$ 作用在内积的第一项，系数又取一次共轭。乘以 $\bar\lambda$，并用 $\bar\lambda=-2D-\lambda$ 及 $\mathcal V_0=1$，直接取实部可得

$$
 \boxed{
 \begin{pmatrix}
   2V_1-1 & W_1/\alpha\\
   2\alpha(V_2-V_1)& W_2
 \end{pmatrix}
 \begin{pmatrix}D\\ Q\end{pmatrix}
 =
 \begin{pmatrix}
     \alpha(U_0-U_1)\\
     -\alpha^2(U_2-2U_1+U_0)
 \end{pmatrix},
 \qquad Q=D^2+b^2.}                                                  \tag{3}
$$

由此得到 $s_N=2J_0(Q-D^2)/D$。式 (3) 对有限 $\alpha$ 精确成立，不依赖短时 Taylor 截断。相隔两步的转移是 $K^2$，不能将它当成固定延时 $2/\alpha$ 的转移。

**时钟的选择。** 记上面复内积对应的范数为 $\|\cdot\|$。$z,p$ 属于 $L$ 的定义域，局部多项式可先截断再去截断，因为任意有限阶局部矩有界。$K$ 收缩，$(K-I)p=K Lp/\alpha$。写 $B_1=\|z\|\|Lp\|,\ B_2=\|p\|\|Lp\|$。则
$$
 |V_1-1|,\ |V_2-V_1|\le B_1/\alpha,\quad
 |W_2-J_0|\le 2 B_2/\alpha,\quad |W_j|\le J_0 .
$$
因此 (3) 的行列式 $\delta$ 满足
$$
 |\delta-J_0|\le(4 B_1 J_0+2 B_2)/\alpha .
$$
只要 $\alpha\ge8B_1+4B_2/J_0$ 即有 $\delta\ge J_0/2$。实际可使用右端的统一上包。$J_0\ge a$，$Lp$ 是半径至多 2、次数至多 5 的局部多项式，系数在紧参数类中有界。各站实分量有方差代理 $1/a$ 的次高斯尾，因而其十阶矩及有限个混合矩由 Hölder 一致控制。由此上述阈值可仅由参数范围和 $d$ 上包，与体积和目标精度无关。若时钟已给定，也可直接检验实际矩阵行列式。没有断言任一慢时钟都能在多参数问题中稳定反演。

## 4. 一条带噪轨迹上的统计含义

式 (1) 的原始矩为至多六次。把 $p$ 展开为三个已知空间多项式的线性组合，先收集 $U_n,\mathcal V_n,\mathcal W_n$ **实部**所需的原始矩，再用估计的 $\theta$ 合成 $V_n,W_n$。每个必要多项式都可以用实内积写成逐样本反射不变的形式。在零时刻单帧及不同到达时刻分别使用已知高斯噪声的多项式纠偏。对观测实坐标 $Y=X+\sigma Z$，$Z$ 为标准正态，
$$
 E[\sigma^j\operatorname{He}_j(Y/\sigma)\mid X]=X^j .
$$
这里 $\operatorname{He}_j$ 是概率论规范 Hermite 多项式。同一帧相同读数的幂要先合并，再按不同的独立噪声坐标乘积。纠偏后的读数对整个记录的反射仍不变。若感测器另有未知增益、未知噪声或帧间相关，需重新校准。

每个窗口多项式 $Z_j$ 只含帧 $j,j+1,j+2$，或其中一部分，二矩由固定局部十二阶矩和传感噪声一致控制。给定整片反射符号时隐链有谱收缩上界 $\rho=\alpha/(\alpha+Da)$，与 [M2 单记录估计](M2_ZH.md) 相同。距离 $k\ge3$ 的窗口协方差绝对值至多 $C\rho^{k-2}$，更近的窗口直接用 Cauchy。因两种固定反射条件下这些统计量的联合律相同，混合时没有额外方差。用 $n+2$ 个到达帧，设 $\widehat m$ 包含所有必要的原始矩样本均值，则
$$
 E\|\widehat m-m\|^2\le C/n .
$$
所有矩在一个固定有界集合内，$G$ 和 (3) 的逆矩阵及 $1/D$ 在实际参数集上一致有界。连续性和有理函数导数给出一个统一的邻域，精确解在该邻域内是原始矩的 Lipschitz 函数。以参数类下界的一半为保护阈值，当任一逆不稳定或扩散读数过小时返回 0，最终结果截断到允许的耗散区间。真实点附近阈值不触发，邻域外用 Markov 与有界截断，得到
$$
 \boxed{\quad E(\widehat s_N-s_N)^2\le C/n,\qquad
 \Pr(|\widehat s_N-s_N|>\epsilon)\le C/(n\epsilon^2).\quad}
$$
常数可依赖选定的 $\alpha$，特别是 $\alpha^2$ 差分会放大噪声。帧数 $n+2$ 对应从初始帧起平均等待 $(n+1)/\alpha$，未计制备平稳样品的代价。泊松时钟可出现非常短的间隔。

若允许参数集包含某组固定 $(H,T,\Gamma)$ 及 $0<g<\Gamma/4$ 内的非退化驱动小区间，则 [M2 单站下界](M2_ZH.md) 的同步耦合同样适用于这两条固定局部行。确实，邻域内固定个站点的误差之和仍有 $C(\Delta g)^2$ 的二矩上界，再共用同一个反射符号。已知正噪声下高斯相对熵的逐帧代价只乘固定常数。故这些固定局部传感器的最坏样本复杂度至少为 $\Omega(\epsilon^{-2})$，与上界一致。这里未对自适应控制、无噪声场或可随体积增加传感器数的情形作下界。

## 5. 若只读第一分量

等时标定 (1) 仍可用。令 $C(t)=E[x(0)x(t)]$，时间用真实物理单位。第一分量的单侧导数满足
$$
 -C'(0+)=D,\qquad C''(0+)=(D^2-b^2)J_0,\qquad
 s_N=2DJ_0-2C''(0+)/D .
$$
这是由 $L,L^*$ 对线性坐标的作用得到。噪声在零延时扣除方差。结合 [R146 的单侧模板](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_146_REVERSIBLE_CAMERA_DENSITY_COST/REPORT.md) 可给可调小帧距的方案。只有第一分量时，(3) 里跨时刻的力内积并非直接读数，不能直接套用三帧固定时钟结论。

[核验脚本](check_self_cal.py)检验共同旋转、Gibbs 分部系数、复预解算子消元、Hermite 纠偏和谐振子精确反演。它只做确定性代数检验。
