# 同一个标量场，第二个探头移动四分之一波长

**结果。** 在同一三维相互作用主动场，两个探头的响应函数、波数、噪声和物理帧距均固定。只平移第二个探头，时间方向的可辨别性就从体积一致的正值变为随体积消失。两个单通道的完整历史边缘律逐盒相同，同帧协方差逐盒相同，同帧联合律的总变差趋零。两种相机条件于波数时都趋近于高斯。不同的是两个信号的**交叉滞后协方差**。

## 1. 场、仪器和结论

仍用原球形频率截止的 M1。边长 $2\pi R$，$V=R^3,\ D=V^{-1}$，空间积分取概率 Haar 平均，$P$ 是物理波数 $|k|\le1$ 的正交投影，$K=-\Delta$，$N$ 为实模数。原稳态过程为
$$
 dX=b(X)\,dt+\sqrt{2D}\,dW,\quad
 b=(-9K+\beta)X-PX^3/18+B,\quad B=aP|\nabla X|^2,\qquad a=.18\sqrt3 .
$$
全程零外场，$0\le\beta\le1/800$，$R$ 充分大。所有场和读数在时间反演下取偶，驱动固定。定义 $v=b-D\partial\log\rho$，$\dot{\mathcal S}=V E\|v\|^2$。使用[原稳态 LS 窗](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_142_WINDOW_AND_PROBE_LIMIT/REPORT_ZH.md)与[全路径耗散界](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_143_EXPLICIT_EPR_VOLUME/REPORT_ZH.md)。两项输入在 $R\ge10^6$ 有效。下面还需更大的盒子，不把这一数值当作新定理的最终阈值。

为每段电影事先独立于物理过程均匀抽一个非零共轭对 $\{k,-k\}$，全片保持该波数。用 $c,s$ 表示规范实余弦、正弦投影，基函数为 $\sqrt2\cos(k\cdot y),\sqrt2\sin(k\cdot y)$。令
$$
 \kappa_k=\frac{E X_c B_c}{E X_c^2},\qquad
 W_c=B_c-\kappa_k X_c,\quad W_s=B_s-\kappa_k X_s .
$$
在时刻 $0,h,2h$ 读
$$
       U=\sqrt V X_c+Z_1,\qquad
       L_\phi=\sqrt V(\cos\phi\,W_c+\sin\phi\,W_s)+Z_2 .                  \tag{1}
$$
第 $r$ 通道各帧噪声独立同分布 $N(0,\sigma_r^2)$，固定 $\sigma_r>0$，通道间及对场独立。第二行等于对 **同一个** 局域响应 $a|\nabla X|^2-\kappa_k X$ 用相位为 $\phi$ 的投影。$\kappa_k$ 是两机共享的静态总体标定，先于加噪，有限样本标定成本未计入。取 $\kappa_k=0$ 仍有下述方向分离，但通常不再匹配同帧协方差。非线性前端需先测局域梯度平方，无法只靠已粗粒化的一条线性记录恢复。

令 $I_\phi$ 是该记录相对逐帧倒放的 KL。存在体积无关的 $h_0>0,\gamma>0$。对任何固定 $0<h\le h_0$，存在 $c,C>0$，对所有相位有
$$
 \boxed{\qquad c h^2\cos^2\phi\le I_\phi
                \le C h^2\cos^2\phi+C V^{-\gamma} .\qquad}              \tag{2}
$$
可将抽中波数的标签记录下来，也可直接丢弃。另有严格正比例的波数对单独满足 (2)。证明不提供一个预先指定的最低频点，不要求临界性，也不把 $h_0$ 认作已有工程帧距。

平移对称保证每种相位下 $L_\phi$ 的整个历史边缘律相同。反射使余弦和正弦的任意时差互协方差为零。按 $\kappa_k$ 的选择，同一帧 $U,L_\phi$ 的协方差对所有相位均为零。特别地，$\phi=\pi/2$ 时交叉滞后也严格为零。其完整非高斯电影的 KL 在这里仅证渐近消失。

## 2. 真实耗散等于交叉滞后斜率的总和

对任意规范实 Fourier 方向 $e_j$，含零模，记 $f=X_j,\ g=B_j$，中心化与否不影响下式。真实生成元为 $\mathcal L$，半群为 $P_t$。设
$$
 A_j(t)=V E[f_t g_0-f_0 g_t],\qquad
 s_j=A_j'(0+)=2V E[b_j g]+2 E\partial_j g=2V E[v_j g].
$$
第一式求导后用 $E\mathcal L(fg)=0$，第二式用得分分部。因 $b-B$ 是势梯度，稳态概率流与之正交，故
$$
                       \sum_{j=1}^N s_j=2\dot{\mathcal S}.             \tag{3}
$$
也可直接从正反向配对看出这一点。令 $b^*=-b+2D\partial\log\rho$ 为反向漂移，$F_t=B(X_t)$。由稳态和反向条件期望，令 $A=V^{-1}\sum A_j$，则
$$
 A'(t)-A'(0)=E\langle b_t+b_0^*,F_0-F_t\rangle .
$$
这里反向积分表示来自 $E\langle X_{-t},F_0\rangle$，其导数为 $E\langle b_{-t}^*,F_0\rangle=E\langle b_0^*,F_t\rangle$。由下述逐行界，$E\|F_t-F_0\|^2\le Ct$。因 $b,b^*$ 二矩一致有界，已得 $A(t)=2t\dot{\mathcal S}/V+O(t^{3/2})$。下面逐行再给出 $O(t^2)$ 精度。

### 逐行的统一时差

对 $z=f,g$ 有
$$
 E\|\partial z\|^4+E\|\partial\mathcal L z\|^2\le C,\qquad
 V^2 E|z-Ez|^4+V E|\mathcal L z|^2\le C .                              \tag{4}
$$
说明如下。实基的上确界和梯度上确界均一致有界。$\partial g=M_j X$，其中
$M_j=-2a P\nabla\cdot(e_j\nabla)$ 为自伴矩阵，借助物理带宽和二范数收缩有 $\|M_j\|_{\rm op}\le C$。原 LS 界给 $\operatorname{Var} z\le CD E\|\partial z\|^2$，对 $(z-Ez)^2$ 再用一次并作 Cauchy 即得四矩。场的任意点及物理导数有一致固定阶矩，因点值再生向量范数至多 $\sqrt N$，$DN\le C$，均值由平移及原场二矩控制。对 $M_j X$ 也一样，其均值为零。故 $E\|b\|^2\le C$，且
$$
 \partial\mathcal L f=Db^\top e_j,\qquad
 \partial\mathcal L g=M_j b+Db^\top M_j X .
$$
此处 $D\Delta_X g$ 为常数。对 $z'=e_j,M_jX$，原算子 $Db^\top z'$ 的范数至多
$C(\|z'\|+\|X^2 z'\|+\|z'\nabla X\|)$，最后一项用带内投影后散度的二范数界。上述点值矩即可控制。再用 $E\mathcal L z=0$ 与 Poincaré 得 (4)。对各 $g_t-g_0$ 作 Itô 等距及漂移积分并求和即得前述时间二矩。由 $E[(f-Ef)\mathcal L f]=-D$ 和 (4) 还有 $V\operatorname{Var} f\ge c>0$，故 $|\kappa_k|\le C$。

对 $z,w$ 各取 $f,g$，按不变测度分部得到
$$
 \frac{d^2}{dt^2} V E[z\,P_t w]
       =-V E[(\mathcal L z)P_t\mathcal L w]
        -2 E\langle\partial z,\partial P_t\mathcal L w\rangle .
$$
由[原共同度量](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving_static/IR_ZH.md)的一阶流上界，$E\|\partial P_t\mathcal L w\|^2\le Ce^{2\beta t}E\|\partial\mathcal L w\|^2$。固定有限盒的多项式测试可先用截断与有限时变分矩通过极限。于是 $0\le t\le1$ 上
$$
                 |s_j|\le C,\qquad |A_j(t)-ts_j|\le C t^2 .           \tag{5}
$$

由 (3) 和 (5)，零模总贡献为 $O(1)$，非零行平均斜率为 $2\dot{\mathcal S}/(N-1)+O(1/N)\ge c_0>0$。平移使每对余弦、正弦斜率相同。因此均匀抽对的平均斜率至少 $c_0$，且至少固定正比例的对满足 $s_c\ge c_0/2$。也可事先排除足够小的固定物理波数球，因为它占的比例为 $O(\epsilon^3)$ 而每行斜率有界。这时探头位移可限制在固定物理长度内。

### 判别下界

$\kappa_k$ 乘同模自相关对时间反对称差无贡献。取 $J=U_h L_{\phi,0}-U_0 L_{\phi,h}$，其条件期望为 $\cos\phi\,A_c(h)$。倒放后期望取负，三帧情形由平稳性得到。由 (4) 及噪声条件，两个方向的 $E J^2$ 都有统一上界。对正反律 $p,q$，
$$
 |E_pJ-E_qJ|^2\le 2(E_pJ^2+E_qJ^2)\int(\sqrt p-\sqrt q)^2
                    \le 2(E_pJ^2+E_qJ^2)D_{\rm KL}(p\Vert q).
$$
结合 (5)，选固定足够小的 $h_0$ 即得 (2) 左侧。这也适用于去掉波数标签的混合律。同相时，统计量 $J$ 的样本平均以 $O(h^{-2})$ 条独立电影达到任意给定的固定错误率，常数依赖目标错误率。

## 3. 为何二次读数也高斯化

本节使用[尖球 Hessian 证明第 2 节](https://github.com/starpacker/TIRG/blob/bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce/final_20261231/ANALYTIC_ASSIST/moving_static/IR_ZH.md)、[多元噪声比较 R148](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_148_POLYNOMIAL_IR_CAMERA_BUDGET/REPORT.md)和[时间常数核验 R149](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_149_LOCALIZED_MESOSCOPIC_CAMERA/REPORT.md)。原始线性读数结果不能直接套给 $B_j$，改动如下。

对单一频率的实行 $z$，可取 $f,g$ 或同频有界线性组合。记
$$
 u=\partial P_t z,\quad W=\partial^2P_t z,\quad
 G=I-.065K,\quad A=G^{1/2} W G^{1/2},\quad
 Z=D E\operatorname{tr} A^4,\quad
 H=D^2 E\sum_i\operatorname{tr} A^2(\partial_i A)^2 .
$$
第一，初值 $W_0$ 不再为零，但 $\|W_0\|_{\rm op}\le C$，于是 $Z(0)\le C DN\le C$。第二，梯度不再逐态有界，但由变分流、Jensen、稳态和 (4)，$E\|u\|^4\le C e^{4\beta t}$。第三，$B$ 与空间平移可交换，同频复行的场梯度平移后只多一个相位，故其点值二矩空间恒定，控制实、虚两部分。遂有 $\sup_y E|u(y)|^2\le Ce^{2\beta t}$。

为核实没有暗用梯度的逐态上界，令 $d_y$ 是点值再生向量，$r_y$ 为 $G^{1/2}d_y$ 或其一阶空间导数。由 $\|r_y\|^2\le CN,\ \int r_y r_y^\top dy\preceq C I$ 得
$$
 D^2 E\int\|A r_y\|^4dy\le C Z,\qquad
 D E\int X(y)^2\|A^2 r_y\|^2dy\le C(Z+H).
$$
前式用 $\|A r\|^4\le\|r\|^2\|A^2 r\|^2$。后式对 $A^2r_y$ 用 LS 的加权矩式 $E X(y)^2 |w|^2\le C E(|w|^2+D\|\partial w\|^2)$，再用 $\|\partial_i(A^2)\|_{\rm HS}^2\le4\operatorname{tr} A^2(\partial_i A)^2$。加权矩式来自点值的统一次高斯矩、熵变分和 LS。前式对 $W,d_y$ 同样成立。对 $u(y)^2$ 用 Poincaré 和 Young 得 $E\int|u|^4\le C(e^{Ct}+Z)$。

令 $J=G^{-1/2}Db\,G^{1/2}$。Hessian 满足
$\partial_t A=\mathcal L A+J^\top A+A J+G^{1/2}\langle u,D^2 b\rangle G^{1/2}$。由 $J+J^\top\preceq2\beta I$ 及对称矩阵 $Q$ 的 $|\operatorname{tr} AQAQ|\le\operatorname{tr} A^2Q^2$，前三项给 $Z'\le8\beta Z-4H$ 的贡献。最后一项只含 $-Xu/3$ 及 $2a u$ 在空间点值和梯度再生向量上的积分。用 $|r^\top A^3 r|\le\|A^2r\|\|Ar\|$ 及上面两式，该项绝对值至多
$$
 C (Z+H)^{1/2}[Z(e^{Ct}+Z)]^{1/4}
      \le 4H+C Z+C e^{Ct}.
$$
于是 $D E\operatorname{tr}W^4\le C e^{Ct}$。所有尖球投影仅用了二范数收缩。任意两行的梯度（各演化至多 $L$）由 Poincaré 满足
$$
 \operatorname{Var}\langle u_i,u_j\rangle
 \le CD E[\|W_i\|_{\rm op}^2\|u_j\|^2+\|W_j\|_{\rm op}^2\|u_i\|^2]
 \le C e^{CL}V^{-1/2}.
$$
这里最后一步用梯度的四矩和 Hessian 的四次迹。

对每行 $\sqrt V(z-Ez)$ 取末段 $L$ 的真实转移鞅。远端余项的二矩范数为 $O(e^{-cL})$，由 (4) 和原半群弛豫得到。取共同噪声路径形成向量鞅，括号密度的每项为上述对应两梯度内积的两倍乘窗口指示。因总维数固定，括号密度与期望之差的 Frobenius 范数在时间上的期望积分为 $O(e^{CL}V^{-1/4})$。白化正方差传感噪声后，对有界测试用协方差为单位阵加剩余期望括号的反向热流。Hessian 与任意矩阵 $M$ 的配对至多 $\sqrt2\|M\|_F$ 乘测试上确界，由高斯二次型方差公式即得。Itô 比较给出同阶总变差上界，只需括号一矩可积。恢复远端余量和真实协方差各付出 $O(e^{-cL})$，分别用噪声平移与高斯协方差插值。取固定小倍数的 $\log V$ 作为 $L$ 得，条件于任一波数，
$$
      \operatorname{TV}(p,G_p)\le C V^{-\nu},\qquad \nu>0,              \tag{6}
$$
$G_p$ 是与实际电影同均值同协方差的高斯律，常数对相位、波数和固定帧数统一。这不是对不同波数混合后仍为单个高斯的断言。两机同帧联合律由相同协方差和 (6) 立即得到总变差至多 $C V^{-\nu}$。

## 4. 两个方向的 KL 和相位

条件于非零波数，记正反向噪声白化后的密度为 $p,q$，对应同协方差高斯密度为 $g,r$。四个密度均介于 $c e^{-|z|^2/2}$ 和 $C$ 之间，因原信号中心化、二矩一致有界而可用 Jensen。所有密度都有一致四矩。令 $\epsilon=C V^{-\nu}$，(6) 给出
$$
 |D_{\rm KL}(p\Vert q)-D_{\rm KL}(g\Vert r)|
     \le C\sqrt\epsilon+\int g|\log q-\log r| .
$$
确实，熵项用 $x\log x$ 的中值定理，交叉项先换积分测度。两次代价均至多 $C\int |p-g|(1+|z|^2)\le C\sqrt\epsilon$。剩余项在 $|z|^2\le\log(1/\epsilon)$ 内由对数导数上界及 $\int|q-r|\le 2\epsilon$ 支付 $C\sqrt\epsilon$，球外由高斯 $g$ 的尾和对数二次包络支付 $C\epsilon^\delta$，$\delta>0$。因此 KL 误差为 $O(V^{-\gamma})$，不需要假设二次读数本身有高斯尾。

两个高斯协方差矩阵的特征值都在 $[1,C]$。各单通道自相关在时间反演下不变。两者差仅在交叉滞后项，为固定噪声因子乘 $\cos\phi\,A_c(t)$，$t=h,2h$。差的 Frobenius 范数至多 $C h|\cos\phi|$。由 $x-1-\log x\le C(x-1)^2$ 在相应紧区间成立，高斯 KL 至多 $Ch^2\cos^2\phi$。这就得到 (2) 右侧。保留波数标签时取逐行平均，去掉标签再用数据处理。给定任意严格小于一半的目标等先验错误率，正交相位所需独立记录数至少为 $\Omega(V^\gamma)$，由 Pinsker 和 KL 可加性得到。没有给出该相位测量的最优成本上界。

## 5. 两种读法均可核对耗散密度

记 $\rho_R=\dot{\mathcal S}/V$。以下是随机波数平均，不把单个有利模式当成全谱。

**有号读法。** 在同相时由 (3)–(5)，只用均匀非零对，取 $\frac{N-1}{2Vh}J$ 的期望与 $\rho_R$ 相差至多 $C(h+V^{-1})$，其中 $O(V^{-1})$ 正是零模遗漏。其单条方差至多 $C h^{-2}$。用第 2 节相同算法也可把基函数取常数补齐零模，只要有该行的第二读数并消去均值。

**时间偶读法。** 两机都可单独使用 (1) 的第一通道。根据[曲率恒等式](LOCAL_ZH.md)，设 $C_X(t)=E\langle X_0,X_t\rangle$，
$$
 \rho_R=-C_X''(0+)+9D\operatorname{tr}K-\beta DN+
                          (DN/6)\,C_X(0).
$$
这里 $C_X(0)$ 是未中心化的总二矩，单靠非零频率看不到均值。为完整采样，可让两台相机同时以概率 $1/2$ 改取零模，第一通道改读 $\sqrt V q+Z_1$，$q=\int X$，第二通道读纯噪声，保存波数标签。零模的中心化线性读数也满足 (6)，自协方差时间对称，中心平移不改变 KL。故这一混合仍满足 (2)，下界乘 $1/2$。

等价于以概率 $p_0=1/2$ 取零模，以概率 $p_j=1/[2(N-1)]$ 各取一个非零实行，因正余弦两行统计相同。对一条三帧记录取权 $\omega_j=1/(V p_j)$，第一通道噪声方差为 $\sigma_1^2$。于是
$$
 E[\omega_j(U_0^2-\sigma_1^2)]=C_X(0),\qquad
 E[\omega_j((U_t-U_0)^2-2\sigma_1^2)]=2(C_X(0)-C_X(t)).
$$
两式右侧都可由时间反演对称统计量估计，单帧或一阶相邻差的平方可再与其倒放版本取平均。用第二式在 $2h$ 与 $h$ 的期望差（后者乘 2）除以 $2h^2$ 得 $-C_X''(0+)+O(h)$。第一通道零模的未中心化均值可以为 $O(\sqrt V)$，但 $\omega_0=2/V$，所以加权第一项的二矩仍统一有界。差分则自动消去该均值。由 (4) 其余行同样有统一四矩，单条曲率估计方差至多 $C h^{-4}$。若允许按精度调物理帧距，取 $h$ 为足够小的固定倍数乘 $\varepsilon$，则固定成功概率下 $O(\varepsilon^{-6})$ 条独立电影即可估计到绝对误差 $\varepsilon$，常数不随体积变化。这里使用已知的物理时钟、热噪声、传感标定、几何和势参数。固定帧距的方向判别与精度趋零时的曲率估计是不同任务。

[核验脚本](check_m1.py)检查相位、迹、时间符号、噪声和随机频率权重。它只核对代数与反例边界，未运行物理轨道。

