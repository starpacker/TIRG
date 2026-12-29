# D-B04 · 固定主动驱动下的宽带回返与同轨道正号

> **第二轮更新**　真实主动协方差在三组全轨道与原相机若干条固定荷线上有正下界。跨线、非中心化与方向核未定。 请先读 ROUND2_ZH.md、LINE_ZH.md。下文保留第一轮的编号和原界，供交叉引用。

## 第一轮正文

**PARTIAL。** 在真实主动场上，外壳每一行都能经由非零大动量差进入宽内带，给定原相机读数后这部分仍有不可忽略的条件方差。对一组实际荷的带权完整势 Hessian 逆，全部同轨道非对角相加仍严格为正。下面给出三个分开的数学结果及剩余有号项。它们还不能确定偶源在时间方向 KL 中是否压过 $J_Bp_B$。

基准为 starpacker/TIRG 的 813cc4a583155d6f5d0238eb9ebed7a07ddd816a，悬赏目录 TIRG_Phase03_BOUNTIES_20261229，D-B04。输入包括 Agent3 的 orbit.md、feedback.md 及同批资料的 force.md、filter.md。继承原连续稳态径向四次势尾，假定 $-1\le\tau=r_R/R^2\le C$。这里未验证临界调谐满足此窗口。用 $R$ 表示尖锐球截断指标，无 $R=\xi$ 假设。未生成轨迹，原相机五帧工程间隔仍为 .004。

## 1　源、单位和两处必须分开的逆

采用协作者 orbit.md 的外层低荷协方差项归一化。选 $b=(1,1,0),\ j=2b,\ k=b,\ q=3b$，轨道 $\mathcal O$ 为 $q$ 的 12 个立方像。$2b=a+c$ 是原 A 四腿组合中间荷，$3b$ 是内部测试荷，不增加可见模式。对每个 $r\in\mathcal O$ 同时取 $j'=2r/3,k'=r/3$。写 $B_R=\{|x|\le R\}$，$O=\{R-12\le |x|\le R\}$，$x=z+r,\ y=z+l$，$r,l\in\mathcal O_z=\{r:z+r\in O\}$，

$$
 D_r(z)=1_{x-j'\notin B_R}-1_{x-k'\notin B_R}
       =1_{z+j'\in B_R}-1_{z+k'\in B_R}.
$$

对任意矩阵 $C$ 定义

$$
 T_W(C)=\frac{1}{12}\Re\sum_{z,r,l}D_r(z)
     E[W\bar X_r X_l C_{xy}],\qquad
 P_W=\tfrac1{12}\sum_r E[W |X_r|^2].
$$

$0\le W\le1$ 可取真实 B 电影后验标记的平方或原 A 电影事件。这里是对 12 条物理荷行显式取平均，不要求相机权自身具有立方对称性。对于未平均的某一行不能这样推断。条件化 $\pi$ 取含这些低荷及原可见读数的真实信息，$W$ 对它可测。$m_x=\pi X_x$，$C^\pi_{xy}=\pi(X_x\bar X_y)-m_x\bar m_y$。于是 $T_W(C^\pi)+T_W(mm^*)$ 是这组外壳未中心化 pair 的精确拆分。

在原函数
$$
 m_{x-j',j'}=\frac{-2K_x+36 x\cdot j'}{2K_x+3m_R-18x\cdot j'+2K_{j'}},\qquad K_x=9|x|^2
$$
中，$m_R\ge0$ 为分析参照精度，$m_R/R^2=O(1)$。令 $m_{\rm abs,R}=18/(18+3m_R/R^2)$。用两个原掩码各乘原函数相减时，表面常数项是 $m_{\rm abs,R}D_r$。在 orbit.md 所计两种低腿位置、恢复两个驱动因子的偶源账本中，此表面协方差候选为
$$
   2 u_Rg_R^2 m_{\rm abs,R} T_W(C^\pi)
      =\frac{m_{\rm abs,R}}{1250}T_W(C^\pi),
\quad u_R=R/3,\quad g_R=\pm.02\sqrt{3/R}.
$$
单个驱动顶点只带一个 $g_R$。该系数限于所选二驱动表面行，未包含探测器梯度和时间核。实际整行还须保留 $m_{x-j',j'}+m_{\rm abs,R}$ 等非恒定部分、非表面部分和其他低荷。对 $W$ 取方向标记的平方，单凭径向尾只有 $P_W\lesssim R E W$（有限幂下端），故 $P_W/(p_B J_B)$ 不能由 $E W\le J_B^2$ 判定。若不含另一驱动或实际低测试不同，不得借用此系数。

令 $\psi=X/\sqrt R,\ f=\psi^2$。原势的工程 Hessian 除以 $R^2$ 为
$$
 H_{ij}=a_i\delta_{ij}+\widehat f_{i-j}/6,\quad a_i=9|i|^2/R^2+\tau,\qquad
 \widehat f_p=\sum_{n,p-n\in B_R}\psi_n\psi_{p-n}.
$$
没有将乘积输出另截到 $B_R$。$I$ 是与 $O$ 不交的安全内带，$L_I$ 为嵌入的 $H_{II}^{-1}$，定义
$$
 G(I)=P_O H_{O\cup I,O\cup I}^{-1} P_O^*
 =[H_{OO}-H_{OI}H_{II}^{-1}H_{IO}]^{-1}.
$$
内带回返 $B(I)=P_O H L_I H P_O^*$ 的 $xy$ 元为
$$
 \frac1{36}\sum_{i,i'\in I}\widehat f_{x-i}
        (H_{II}^{-1})_{ii'}\,\widehat f_{i'-y}.
$$
对任意安全 $I,I'$，相对回返恰为 $B(I')-B(I)$。这里没有展开逆，也没有剔除 $x-i$、$i'-y$ 各为 $O(R)$ 而总转移固定的路径。$G$ 是**同一个真实随机场上**的势逆试探。真实非平衡条件协方差和该矩阵之差留在第 5 节。

## 2　完整逆的同轨道正号，含真实低权

设 $\alpha=9+\tau$，$C^D=G(I)/R^2$。任意 $I$ 可在全场上选择，只要安全、与 $O$ 不交。若 $P_W$ 有有限幂下端，则

$$
 \liminf_{R\to\infty}\frac{\alpha T_W(C^D)}{\pi_{\rm circ} P_W}>0.0009 ,
 \qquad \pi_{\rm circ}=3.14159\ldots . \tag{1}
$$

此处先给出不依赖角向复算的下界。使用 Agent3 同路线的核范数证书可把右端提高到 $0.18$。

**真实主动态的常数。** 物理时间 $s=R^2 t_{\rm eng}$，$V=R^3$，$D=\partial/R$，实噪声 $\sqrt{2/V}$。设 $Z=\|\psi\|_2^2,Q=\|\psi\|_4^4,y=\|D\psi\|_2$。主动项为 $9\tilde g\Pi|D\psi|^2$，$\tilde g^2=.0012$。周期分部积分给 $|\int\psi|D\psi|^2|\le\sqrt Q\,y/2$，因为 $\|\Delta\psi/R^2\|_2\le y$。于是
$$
 \tfrac12 LZ\le N_R/V + Z -9y^2-Q/18+
       9|\tilde g|\sqrt Q\,y/2
 \le 4.19+Z-(1/18-9\tilde g^2/16)Z^2
$$
对充分大 $R$ 成立。右端在 $21.75$ 已小于 $-.02$，此后严格下降。$d[Z]/ds=8Z/V$，故取足够小固定 $\lambda>0$，$L e^{\lambda V Z}/(\lambda V e^{\lambda V Z})=LZ+4\lambda Z$ 在 $Z\ge21.75$ 一致严格负，下方一致有上界。由平稳性和径向尾可截断再取极限，得到 $\Pr(Z>21.8)\le C e^{-cV}$。

**压缩。** 若 $z+r\in O$，沿直线的球内格点连续，故 $D_r$ 为 0 或 1。非零要求 $z$ 在球外，且 $|z|\le R+2\sqrt2$。这时任何保留的 $z+l$ 自动在 $O$，且 $\pm l$ 至多保留一个，故 $n_z=|\mathcal O_z|\le6$。在这至多六个模的压缩上，乘子 $f/6$ 的算子范数不超过 $n_z Z/6$，由有限 Fourier 和的上确界即得。逆压缩大于等于压缩的逆，$H$ 大于等于自由对角阵，故在好事件上
$$
 (1-\delta-O(R^{-1}))I \preceq \alpha G(I)_z
         \preceq (1+O(R^{-1}))I,\qquad \delta=\frac{21.8}{8+21.8}.
$$
这一步允许任意安全完整内逆，含 $I$ 的固定平移。若 $I$ 随行而变，必须对同一 $z$ 的行列使用同一矩阵。

**迹计算。** $M_z=(D\mathbf1^\top+\mathbf1D^\top)/2$，$d_z=\sum D_r$，则 $\operatorname{tr}M_z=d_z,\ \|M_z\|_*=\sqrt{n_zd_z}$。把 $\alpha G_z$ 在 $1-\delta/2$ 处中心化，用 $\pm M_z\preceq |M_z|$ 夹住误差。逐场求和时，$|M_z|$ 的各对角元在 $z$ 上的总和对每个荷相同，按立方对称恰为 $\sum_z\|M_z\|_*/12$。同理适用于 $M_z$。因此任意相关低权也可提出 $P_W$，坏集用 $|X_r|^2\le R Z$ 与指数尾支付。

按本原格线端点计数，$\sum d_z/(12R^2)\to\pi_{\rm circ}\sqrt2$。非零块中的 $\sum n_z$ 至多为所有 $z$ 在球外、$z+r$ 在球内的成员数，总数除以 $12R^2$ 趋于 $\pi_{\rm circ}3\sqrt2$。Cauchy 给归一化核范和上端 $\pi_{\rm circ}\sqrt6$。合并得到式 (1) 左端至少 $\sqrt2[1-\delta(1+\sqrt3)/2]$。采用 orbit.md 的 $F_+\le1.95074$ 则至少为 $\sqrt2(1-\delta/2)-1.95074\delta/2$。这里的正号只涉及 $C^D$。

## 3　固定外壳，解析内环带移动时的绝对相对差

取 $I_s=[.67R-s,.85R+s]$ 的闭径向带，$0\le s\le .04R$，并向两端延拓固定长度 $d$。对任意固定整数移位 $|v|\le d$，
$$
 I_{s-d}\subset I_s+v\subset I_{s+d}.
$$
由二次变分公式，嵌入逆随子空间增大按 Loewner 序单调，故对 $F=B$ 及 $F=G$ 均有
$$
 \pm[F(I_s+v)-F(I_s)]\preceq F(I_{s+d})-F(I_{s-d}).
$$
右侧对 $s$ 的均值至多 $2d/(.04R)$ 乘最大端矩阵。$B\preceq H_{OO}$，$G\preceq a_O^{-1}$，逐个对角元至多 $C(1+Z)$。由正负夹逼和矩阵 Cauchy，任意固定 $x,y\in O$ 的绝对差平均也为 $O((1+Z)/R)$。同样适用于整数 $s$ 的望远镜求和。故 $R^{-2}$ 乘外壳行和、有限荷路由及 $W\bar X_r X_l$ 后，总绝对费用为 $O(P_W/R)$，只要求同一权不随 $s$ 改变及有限幂下端。若低荷因子已换成两枚有界电影标记且二范至多 $p_B,J_B$，二者各有有限幂下端，费用为 $O(p_B J_B/R)$。不能同时漏掉低荷因子又使用后一估计。使用 $\widehat f-\pi\widehat f$ 作两条外腿也成立，此时最大端由 $C(Q+\pi Q)$ 控制。

固定 $I=[.6R,R-4]$ 的相对差没有被平均。把任何固定 $I$ 拆成可移动核心和补带，都须保留补带完整 Schur 更新。对 $J=I\cap I'$ 与 $E=I'\setminus J$，
$$
 B(I')-B(J)=U_E S_E^{-1}U_E^*,\quad
 U_E=H_{OE}-H_{OJ}H_{JJ}^{-1}H_{JE},\quad
 S_E=H_{EE}-H_{EJ}H_{JJ}^{-1}H_{JE}.
$$
减去 $I\setminus J$ 的同型项才是固定掩码差。此公式在该处仅涉及 $B$，取 $O$ 为与两内带不交的实际外侧行集。两步高拍频完整保留。

## 4　原主动后验下非恒定高差频的条件中心回返有下端

本节用另一类信息集。$\mathcal A$ 包括原 A 或 B 的 noisy movie，也可以包含固定有限组低模的连续全历史及未来、驱动符号、独立仪器噪声。所选低模数不随 $R$ 增长。可用该信息的任意子 $\sigma$ 代数，记 $\pi=E(\,\cdot\mid\mathcal A)$。所有推导在实际正向稳态上，帧反序作为同一电影的置换。$0\le W\le1$ 对 $\mathcal A$ 可测，$h_W=E W\ge V^{-B_0}$。

取 $x\in O$，内部 $I$ 包含 $.77R\le |i|\le .82R$，处处 $a_i\ge c>0$，与 $x$ 不交。全场平方 $f=\psi^2$。在任意固定切时定义行
$$
 d_i=\widehat f_{x-i}-(\pi\widehat f)_{x-i},\quad i\in I .
$$
对 $h_W\ge V^{-B_0}$，常数可依赖 $B_0$，大 $R$ 上一致有
$$
 \frac{c h_W}{1+\log(1/h_W)}
 \ \le\ \frac1{36}E[W d H_{II}^{-1}d^*]\ \le\ C h_W. \tag{2}
$$
左端同样适用于把 $d$ 中的预测项取零，或取任意有足够有限矩的 $\mathcal A$ 可测预测。证明的见证向量只用 $|x-i|\in[.19R,.21R]$。因此可将 $d$ 在此带外直接置零。也可把两条腿换成 $f=(P_\star\psi)^2$，其中 $P_\star$ 是实偶光滑 Fourier 窗，在 $[.47R,.93R]$ 等于一，支撑于 $[.45R,.95R]$，此时两条腿都是真正高模，逆仍取完整 $H_{II}$。这里没有将两种 $f$ 的结论相加。对 $h_W$ 有固定正下端时两界同阶。

### 4.1　只改变隐藏模且首尾都为零的切线

物理漂移写为
$$
 b(\psi)=-a\psi-\Pi\psi^3/18+9\tilde g\Pi |D\psi|^2 .
$$
令 $P$ 投影到所选固定低模的正交补，$P_0=1-P$。切时取零，从 $-\eta$ 起在 $P$ 空间解适应矩阵方程
$$
 U_{-\eta}=0,\quad
 U_s'=1_{\{s<0\}}P-P M_{\psi_s^2}U_s/6,\qquad -\eta\le s\le\eta ,
$$
$M$ 含球内输出投影。取 $\chi=1$ 于负半窗，正半窗从 1 线性降到 0，令 $V_s=\chi U_s$，窗外为零。耗散性给 $\|U_s\|_{\rm op}\le\eta$。对任意 $P$ 内初始向量 $v$，由布朗控制 $\sqrt{V/2}\, A_s v$ 产生的场位移正好为 $V_s v$，其中
$$
 A_s=V'_s-Db(\psi_s)V_s
 =\chi'U_s+\chi1_{\{s<0\}}P+a V_s
   +P_0 M_{\psi_s^2}V_s/6
   -18\tilde g\Pi D\psi_s\cdot D V_s .
$$
未改变任何可见低模。控制于窗尾归零后，后续所有状态的一阶位移为零。这里吸收了高空间三次力导数，保留了低空间补偿和真实主动导数。定义实得分向量
$$
 S=\sqrt{V/2}\int_{-\eta}^{\eta} A_s^*\,dW_s^{\rm Br}.
$$
$W^{\rm Br}$ 为标准布朗运动。任意 $-\eta$ 时可测有界初始向量 $v$ 可移到该 Itô 积分内。有限维布朗分部积分给
$$
 E[W(\widehat f_p-\pi\widehat f_p)\langle S,v\rangle_{\rm bil}]
  =E[W\,D\widehat f_p(V_0v)]. \tag{3}
$$
复向量按实虚部线性延拓，用双线性配对。证明先取可见低路径的光滑柱函数，因其变分严格为零，可将权与预测同时带出导数。之后由条件期望的刻画扩展到有界可测权并对预测截断。每个固定 $R$，漂移导数的对称上界至多 $C_R(1+\|\psi\|_4)$，负三次导数可丢，径向尾保证切线和柱函数导数的有限矩。可先以紧支撑局部化并用上述矩通过极限。适应控制的散度为 Itô 积分，不需要对适应控制再求导。

### 4.2　得分的空间四范只需真实四次场尾

设 $K_y$ 为球内点值核，$\|K_y\|_2^2=N_R=O(V)$。写 $T=S/V$ 的积分过程，在位置 $y$ 的瞬时二次变差密度为 $q_s(y)=\|A_sK_y\|_2^2/(2V)$。低补偿用 $\|P_0 M_{\psi^2}\|_{\rm op}\le C\|\psi\|_4^2$，因为低空间维数固定。主动导数用 $B_s=D V_s$，有 $\|B_s\|_{\rm op}\le C\eta$，故
$$
 \frac1V\int |D\psi(z)|^2 |(B_s K_y)(z)|^2\,dz
$$
作为 $y$ 的函数，其二范至多 $C\|D\psi\|_4^2$。事实上核 $|(B_s K_y)(z)|^2/V$ 分别对 $y,z$ 积分均一致有界，由算子及其伴随的范数得出，用 Schur 检验即可。带限输入的物理导数用光滑延拓，因而
$$
 \|q_s\|_2\le C(1+\|\psi_s\|_4^4).
$$
令 $Y_s=\|T_s\|_4^4$，Itô 漂移至多 $6 Y_s^{1/2}\|q_s\|_2$，括号率至多 $16 Y_s^{3/2}\|q_s\|_2$，后者由空间积分的 Cauchy 给出。对 $(1+Y_s)^m$ 局部化，Young 不等式和径向矩给每个固定 $m$ 一致的 $E\|S/V\|_4^{4m}\le C_m$。此处不需要未投影场的六次或八次空间矩。

还能把稀有权代价降为一个对数。出固定四范球即停，选球使停时发生的概率 $\le C e^{-cV}$。此时 $\|q_s\|_2\le C$，令 $Z_s'=\sqrt{1+Y_s}$，其漂移至多 $3C$，括号率至多 $4C Z_s'$。取正函数 $\lambda'=-2C\lambda^2$ 且初值固定，Itô 公式给 $E\exp(\lambda(\eta) Z_\eta')\le C'$，因为减去指数中确定项 $3C\int\lambda$ 后为非负局部超鞅。在好集上按 $W/h_W$ 倾斜，Jensen 或分层积分给 $E W Z_\eta'\le C h_W(1+\log(1/h_W))$。坏集由上段固定高矩和指数尾支付。

### 4.3　使响应非零的高频测试

用实偶光滑窗 $P_b$ 支撑在 $[.69R,.71R]$，在更窄的固定比例子带等于一。令
$$
 u=P_b\psi_{-\eta},\quad G=P_b[\tanh(u)],\quad v_p=e^{ip\cdot y}G(y).
$$
光滑缩放核的卷积一范一致有界，故 $\|G\|_\infty\le C$。对 $.19R\le |p|\le .21R$，$v_p$ 支撑于 $[.48R,.92R]$，完整保留且 $Pv_p=v_p$。这里 $P_b$ 只是内部测试窗。

对任意预定多项式小的坏集概率，在其外 $\int\psi_{-\eta}G=\int u\tanh u\ge c_*>0$。具体地，由 force.md 定理 (1)，固定物理窗上 $\|b\|_2\le C$ 除任意次幂小的坏集。在 $-\eta$ 之前取充分短的固定时间 $\eta_0$。平坦子带的实维数至少 $cV$，区间初态加高斯增量在该带的二范至少 $c'\sqrt{\eta_0}$，例外概率指数小，条件于初态可直接用垂直于初态的坐标。漂移位移至多 $C\eta_0$。故 $\|u\|_2$ 有正常数下端，$\|u\|_4\le C$ 由径向尾得。先去掉大幅尾再用 $\tanh u/u$ 的有界区间下界便得所需结论。再取 $\eta$ 充分小，$\|\psi_0-\psi_{-\eta}\|_2\le C\sqrt\eta$ 在同类好集成立。

取 $\rho(p/R)$ 为非负光滑窗，支撑在以 $.20x/|x|$ 为中心、半径 $.01$ 的球内，内部子球取一。则 $i=x-p\in I$，$\sum_p\rho(p/R)\asymp V$。由 $U$ 方程和 $\|M_{\psi^2}\|_{\rm HS}\le\sqrt{N_R}\|\psi\|_4^2$，
$$
 \|V_0-\eta P\|_{\rm HS}\le C\eta^2\sqrt V
$$
在好集成立。$\sum_p|\langle h,v_p\rangle|^2\le C\|h\|_2^2$ 由 Parseval 可知。故下式中以 $\eta P$ 替代 $V_0$ 的误差至多 $C\eta^2 V$，由 Cauchy 和上式的 Hilbert–Schmidt 界得出，
$$
 \Re\sum_p\rho(p/R)D\widehat f_p(V_0v_p)
   =2\eta\sum_p\rho(p/R)\int\psi_0 G+O(\eta^2 V)
   \ge c\eta V.
$$
若使用 $P_\star$，导数在两处多出该窗，主项不变，因为 $P_\star v_p=v_p$ 且 $P_\star G=G$。坏集上整个和的绝对值至多 $C\eta V\|\psi_0\|_2$，选例外概率幂充分大即使乘 $W$ 也可忽略。

### 4.4　回到真实完整逆

令 $t_i=\rho((x-i)/R)\langle S/V,v_{x-i}\rangle_{\rm bil}$。这组系数是 $G S/V$ 经平滑截频和调制后的 Fourier 系数，因此 $\|t\|_4\le C\|S/V\|_4$，这里把 $t$ 视为 Fourier 多项式。由式 (3) 及上节，$\Re E[W d t]\ge c h_W$。另一方面
$$
 t^*H_{II}t\le C(1+\|\psi_0\|_4^2)\|t\|_4^2,
 \qquad E[W t^*H_{II}t]\le C_m h_W^{1-1/m}.
$$
在 $H_{II}$ 度量下 Cauchy 给出 $E[W d H_{II}^{-1}d^*]\ge c_m h_W^{1+1/m}$。再用第 4.2 节末的停时指数矩，将费用 $E[W t^*H_{II}t]$ 收紧到 $C h_W(1+\log(1/h_W))$，即得式 (2) 左端。上界来自谱隙、Parseval 和 $E[W\pi Q]=E[W Q]\lesssim h_W$。该下界还允许任意预测，是因为式 (3) 右侧不含预测。

这证明的是**宽带公共回返**。即使对给定原电影后的最优均方预测作中心化，高差频散射仍然有量级。对照第 3 节，差分可在可移动内带上变小。两个结论不能推出固定两掩码之差有同阶下端。

### 4.5　同一方法逐个保护非恒定高 pair

对任意 $0<|p|\le .21R$，包括固定非零低差频，仍可取第 4.3 节的 $v_p$。单个频率无须同时控制整个得分的空间四范。改用确定帐篷形 $\chi_\eta$ 支撑在 $[-\eta,\eta]$、峰值一，切线取 $\chi_\eta v_p$。$v_p$ 在窗初可测，且 $\|v_p\|_\infty+\|D v_p\|_\infty\le C$，由光滑带限延拓得出。其控制 $\chi_\eta'v_p-\chi_\eta Db\,v_p$ 在固定四范球内二范一致有界，故标量布朗得分 $S_p$ 停时前括号至多 $CV$。由实虚部指数鞅及坏集矩界，
$
 E[W |S_p|^2]\le C V h_W(1+\log(1/h_W)).
$
式 (3) 右端此时精确为 $2E[W\int\psi_0 G]\ge c h_W$，并对 $P_\star$ 高高腿成立。因此
$
 E[W|\widehat f_p-\pi\widehat f_p|^2]
 \ \ge\ \frac{c h_W}{V(1+\log(1/h_W))}.
$
这也是非恒定真实条件均值的逐模预测误差下端。它不约束不同 $p$ 的有号互协方差。确定帐篷切线在这些频率之外恒零，若额外给定全部 $|k|<.47R$ 的低历史或未来，本小节仍成立。第 4.2 节对完整逆的估计仍要求低空间实维固定。

## 5　真实条件均值、得分修正与尚未闭合的有号行

**条件均值。** 设 $F_x=(\widehat f_{x-i})_{i\in I}$，$\mu_x=\pi F_x$。由第 4 节在高差频窗 $\mathcal P$ 的见证和 $H_{II}\succeq cI$，加权条件方差分解给
$$
 E W\|\mu_x\|_{\mathcal P}^2
 \le E W\|F_x\|_{\mathcal P}^2-\frac{c h_W}{1+\log(1/h_W)}.
$
这里 $\mathcal P$ 取 $.19R\le |x-i|\le .21R$。真实均值在任何非零散射上均未被置零。回到完整内逆，精确式为
$$
 36\,\pi B(I)_{xy}
 =\mu_x(\pi L_I)\mu_y^*
 +\pi[d_x L_I d_y^*]
 +\mu_x\pi[L_I d_y^*]+\pi[d_xL_I]\mu_y^* .
$$
最后两项一般不为零。第 4 节控制第二项的对角下端。第 3 节移动平均的 $O(h_W/R)$ 费用分别适用于四项，交叉项用正负夹逼的双线性 Cauchy 和 $\|\mu_x\|_2^2\le\pi Q$ 即得。固定外带时尚不能把第一、三、四项写成相对 $p_B J_B$ 的小量。

**原高 pair 的主动得分。** 还有一个不依赖 Hessian 逆的下端。取 $\chi$ 为 $[-1,1]$ 上的帐篷函数，$\chi(0)=1$。以确定切线 $\chi(s)e_y$ 替换第 4 节的切线，其中 $y$ 是隐藏高模。相应控制为
$$
 A_s e_y=\chi' e_y+\chi(a e_y+\Pi(\psi^2 e_y)/6
       -18\tilde g\Pi D\psi\cdot D e_y).
$$
定义得分 $S^{(0)}$ 如第 4 节。对单 Fourier 模，$\|A_s e_y\|_2^2\le C(1+Q)$，由 Itô 矩界 $E|S^{(0)}_y|^{2m}\le C_m V^m$。切线只改一个复化坐标，实际取实余弦与正弦双坐标；低滤过甚至可以包含除该共轭对外的全部模式轨迹。令 $u=\psi-\pi\psi$。分部积分给 $\pi[u_x\overline{S^{(0)}_y}]=\delta_{xy}$，从而
$$
 R^2 C^\pi_{OO}-\pi G
 =\pi\left[u_O(Vu_O-S^{(0)}_O)^*\right]+I_O-\pi G. \tag{4}
$$
此式全部在真实主动态下，无被动 BL 替代。$I_O$ 是外带恒等矩阵。若 $0\le W\le1$ 含各低荷、$P_W$ 有有限幂下端，对每个荷以 $w_r=W|X_r|^2$ 乘该单位交矩阵的对角式，用 Cauchy 即得
$$
 E[w_r R^2 C^\pi_{xx}]\ge
 \frac{V(Ew_r)^2}{E[w_r|S^{(0)}_x|^2]} .
$$
取使 $E w_r\ge P_W$ 的一荷。分母至多 $C_m V(Ew_r)^{1-1/m}R^{1/m}$，由 $w_r\le R Z$ 和 Hölder 得到。故 $D_r$ 所选全部对角的和至少为 $c_\varepsilon P_W R^{-\varepsilon}$，这里已计 $T_W$ 的 $R^{-2}$ 换算及荷平均。

还有一块真正没有同轨道交叉项的区域。对该荷取方向 $z/|z|$ 接近 $-r/|r|$，让 $z+2r/3$ 在球内而所有 $z+l$（$l\ne r$）及 $z+r/3,z$ 在球外。$z+r$ 在球内，$D_r=1$。这样的 $z$ 有 $\gtrsim R^2$ 个。证明是取小固定开锥并稍离开并列方向，使其他平移中投影最小的 $v$ 唯一。在中心方向 $2r/3$ 比该集合中任意平移往内至少 $|r|/6$，开锥内仍留固定正间距。沿 $v-2r/3$ 的本原格线作单次平移损失的局部端点计数即得。因此这一小锥内的真实主动 $T_W(C^\pi)$ 本身有上述下端，无遗漏轨道内非对角。$T_W(mm^*)$ 在该锥也是非负。锥外矩阵不定，不能把锥内下端直接带到全和。

**缺失的有号估计。** 令 $\mathcal R^\pi$ 为式 (4) 右端。完整协方差行严格为
$$
 T_W(C^\pi)=T_W(C^D)+R^{-2} T_W(\mathcal R^\pi).
$$
第 2 节不约束第二项的符号。对该行若欲从试探转移正号，需要
$$
 \limsup_R\frac{-\alpha T_W(\mathcal R^\pi)}{\pi_{\rm circ} R^2 P_W}
 < \sqrt2(1-\delta/2)-1.95074\delta/2 .
$$
此处右端用的是外部核范证书。若还要把真实非中心化行带入，左端须同时减去 $\alpha T_W(mm^*)/(\pi_{\rm circ}P_W)$。即使这项通过，实际方向测试一般有符号，还须付清固定补带、其他轨道、非恒定原函数及实际探测器和时间权。正的共同回返可以在相对掩码中消去。静态正号也不推出电影方向正号。故尚无改变三维指数的物理反证，也未证明 $Jp$ 主导或获得 Phase 03 重开资格。

## 6　复核与来源

纯 Python 运行 python verify.py，输出见 verify.log。检查包括常数有理上包、三个小球全部掩码成员、窗口几何及驱动系数。式 (1) 的较小下端独立于 Agent3 角向程序，较大下端使用其原始有理证书。程序不验证概率不等式或临界极限，这两项分别依赖正文推导和列出的前提。

| 输入 | SHA256 |
|---|---|
| D-B04 悬赏页 | 56def3ce2cb3c0437490390e40ec865edb9f0d5a7c231d306204e56951b95963 |
| Agent3 dual/orbit.md | 2d51d55514f4f135a01361d802bd052f309650369c8e4815c5f524834c37a5dd |
| Agent3 dual/feedback.md | 4a70c22c0a014540de37250f3fa42c13dc06bcc2149761d15bc11fd407a7fcde |
| advance/field/force.md | 0fa53fab9799705f6010e04cf90c721c72ed102c5334f1bcafa09f56403ca8ba |
| advance/field/filter.md | 150cc6f95d44e59a03b89938d9e781d40b4318c885e2aede0ca0c65ea4e5e32f |
| tirg_actual_sharp_uv_nonlocal_surface.md | bb3a4e4b4fc335c9a447d8b9e23ad13358ffac8cbe87a6b298292880bee1515a |
| 扩展低荷工程系数说明 remote/gate5.md | 2c8f41d1688ab485082c4ec2f1027c679073260033a0a6129eb130979f0e0f3a |
