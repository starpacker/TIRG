# 原 A 四腿的真实二阶曲率与四帧距联合约束

**结论。** 保留原 $R=3,r=u=1,H_{\rm ext}=0$、连续主动稳态、原 A 相机和原单参数驱动 $g\beta$。取 $a=(1,0,0)$，$e=(0,1,0)$，$b=a+e$，$c=b+e$，$q=2b$。定义

$$
 W_c(t;g)=\Re E_g[X_a(0)\bar X_b(0)^2X_c(t)
             -X_c(0)X_a(t)\bar X_b(t)^2],\qquad f(t)=[g^2]W_c(t;g).
$$

$[g^2]$ 表示 Taylor 系数，已含 $1/2!$。各非零时距可用原读数直接取均值，因为圆复高斯的非共轭二次噪声均值为零。推导 $t=0$ 的导数用潜场的平滑延拓。得到

$$
 \boxed{-3.8500<f''(0)<-0.9749.}                                      \tag{1}
$$

这是沿原驱动、完整主动稳态校正后的结论，包含所有模，不需要指定先前 Hodge 分解的某一条隐藏腿主导。由于 $f(0)=0$，(1) 已排除原四腿测试在二阶恒等退化。它也给原时钟下必须满足的有号抵消量。若 $f(h),\ldots,f(4h)$ 在 $h=.004$ **全部为零**，则

$$
 \sup_{0\le t\le.016} f^{(5)}(t)>18\,279\,375,\qquad
 \sup_{0\le t\le.016} (\partial_t+50)^5 f(t)>12\,041\,860.     \tag{2}
$$

这里甚至不取绝对值。第 5 节给所有平移率及可直接对接被动谱的精确余项。尚未证明 (2) 与真实五阶导数矛盾，故并未在 $.004$ 宣告 $H_A$ 的二阶振幅非零。没有引用固定 $g=.02$ 证书作为弱驱动系数。

## 1. 由两个三角的联合静态响应定价

写 $L_g=\Delta+\mathfrak b_g\cdot\nabla$，真实稳态为 $\mu_g$，$K_i=9|i|^2$，$\beta_i=\sum_{p+l=i}(-9p\cdot l)X_pX_l$，原硬球上的所有卷积均保留。置 $F=X_a X_{-b}^2$，$G=X_c$。两槽涉及互斥的实坐标，有

$$
 W_c''(0;g)=-2\Re\mu_g[\Gamma(F,L_g G)-\Gamma(G,L_g F)] .
$$

由平稳性对 $F L_gG-G L_gF$ 作用生成元即可。复双线性约定 $\Gamma(X_k,U)=\partial_{X_{-k}}U$。因 $F$ 的腿与 $G$ 不重叠，导数不击中 $F$ 的剩余乘子。梯度漂移的 Jacobian 对称，主动部分
$\partial_{X_{-j}}\beta_c-\partial_{X_{-c}}\beta_j=2(K_j-K_c)X_{j+c}$。故

$$
 W_c''(0;g)=4g\mu_g P,\quad
 P=\Re(54 X_a X_e X_{-b}+36 X_b^2 X_{-q}).
$$

实际固定盒的弱导数和有限次初始时间导数可交换。具体可对多项式作带积分余项的生成元 Taylor 式，$L_g^jF,L_g^jG$ 对 $g$ 仍是多项式。初态比在小邻域的 $L^2(\mu)$ 解析性见前包 rays/weak.md 第 2.2 节。对实参数在有限窗内，漂移的 Jacobian 对称部有一致常数上界，因为对任意单位方向对应的场 $\psi$，$\int\phi^2\psi^2$ 在 $\|X\|=1$ 的两单位球面乘积上有正下界（有限三角多项式的乘积不恒为零），可吸收主动项的一次增长。径向耗散给各阶矩对初值至多多项式增长。故解流对参数的一阶、二阶变分由线性方程及多项式源控制，依次有相同的矩界。局部化后求导并用这些矩界去截断，即得积分余项的二阶系数有界。逐时对导数的同样论证给出下文所需的 $C^5$。此处 $P$ 可先按 48 个带符号轴置换取平均，后文不再区分。

**去掉不可见零模的平移。** 对每个 $g$ 用 $Y=X-42g\mathbf e_0$ 作数学坐标变换，$\mathbf e_0$ 是空间常数。$F,G,P$ 和全部相机读数不变，外场没有调整。真实被动态 $\mu\propto e^{-U}$，$U=\sum_i(K_i+1)|X_i|^2/2+\int\phi^4/24$。变换后的漂移一阶项为

$$
 V=\beta-42\,\nabla\partial_0U=\beta-42(\mathbf e_0+\Pi\phi^2/2).
$$

这里 $\Pi$ 为原截断。只在静态一阶导数使用此式。若改用变换后完整动力学计算时间二阶系数，则需保留对应高阶项，或先用可逆性证明纯梯度二阶项抵消。记 $s$ 为变换后相对 $\mu$ 的稳态密度一阶系数，$A=-L_0$。由平稳性

$$
 \mu s=0,\quad \langle s,A u\rangle_\mu=\mu(V\cdot\nabla u),\quad
 f''(0)=4\mu(s P).
$$

任意常数平移斜率都可用。取 42 是为了降低零模平均源，不涉及选看物理样本。

## 2. 分数二范的电荷上界

记 $D=\nabla$，$D^*$ 是 $\mu$ 下的伴随，$A_1=A I+\nabla^2U$。由 $DA=A_1D$、$A=D^*D$，在去均值空间

$$
 \|s\|_{2,\mu}^2=\|A^{-1}D^*V\|^2\le \langle V,A_1^{-1}V\rangle_\mu .
$$

可取 $A$ 的正本征向量 $u_n$，则 $Du_n/\sqrt{\lambda_n}$ 是 $A_1$ 的正交单位本征族，Bessel 即证。下述界沿用协作分支的被动电荷谱隙及 Schur 等时功率方法，复算脚本直接重新枚举全部标量输入。

置 $a_i=K_i+1$，$P_i=\mu|X_i|^2$。对电荷 $i$ 且场反号偶的中心化标量，真实谱下界可取

$$
 \omega_i=9\|i\|_1+2\max(1,\lceil\|i\|_\infty/2\rceil).
$$

证明对非平凡电荷及奇偶性取扇区底本征函数，梯度每一分量减去一腿电荷并翻转奇偶性。$A_1\ge A I+\operatorname{diag}(a_i)$ 给每走一腿至少付 $a_i$，迭代至平凡扇区，未终止的路径经 $n$ 步至少付 $n$。总长 $m$ 的偶路径满足 $\sum |k_j|^2\ge \|i\|_1+(\|i\|_\infty-m)_+$，来自逐腿整数平方超过各分量绝对值之和的余量。于是代价不低于上式。零电荷中心偶函数下界 2 由梯度奇性和全域下界 1 得到。另对偶标量有
$\operatorname{Var}U_1\le\frac12\sum_j\mu|\partial_jU_1|^2/a_j$，把各坐标按 $\sqrt{a_j}$ 白化，所得势 Hessian 至少为单位阵，再用同一偶谱隙即可。

总功率 $Z=\sum P_i$。在第 $i$ 个固定单位向量上，$P_i=\langle \mathbf e_i,A_1^{-1}\mathbf e_i\rangle$，由一阶梯度交织或对 $X_i$ 的 Poisson 方程得出。对该方向作标量 Schur 消元，$A_1$ 的对角均值为 $a_i+Z/2$，剩余第 $j$ 分量是 $\tfrac12(\phi^2)_{j-i}$ 的中心化版本。故

$$
 P_i^{-1}=a_i+Z/2-\Delta_i,\quad 0\le\Delta_i\le D_i=
 \tfrac12\sum_j\frac{\sum_{p+k=i-j}1/(a_p a_k)}{a_j+\omega_{i-j}}.
$$

这里 $P_k\le1/a_k$，平方场用偶方差界。检验
$\sum 1/(a_i+3.340/2)>3.340$ 与
$\sum 1/(a_i+3.396/2-D_i)<3.396$
即得 $3.340< Z<3.396$，从而得到逐模 $P_i^L,P_i^U$。

对 $V$ 本身，写 $c_{ij}=-9i\cdot j-21$。对角向量形式下界可将常数项单独保留，其他分量都用电荷下界。用偶方差不等式得到

$$
 \boxed{\|s\|_{2,\mu}^2\le
  \left(-42+\sum_i(K_i-21)P_i\right)^2+
  2\sum_{i+j=k}\frac{c_{ij}^2P_i^U}{a_j(a_k+\omega_k)} <17.614^2 .}     \tag{3}
$$

零模均值区间 $[.76676,2.09598]$。第一项使用 $a_0=1$，没有把常数方向误计为中心偶函数。这个分数是特定平移下的全场分数，与 B 读数的后验范数不同。

## 3. 双重 Poisson 试探与全部余项

只作解析比较，取实正交高斯 $\gamma$，各腿精度 $m_i=K_i+5/2$，$s_i=1/m_i$，$\sigma^2=\sum_i s_i$。$A_\gamma$ 为正的 OU 算子，$W=U-U_\gamma-\gamma(U-U_\gamma)$。令 $d=-3/2+\sigma^2/2$。则

$$
 W=\tfrac1{24}\int:\phi^4:_\gamma+\tfrac d2(\|X\|^2-\sigma^2),
 \quad(\nabla W)_p=dX_p+\tfrac16(:\phi^3:_\gamma)_p.
$$

由 $\int\phi^4\ge\|X\|^4$，$W\ge-C$，$C=27/8+\sigma^4/8-3\sigma^2/4$。用
$\gamma W^2=d^2\sum s_i^2/2+\sum_m(\sum_{i+j=m}s_i s_j)^2/24$，
$\gamma e^{-W}\ge1$ 和 $e^{-2x}-1+2x\le (e^{2C}-1-2C)x^2/C^2$（$x\ge-C$），复算得

$$
 \rho=d\mu/d\gamma\le 9.665,
 \qquad \|\rho-1\|_{2,\gamma}^2\le .6181 .
$$

对任意实试探多项式 $u,w$，置
$R=A u-P$、$B=V\cdot\nabla u-A w$。则有无需数值积分的完整误差式

$$
 \left|\mu(s P)-\gamma B\right|\le
 \sqrt{.6181\operatorname{Var}_\gamma B}
 + 17.614\sqrt{9.665\operatorname{Var}_\gamma R}.              \tag{4}
$$

因为 $\mu(s P)=\mu B-\mu(sR)$，$s$ 对常数正交，两个余量都可在高斯均值处中心化。代码用 (3) 的未截位上端代替 17.614，先合并有号多项式再计价。真实 $\mu$ 和 $A$ 始终保留。

**试探与复算细节。** 以 $z=A_\gamma u,\ y=A_\gamma w$ 为坐标，常数置零。对向量场 $D_0$ 写 $T_{D_0}=D_0\cdot\nabla A_\gamma^{-1}$。则 $R=z+T_{\nabla W}z-P$，$B=T_V z-y-T_{\nabla W}y$。对 Wick 多重集按 48 个有符号置换归并，每个基是对应字的轨道平均，若单个字的重数为 $n_i$，其轨道平均范数平方为 $\prod_i n_i!s_i^{n_i}$ 除以轨道大小。复坐标用 Hermitian 内积，空间反演确保平均为实。$A_\gamma^{-1}$ 只需除以各腿精度之和。作用 $T$ 时逐标签删去一腿，乘该行向量场，与余腿之间枚举所有跨因子的相反动量配对。先合并轨道是精确的，因为算子与立方对称作用交换。

先按高斯范数选 $T_{\nabla W}P$ 最重的 155 个非常数轨道，另加零模三次 Wick 字。取 $z=P$ 减去被选的首轮修正，在该子空间以 $z\leftarrow z-.72 R$ 迭代两次。固定 $z$ 后取 $T_V z$ 最重的 42 个非常数轨道初始化 $y$，在这些轨道上用 $y\leftarrow y+.72 B$ 两轮。选择过程只构造试探，**不要求选取最优，也不按被选子空间截断误差**。最终 $R$ 有 236278 个键，包括收缩与同轨道抵消。计算结果为

| 项 | 包络或上限 |
|---|---:|
| 第一项中心 $\gamma B$ | $[-.60312161,-.60312160]$ |
| 静态余量 | $.082661$ |
| 分数余量 | $.276715$ |
| $4\mu(sP)$，用内部未截数值 | $[-3.8500,-.9749]$ |

复算使用 IEEE binary64、逐运算向外扩一格，不允许 fast-math、收缩乘加或取消断言。$e^C$ 由正 Taylor 40 阶加显式几何尾上包。表内端点为便于阅读向外显示，程序断言在打印前执行。建议在本目录执行

```sh
g++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math wick.cpp -o /tmp/verify_tirg_curvature
/tmp/verify_tirg_curvature
python3 -B peano.py
```

## 4. 四帧距联动的正核余项

令 $h=1/250$，$\omega\ge0$ 任意，$r=\omega h$。设 $g_*(x)=e^{rx}f(hx)$，$x\in[0,4]$。取
$$
 d_1=(-25,48,-36,16,-3)/12,\qquad
 d_2=(35,-104,114,-56,11)/12,\qquad w=d_2-2r d_1 .
$$
两行是在 $0,1,2,3,4$ 的节点上精确到四次多项式的零点一阶、二阶导数。因 $g_*(0)=0$，$g_*''(0)-2r g_*'(0)=h^2 f''(0)$。积分 Taylor 公式逐项相减给

$$
 \sum_{n=1}^4 w_n e^{rn} f(nh)
 = h^2 f''(0)+h^5\int_0^4 K_r(x)e^{rx}[(\partial_t+\omega)^5 f](hx)\,dx,
 \quad K_r(x)=\frac1{24}\sum_{n=1}^4 w_n(n-x)_+^4.             \tag{5}
$$

$K_r\ge0$。在四个单位区间分别将 $d_2,-d_1$ 的段多项式转成 Bernstein 基，所有系数非负，见 peano.py 的逐项有理检验。记 $C_r=\int_0^4 K_r e^{rx}$、$L_r=\sum_{n=1}^4|w_n|e^{rn}$。则

$$
 \max_{1\le n\le4}|f(nh)|
 \ge \frac{h^2}{L_r}
 \left[.9749-h^3 C_r\sup_{0\le t\le4h}(\partial_t+\omega)^5 f(t)\right]_+ .
$$

$C_0=5/6$，$C_r=(r^2+\sum_{n=0}^4w_n e^{rn})/r^5$ 对 $r>0$ 成立。式 (2) 由此得到。即使五阶普通导数很大，也可以使用消去单一衰减率的平移式。不存在从 (1) 直接到固定时距的符号推论。

## 5. 对实际谱计算的简化

对指数 $e^{-\lambda t}$，将式 (5) 的余项除以 $h^2$ 并换号，得
$$
 B_\omega(\lambda)=\lambda^2-h^{-2}\left(r^2+\sum_{n=0}^4w_n e^{(\omega-\lambda)nh}\right),
 \quad x=1-e^{-(\lambda-\omega)h}.
$$
此处额外的 $r^2$ 用于非零常数初值，对所有 $f(0)=0$ 的和自动抵消。直接求导得
$$
 B_\omega(\omega)=B_\omega'(\omega)=0,\qquad
 \boxed{ B_\omega''(\lambda)
 =2x^3\left[4(r+25/12)(1-x)+x\right]. }                            \tag{6}
$$

因而在 $\lambda\ge0$ 上，$B_\omega''$ 在 $\omega$ 以下为负、以上为正，且三阶消零。对被动点的 $j=0,1,2$ 次 Duhamel 插入，先在有限谱和上取
$\sum_{i=0}^j t_i\lambda_i$（$t_i\ge0,\sum t_i=1$）并按单纯形均匀概率测度积分。每一条路径的时间函数是 $t^j e^{-\lambda t}/j!$ 在这个凸组合上的平均，故相应余量恰是 $(-1)^j B_\omega^{(j)}(\lambda)/j!$ 的平均。第二次插入只需 (6) 的乘子。相较直接用五阶绝对矩，二次插入在大谱值只需有界乘子，一次插入至多线性，零次至多二次。若采用无限谱或有限 Ritz 截断，还须给缺失部分提供收敛与误差估计，不能把各条路径当正测度。

例如对 $\omega=50$ 和所有被动谱值 $\lambda\ge0$，式 (6) 给 $|B''_{50}|/2<1.5$。负段 $x\in[1-e^{.2},0]$ 直接估计，正段在 $x=3a_0/(4(a_0-1))$ 或端点取极值，$a_0=4(.2+25/12)$。在 $30\le\lambda\le70$ 上进一步小于 $.006$。这说明选 $\omega$ 可压低近共振的二次插入。它没有同时压低所有大谱值的有号和。

## 6. 在真实半群上只保留二阶以下时间导数

上一节的乘子也能在全场直接使用，无需假设谱路径的绝对可和性。对 $j=0,1,2$ 写
$$
 H_j(t)=t^j Z(t)/j!,\qquad
 \mathfrak R_j[Z]=H_j''(0)-h^{-2}\Big(r^2H_j(0)+\sum_{n=0}^4w_ne^{rn}H_j(nh)\Big).
$$
令 $D_\omega=\partial_t+\omega$，$\mathcal T_u Z(t)=e^{\omega u} Z(t+u)$，$\Delta_u=I-\mathcal T_u$，
$\mathcal M_u=\Delta_u^3(a_0 I-(a_0-1)\Delta_u)$，$a_0=4(r+25/12)$ 固定不随 $u$ 变。只用 $[0,4h]$ 上的值，对 $C^{2-j}$ 函数有
$$
 \boxed{
 \begin{aligned}
 \mathfrak R_2[Z]&=[\mathcal M_h Z](0),\\
 \mathfrak R_1[Z]&=2\int_0^1 [\mathcal M_{vh}D_\omega Z](0)\,dv,\\
 \mathfrak R_0[Z]&=2\int_0^1(1-v)[\mathcal M_{vh}D_\omega^2 Z](0)\,dv .
 \end{aligned}}                                                     \tag{7}
$$
第一行是 (6) 对移位算子的多项式恒等式。记 $Z_v(t)=e^{-(1-v)\omega t}Z(vt)$，有 $\partial_v Z_v=t(D_\omega Z)_v$。从定义逐项微分即得
$\partial_v\mathfrak R_j[Z_v]=(j+1)\mathfrak R_{j+1}[(D_\omega Z)_v]$（$j=0,1$）。在 $t=0$ 处只须微分关于 $v$ 的显式多项式。各 $\mathfrak R_j[Z_0]=0$ 由节点精确性得到，积分一或两次即证。总时间有限且各移位同向，(7) 保留同一次插入内的有号三阶差分。

**实际源的降阶。** 令 $T_t=e^{-tA}$，$B=V\cdot\nabla$ 为第 1 节平移后的导子。完整平移后的生成元为
$$
 -A+gB-g^2(42^2/2)X\cdot\nabla -g^3(42^3/6)\partial_0 .
$$
这里 $\beta$ 不依赖常数模。二阶新项是势 $42^2\|X\|^2/4$ 的负梯度漂移。它对二阶系数的贡献正是该漂移单独作为一阶改变量在被动点的平稳线性响应，包含相应的初始密度导数。该单参数族可逆，故任意时距的反序差响应为零。故计算 $f$ 可同时删去新二阶项及其初始密度贡献。

令 $\nu$ 为删去上述梯度贡献后的二阶初始密度系数，满足 $\mu\nu=0$，$\mu(\nu A u)=\mu(s B u)$。按 $\theta_k\ge0,\ \sum_{k=0}^j\theta_k=1$ 的均匀概率测度取平均，定义实值的状态函数
$$
 z_j(t)=\mathbb E_\theta\Re\{F T_{\theta_0 t}B T_{\theta_1 t}\cdots B T_{\theta_j t}G
                     -G T_{\theta_0 t} B T_{\theta_1 t}\cdots B T_{\theta_j t}F\},
 \qquad r_j=\mathfrak R_j[z_j].
$$
$j=0$ 时只有一个 $T_t$。Duhamel 公式为
$f(t)=\mu(\nu z_0(t))+t\mu(s z_1(t))+t^2\mu z_2(t)/2$。
可在固定有限时间窗对多项式作此展开。被动流的一阶变分范数至多 $e^{-t}$，高阶变分由相同的收缩方程加多项式源给出，有限阶空间导数的矩对初值至多多项式增长。插入 $B$ 及有限次 $-A$ 保持这些界，故 (7) 可在单纯形和稳态期望内使用。平移后的多项式漂移改变量对场至多二次，前包 rays/weak.md 第 2.2 节的图范数相对界与解析投影论证可直接用于变换后的算子，给出 $s,\nu\in L^2(\mu)$。

可逆性逐时给 $\mu z_0(t)=0$。把 $r_0$ 代入被动中心化 Poisson 方程得到
$$
 \boxed{\mathcal R=\mu r_2+\mu\{s(r_1+B A^{-1}r_0)\},\qquad
 \sum_{n=1}^4 w_n e^{rn} f(nh)=h^2(f''(0)-\mathcal R).}               \tag{8}
$$
下述有界性保证将 $\mu(\nu A u)=\mu(s B u)$ 延拓至这个解。于是四帧距全消必须满足 $-3.8500<\mathcal R<-.9749$。若能单侧证明 $\mathcal R\ge -b$ 且 $b<.9749$，就有 $\max_n |f(nh)|\ge h^2(.9749-b)/L_r$。这里已经去掉整个未知的二阶稳态密度，也无需把 $s$ 换为未平移的大分数。

**可供后续数值证书使用的误差界。** 对光滑试探 $u,w,v$ 置
$$
 J=r_2+B u-Aw,\qquad M=A u-r_1-Bv,\qquad N=r_0-A v .
$$
则
$$
 |\mathcal R-\gamma J|
 \le\sqrt{.6181\operatorname{Var}_\gamma J}
 +17.614\sqrt{9.665}
 \left(\sqrt{\operatorname{Var}_\gamma M}
       +K\sqrt{\operatorname{Var}_\gamma N}\right),
 \qquad K^2=2\cdot42^2+12\cdot123^2\cdot102^2 .                       \tag{9}
$$
事实上 $\mathcal R=\mu J-\mu(s M)+\mu(s B A^{-1}N)$，且 $\mu N=0$，故只须证 $\|B A^{-1}N\|_{2,\mu}\le K\|N\|_{2,\mu}$。逐行卷积至多 123 项，$|c_{ij}|\le102$，于是
$|V|^2\le 2\cdot42^2+2\cdot123\cdot102^2\|X\|^4$。
对任意紧支撑光滑 $p$ 积分散度 $X p^2 e^{-U}$，利用
$X\cdot\nabla U\ge \|X\|^2+\|X\|^4/6$ 以及
$2p X\cdot\nabla p\le\|X\|^2p^2+|\nabla p|^2$，
有
$$
 \mu(\|X\|^4 p^2)\le6(123\mu p^2+\mu |\nabla p|^2).
$$
在 $p=\partial_i A^{-1}N$ 上求和，使用 Bochner 公式
$\|\nabla A^{-1}N\|_2^2+\|\nabla^2 A^{-1}N\|_2^2\le\|N\|_2^2$
即得。紧支撑检验到算子域的延拓可由 $A$ 酉共轭为势 $|\nabla U|^2/4-\Delta U/2$ 的有下界 Schrödinger 算子并用其紧支撑光滑核得到。粗常数 $K$ 只作兜底，实际用时宜先保留有号的 $B A^{-1}N$，再对最后的误差用此常数。式 (9) 是待代入动态余量的充分估计，尚无把 (8) 的 $\mathcal R$ 推出所需区间的数值界。

**适用边界。** 本文证明了一条原相机、真实三维相互作用、真实物理源方向的二阶曲率符号，给出排除冻结时距退化的显式剩余要求。该曲率对单个 $g^2$ 系数有效，不给两源矩阵的最小奇异值、固定 $g$ 的均匀延拓、物理临界幂或完整 KL 下界。Gate D 仍开。
