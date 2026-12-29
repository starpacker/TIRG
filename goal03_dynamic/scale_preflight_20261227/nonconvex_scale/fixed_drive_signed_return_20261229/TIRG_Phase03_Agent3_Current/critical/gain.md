# 真实薄壳后验的矩阵熵与各向异性二次创新

**结论。** 对原固定物理驱动的任一真实前向符号臂，在上游已证明的充分薄外壳收缩窗内，工程坐标下的中心二次创新满足
$$
 \left|E\int_{-T}^0 e^{\kappa t}\,a_{M_t}\cdot G_Q\,dt\right|
 \le C p_B J_B\sqrt{\log(eR)}\log\frac e{p_BJ_B}+C e^{-cR^2}.       \tag{1}
$$
这里 $M_t$ 可为任意低历史可预测的对称矩阵，$\|M_t\|_{\rm op}\le1$。不要求与壳上漂移对易。$T$ 可取固定 .016 或 $O(R^{-2}\log R)$ 的记忆窗，$\kappa\asymp R^2$。$G_Q$ 是同一物理臂上真实电影乘积的低历史增益。精确定义在第 5 节。若原标记有独立有限幂下端，中心二次项的工程费用为 $p_B J_B R^{o(1)}$，物理坐标再除 $R$。这消去 tirg_actual_thin_anisotropic_gain_bmo 中工程 $R^{1/4}$ 的损失。第 4 节的估计同时控制完整三阶创新矩阵。

适用范围为三维原球 $|k|\le R$，隐藏块 $H$ 为 $R-w\le |k|\le R$ 内的任一固定实 Fourier 子空间（宽度 $w$ 有与 $R$ 无关的上界），$L$ 为正交余部。$\mathcal L_t$ 是该实际低场截至 $t$ 的完整连续历史，$\pi_t=\operatorname{Law}(H_t\mid\mathcal L_t)$，$m=\pi H$，$\xi=H-m$。全场为工程坐标 $\phi=L+H$，$\psi=\phi/\sqrt R$。$u_R=R/3$，$g_R=\pm.02\sqrt{3/R}$。要求 $r_R/R^2\ge-1$ 且一致有界，或另行证明同样收缩裕量。对具体临界调谐尚未证明此窗时结论也保留这一条件。所有未倾斜后验都为原主动稳态，没有使用固定低场的 Gibbs 替身。对涉及历史变量的表达式，$\pi_t$ 一律指给定 $\mathcal L_t$ 的条件期望，不能只对当前状态积分。全历史为含物理噪声的自然物理过滤，低历史仅含其补集场路径。

用到的上游输入是 [f01b96e](https://github.com/starpacker/TIRG/commit/f01b96ed269d5a4741fdc9b43df4115dd3da0463) 所含 fn_field_actual_filter_central_moments、fn_field_actual_filter_retained_quartic 与其中引用的 shell/theorem.md。取 $R$ 充分大，$n=\dim H\le C_w R^2$。上游 Jacobian 配方留出 1% 的四次项，则对任意场 $\Phi$ 与壳中实向量 $v$，
$$
 v^T D_H b_H(\Phi)v\le -\Lambda |v|^2
     -c_0 R^2\|(\Phi/\sqrt R)v\|_2^2,
 \qquad \Lambda=c_1 R^2,\quad c_1=.05,\quad c_0=1/600 .       \tag{2}
$$
这里 $|v|$ 是实正交坐标范数，也等于空间二范。下文空间环面测度归一。此处 $D_H$ 表示状态导数，$D=\partial_x/R$ 为缩放空间导数。收缩作用在实际投影上，配对后乘积的二范没有投影。

## 1. 一个无额外幂损失的壳乘积界

对壳支撑 $v$ 有
$$
 \|v\|_4+\||Dv|\|_4\le C_w R^{1/4}|v|.                       \tag{3}
$$
按八个坐标卦限划分 Fourier 腿，坐标为零时约定唯一归属。一个卦限内 $i,j$ 的点积非负，故 $\ell=i+j$ 满足 $|\ell|\ge\sqrt2(R-w)$。固定这样的 $\ell$，至多 $C_w R$ 个有序对。确实，对候选 $i$ 放置边长 1 的不交立方体，立方体同时落在绕原点及 $\ell$ 的两个加宽定厚球壳内。两半径平方相减将沿 $\ell$ 的坐标限制在长度 $O_w(R/|\ell|)$ 的区间，第一球壳横截面积处处为 $O_w(R)$，包括极帽。因此个数至多 $C_w R$。对单卦限的复值 $v_*$，
$$
 \|v_*\|_4^4=\|v_*^2\|_2^2
 \le C_wR\sum_{i,j}|v_i|^2|v_j|^2 .
$$
加回八块用三角不等式。各 $D_i$ 不改变支撑且二范算子界为 1，得到 (3)。任意壳空间线性映射的输出仍满足此界。全程不需要锐球投影在 $L^4$ 上一致有界。

## 2. 指数小例外与固定停止高度

沿用最优中心损失 $V_p=\inf_z\pi|H-z|^p$，$p$ 为偶整数。全历史平稳下，上游结论给
$$
 E V_p\le A_p^{p/2},\qquad
 A_p=(n+p-2)/\Lambda.
$$
这里可以选择随 $R$ 变化的 $p$。理由是在每个固定有限盒证明时所有阶矩存在，上式含完整的 $p$ 依赖。用正则损失 $V_{p,\eta}$ 和 $A_{p,\eta}=A_p+\eta$，原推导的漂移上端为
$$
 p\Lambda[-V_{p,\eta}+ A_{p,\eta} V_{p,\eta}^{1-2/p}]
 \le p\Lambda A_{p,\eta}^{p/2}.
$$
对 $\eta\in(0,1]$ 用非负性停止，或将正则损失直接取 $\eta=1$。任意 $D_0>0$，
$$
 P\{\sup_{[-T,0]} V_{p,1}\ge D_0^{p/2}\}
 \le (1+p\Lambda T)(A_{p,1}/D_0)^{p/2}.
$$
选 $p=2\lceil R^2\rceil$，则 $A_{p,1}$ 一致有界。$D_0$ 固定且大于其两倍。记 $\sigma$ 为首次达到该高度或 0。除去概率至多 $C e^{-cR^2}$ 的事件，整个窗上均有
$$
 \pi|\xi|^j\le (2\sqrt{D_0})^j\quad (1\le j\le p).
$$
这是在最优 $p$ 阶中心处应用条件 Jensen 与三角不等式。停止前不论是否最终触发均有同样的逐时界。若起点已超界则所有停止积分为零。此步骤只在有限盒内对有限阶矩做 Itô，未假定未知的无限维滤波正则性。

## 3. 真实矩阵方程及熵的 Hessian

定义
$$
 C=\pi(\xi\xi^T),\quad G=\operatorname{Cov}_\pi(H,b_L),\quad
 T_j=\operatorname{Cov}_\pi(\xi\xi^T,b_{L,j}),\quad
 a_{M,j}=\operatorname{tr}(M T_j).
$$
$b_L,b_H$ 均为实际工程漂移，$I$ 为低历史标准创新 Brownian 运动。对 $\pi(HH^T)-mm^T$ 用条件矩方程，得
$$
 dC=[\pi(\xi b_H^T+b_H\xi^T)+2\mathbf1-GG^T/2]dt
       +\frac1{\sqrt2}\sum_j T_j dI_j .                         \tag{4}
$$
自适应中心的二次变差已计入 $-GG^T/2$。

取 $a=R^{-2}$，$D_*=e(4D_0+1)R^2$，
$$
 f(x)=(x+a)[1+\log D_*-\log(x+a)]-a[1+\log D_*-\log a],\quad
 F(C)=\operatorname{tr} f(C),\quad W=f'(C).
$$
停止前 $0\le F\le C_w\log(eR)$，$W$ 与 $C$ 对易且
$\ell\mathbf1\le W\le L_*\mathbf1$，其中 $\ell=1+2\log R$，$L_*=\log(D_*/a)=O_w(\ell)$。矩阵谱重根处按连续极限。对任一实对称 $T$ 在 $C$ 的本征基写 $d_i=C_i+a$，
$$
 \mathcal D_C(T)=-D^2F(C)[T,T]
 =\sum_{i,j}\frac{\log d_i-\log d_j}{d_i-d_j}|T_{ij}|^2
 \ge\sum_{i,j}\frac{2|T_{ij}|^2}{d_i+d_j}.
$$
这由 $D\log(C+a)[T]=\int_0^\infty(C+a+s)^{-1}T(C+a+s)^{-1}ds$ 和区间上 $1/x$ 的凸性得到。故
$$
 |\operatorname{tr}M T|^2\le
 \operatorname{tr}[(C+a\mathbf1)M^2]\,\mathcal D_C(T)
 \le (4D_0+n a)\mathcal D_C(T)                                 \tag{5}
$$
对所有实对称压缩 $M$ 同时成立。逐个 $T_j$ 取 $M=\operatorname{sign}(T_j)$，还能将左侧换成核范数平方 $\|T_j\|_1^2$。无需另付壳维数因子。

## 4. 熵漂移控制所有各向异性增益

令 $\Phi=L+m,\ \psi_m=\Phi/\sqrt R$，$A=D_Hb_H(\Phi)$。展开
$b_H(\Phi+\xi)=b_H(\Phi)+A\xi+N(\xi)$。常数项消失。虽然 $W$ 不必与 $A$ 对易，**$WC$ 为正半定且 $WC\ge\ell C$**。因此由 (2)
$$
 \pi\langle W\xi,A\xi\rangle=\operatorname{tr}(A WC)
 \le -\ell[\Lambda\pi|\xi|^2+c_0R^2\pi\|\psi_m\xi\|_2^2].
$$
只需在 $C$ 的本征方向应用原 Jacobian 型。该步避免了直接估计 $M\xi$ 与锐投影三次力的配对。

非线性余项准确为
$$
 R^{-2}N=P_H\left[-\frac1{6\sqrt R}\psi_m\xi^2
        -\frac1{18R}\xi^3+\frac{9\tilde g}{\sqrt R}|D\xi|^2\right],
 \quad \tilde g=g_R\sqrt R .
$$
由于 $W\xi$ 仍在壳内，配对时可直接去掉此投影。由 (3) 与 Hölder，
$$
 R^{-2}|\langle W\xi,N\rangle|\le
 C_w L_*\big[\|\psi_m\xi\|_2 |\xi|^2+|\xi|^4+|\xi|^3\big].
$$
第一项用 $\|\psi_m\xi\|_2\|\xi\|_4\|W\xi\|_4/\sqrt R$，第二项用 $\|\xi\|_4^3\|W\xi\|_4/R$，第三项用 $\|W\xi\|_2\||D\xi|\|_4^2/\sqrt R$。第一项经 Young 吸收到 $c_0\ell\|\psi_m\xi\|_2^2$，剩余系数 $O_w(L_*^2/\ell)=O_w(\ell)$。停止前条件三、四阶矩有常数界。再用 $2\operatorname{tr}W\le2nL_*$ 及 $-\operatorname{tr}(WGG^T)\le0$，对 (4) 作 Itô 得
$$
 dF\le [C_w R^2\log(eR)-\tfrac14\sum_j\mathcal D_C(T_j)]dt+d\mathfrak m .
$$
局部化后可用有限盒矩与停止前 $F,W$ 有界取条件期望，或对非负积分用 Fatou。乘 $k(t)=e^{2\kappa t}$，对任一低历史停止时刻 $\tau<\sigma$ 积分。$k'\ge0$，$\int k'\le1$，$\int k\lesssim R^{-2}$，末项 $F\ge0$。由 (5)
$$
 \boxed{\sup_\tau E_\tau\int_{\tau}^{0}1_{t<\sigma}e^{2\kappa t}
       \sum_j \|T_j(t)\|_1^2 dt\le C_w\log(eR).}                \tag{6}
$$
因此即使每一个创新方向 $j$ 单独选取可预测压缩 $M_{j,t}$，$a_j=\operatorname{tr}(M_{j,t}T_j)$ 的停止加权随机积分仍有 $\mathrm{BMO}$ 范数 $O_w(\sqrt{\log(eR)})$。该结论也涵盖 $M=P_H M_e P_H$ 的真实锐切投影缺口。它不声称上游辅助最优化损失中单独的缺口绝对值已被控制。

## 5. 同一臂的两部标记

令 $U,W_{\rm film}$ 为两个有界标记，模至多 1，可含未来帧，$E|U|^2\le C p_B^2$，$E|W_{\rm film}|^2\le C J_B^2$。记 $w_0=UW_{\rm film}$，$q=E|w_0|$。$Q_t=E[w_0\mid\mathcal F_t]$ 为全历史鞅，$\bar Q_t=\pi_t Q_t=E[w_0\mid\mathcal L_t]$。定义 $d\bar Q=G_Q\cdot dI/\sqrt2$。因此 $G_Q$ 已含 $Q_t$ 与低噪声的直接共变。真实相机噪声可先对乘积联合积分，所有 $q$ 和范数上端仍由 Jensen 与 Cauchy 成立。

设 $B^2=C_w\log(eR)$ 为 (6) 的上界。甚至可选低历史可预测向量 $v_t$，满足 $|v_t|^2\le\sum_j\|T_j\|_1^2$，取
$N=\int_{-T}^0 1_{t<\sigma} e^{\kappa t}v_t\cdot dI_t$。
从任一停止时刻开始，后续增量首次触及 $2B$ 的条件概率至多 $1/4$，由平方鞅与 (6) 得到。迭代触及时刻，
$P(|N|\ge2jB)\le4^{-j}$，故 $E|w_0 N|\le C B q\log(e/q)$，直接对 $\min(q,P(|N|>s))$ 积分即可。括号恒等式给
$$
 E\int 1_{t<\sigma}e^{\kappa t}v_t\cdot G_Q\,dt=\sqrt2 E[w_0 N].
$$
取 $v_t=(\sum_j\|T_j\|_1^2)^{1/2}G_Q/|G_Q|$，零分母取零。实际还得到更强的
$$
 E\int_{-T}^0 e^{\kappa t}
    (\sum_j\|T_j\|_1^2)^{1/2}|G_Q|dt
 \le C_w q\sqrt{\log(eR)}\log(e/q)+C_w e^{-cR^2}.             \tag{7}
$$
去停时采用 $E\int |G_Q|^2\le2E|w_0|^2$ 及
$\sum_j\|T_j\|_1^2\le(\pi|\xi|^4)\pi|b_L|^2$，后式由核范数的三角不等式得出。固定阶矩下 $\phi$ 的真实径向矩为 $R$ 的多项式量级，有限 Fourier Bernstein 使 $b_L$ 的任意固定阶矩也只增多项式。于是 (7) 被去掉的部分由 Cauchy、Hölder 和第 2 节的例外概率控制。$q=0$ 按连续极限理解。由 $q\le C p_B J_B$ 及 $x\log(e/x)$ 在 $[0,1]$ 递增得 (1)。

## 6. 边界与复算

(1) 作用于**中心**二次增益。完整 $H^T M H$ 的另一项 $2m^T M G$ 仍含真实平均方向。全电影在不同低历史之间的协方差、宽高域、相机 A 在原 $.004$ 的有号中心、真实临界质量窗和 Gate D 均未由本结论推出。不能把 (6) 当作全协方差 $C$ 的逐方向 $R^{-2}$ 上界。

运行同目录的 check.py 复核壳格点计数、对称矩阵对偶、条件三阶创新系数、投影前非线性分拆与倾斜后交叉项的代数。测试使用小维确定性例子，尺度界的证明为上文不等式。
