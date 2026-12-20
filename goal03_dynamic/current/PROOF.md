# 真实生成元的稳态流与二形式传播

在原三维连续主动稳态下，整部五帧读出的**传播损失**等于一个真实漂移旋度积分。可单独保证辅助回溯时间 $u\ge8$ 的收费小于 $2.84\cdot10^{-9}$，采用 $E O_\Sigma/h^2$ 的单位。这剔除了无限历史尾的数值困难，$0\le u<8$ 的联合积分仍需判号。辅助时间不是新增曝光，也没有构造替代动力学。

## 1　稳态积分恒等式

$L=\Delta+B\cdot\nabla$，$B=-QX-\Pi X^3/6+.02\Pi|\nabla_{\mathrm{space}}X|^2$，$\nabla B$ 表示漂移的实坐标 Jacobian。$J_t$ 是随原扩散同步的初值导数，$J_0=I$，$\dot J_t=(\nabla B)(X_t)J_t$。令 $\mathcal P_t^{(k)}\omega(x)=E_x[(\Lambda^kJ_t)^*\omega(X_t)]$ 为 k 形式的平均拉回，$d$ 为场空间外导数。它们满足 $d\mathcal P_t^{(k)}=\mathcal P_t^{(k+1)}d$。内积用实正交坐标求和，二形式按 $i<j$，复系数作双线性延拓。

令 $A_1\alpha=\operatorname{div}\alpha+B\cdot\alpha$。由分部 $\mu A_1\alpha=\mu(v\cdot\alpha)$，$v=B-\nabla\log\mu$。利用 $\mathcal L^{(1)}=L+(\nabla B)^\top$，直接展开得

$$
 A_1\mathcal L^{(1)}\alpha-L A_1\alpha
 =\sum_{ij}(\partial_i B_j)(\partial_j\alpha_i-\partial_i\alpha_j)
 =-\langle dB,d\alpha\rangle.
$$

于是对任意有限 T，

$$
 \mu A_1\alpha=\int_0^T\mu\langle dB,\mathcal P_u^{(2)} d\alpha\rangle\,du+
 \mu A_1\mathcal P_T^{(1)}\alpha .\tag{1}
$$

下节的 $\|J_T\|_2$ 指数衰减，以及[原稳态](../../goal03r7/THEORY.md)的 $\|v\|_2<\infty$ 足以在 $\alpha$ 有界时令最后一项消失。一般先对场变量光滑截断 $\alpha$，再用 $\alpha\in L^2(\mu)$、$d\alpha\in L^4(\mu)$、$\alpha\in L^4(\mu)$ 与第 3 节一致可积上端去截断。所有使用的有限时距乘积及导数满足这些条件。具体地，漂移各正阶导数至多 $C(1+\|X\|^2)$，有限阶流导数由变分方程迭代上包为 $C_j\exp(C_j\int_0^T(1+\|X_s\|^2)ds)$。径向递推给任意指数径向矩，时间 Jensen 给上述上包的任意有限矩。紧初值集同样可用 $L e^{a\|X\|^2}\le C_a e^{a\|X\|^2}$ 局部化。故可先局部用 Itô 恒等式及流导数，再由这些矩去截断。积分中的 $dB$ 已完全去掉势项，零驱动时严格为零。

对三组清洁读出 $f_0,f_1,f_2$，取

$$
 \alpha(s,t)=\int_0^s(P_r f_0)dP_{s-r}(f_1P_t f_2)\,dr+
 \int_0^t P_r(f_1P_s f_0)dP_{t-r}f_2\,dr .
$$

对 $\mu[(P_r f)(P_{s-r}g)]$ 关于 r 求导，得到 $-2\mu[(P_r f)v\cdot dP_{s-r}g]$。插入中间项 $\mu[(P_s f_0)f_1 P_t f_2]$，故三时词正放减倒放恰为 $2\mu A_1\alpha(s,t)$。符号校准可取旋转 OU，$B=(-q x_1-\omega x_2,\omega x_1-q x_2)$，$f=x_1,g=x_2$。此时 $dB_{12}=2\omega$，式 (1) 给 $2\int_0^s\int_0^\infty 2\omega e^{-2qu-qs}\cos(\omega(s-2r))\,du\,dr=2e^{-qs}\sin(\omega s)/q$，与直接协方差一致。

按[固定读出](../../TIRG_Goal_03_Sigma.md)先将 a 与 d 腿的两段增量楔积展开，$d$ 作为腿号时指 $-b$。每个乘积按早、中、晚分组，空组为 1，按 $1:4:1$ 放置另一条 d 腿，记相应 $\alpha(s,t)$ 加权和再作 $s,t$ 交换半和为 $\Psi(s,t)$。此时正放减倒放已是两倍目标。沿任一段零时，增量乘积在同一时组合并后抵消，故 $\Psi(s,0)=\Psi(0,t)=0$。对每个三时词的混导为

$$
 \alpha_{st}(0,0)=f_0d(f_1 Lf_2)+f_1(Lf_0)df_2.
$$

置 $\alpha_*=\Psi_{st}(0,0)$，$\alpha_h=\sum_{uv}c_{uv}\Psi(uh,vh)/(uvh^2)$，$(uv,c_{uv})=(11,6),(12,-8),(13,2),(22,1)$。原传播损失满足

$$
 K(0,0)-E_\mu O_\Sigma/h^2
 =\operatorname{Re}\int_0^\infty
 \mu\langle dB,\mathcal P_u^{(2)}d(\alpha_*-\alpha_h)\rangle\,du .\tag{2}
$$

(2) 不含准备、首次插入或分开的切点价格。对每个 u，二次以下的曝光误差由同一 Peano 恒等式消去。没用真实半群的无穷幂级数，也没把曲率的数值下端换作中心值。

## 2　真实切向和二形式的一致衰减

写 $R=\|X\|^2$，$A=\|\nabla_{\mathrm{space}}X\|^2$。对 $k=1,2$ 个实正交单位切向 $Y_l$，令 $G=\sum_l\|\nabla_{\mathrm{space}}Y_l\|^2$，$H_{ij}=\sum_l Y_{l,i}Y_{l,j}$ 取傅里叶系数。正交性给 $\sum_{ij}9(|i|^2+|j|^2)|H_{ij}|^2=2G$。在半径三的整数球内用加权 Cauchy，

$$
 \|\Pi\nabla_{\mathrm{space}}\sum_lY_l^2\|^2\le C_*G,\qquad
 C_*=\max_{0<|n|\le3}\sum_{i+j=n}
 \frac{2|n|^2}{|i|^2+|j|^2}=\frac{35512}{455}.
$$

上下标 i、j 均限球内。原漂移对切空间的迹至多
$-k-G+g\sqrt{A C_* G}$。三次项在此为非正。$G\ge9(k-1)$，因为只有一条常数模。取 $\eta_1=1,\eta_2=1/2$，
$b_k=k+9(k-1)(1-\eta_k),\ z_k=g^2 C_*/(4\eta_k)$。
对任意初始 k 维平行体积的对数求导后取最大，得到

$$
 \|\Lambda^kJ_u\|_{\rm op}\le
 \exp\big(-b_k u+z_k\int_0^u A_s ds\big).
$$

由 $\langle X,g\Pi|\nabla_{\mathrm{space}}X|^2\rangle\le.09\sqrt{A\int X^4}$ 有
$L R\le246-2R-1.9757 A$。取 $\lambda=p z_k/1.9757\le.5$，则
$(L+pz_k A)e^{\lambda R}\le246\lambda e^{\lambda R}$。正局部超鞅给

$$
 \|\|\Lambda^kJ_u\|_{\rm op}\|_{p,\mu}
 \le M_{k,p} e^{-\gamma_k u},\qquad
 M_{k,p}=(\mu e^{\lambda R})^{1/p},\quad
 \gamma_k=b_k-246 z_k/1.9757.
$$

$M$ 用[径向矩](../../goal03r16/spacing.md)，$m_0=1,m_1=28$ 取自 $E R^2\le123/.16$，$m_j=(123+2(j-2))m_{j-2}/.16$。64 项以后的偶、奇尾各用相邻同奇偶比上端 $\lambda^2(123+128)/(.16\cdot65\cdot66)<1$。得到 $\gamma_1>.02819$，$\gamma_2>4.55639$，$M_{2,2}<1.24682$。该收缩针对从真稳态出发的流导数矩。

## 3　可直接复算的收费

按复傅里叶坐标对偶，$dB_{ij}=18g(|i|^2-|j|^2)X_{-i-j}$。故 $\|dB\|^2\le(34992/625)R$，系数由最大列平方和除二得到。Hölder 给

$$
 \left|\int_T^\infty\mu\langle dB,\mathcal P_u^{(2)}d\alpha\rangle du\right|
 \le \|dB\|_4\,M_{2,2}\,\|d\alpha\|_4 e^{-\gamma_2 T}/\gamma_2 .
$$

仅为收费，$\alpha_h$ 中两时词可平移到首个非空槽。空早组时第一积分是恰当微分，空晚组时第二积分为零，中间为空时两段可按半群律合并。故外导数不变。令 $F_{n,p}=(m_{np/2}/2^{np/2})^{1/p}$，$D_{n,p}=nF_{n-1,p}$，$D_{0,p}=0$。各非零腿满足 $|X_i|\le\sqrt{R/2},\,\|dX_i\|=1$，所以这些分别上包 n 次乘积与其梯度的 p 范。用
$\|dP_s f\|_p\le M_{1,2p}\|df\|_{2p}$。槽数为 $(a,c,b)$ 的三时词，第一积分外导数的四范至多

$$
 s M_{1,16}^2 D_{a,16}
 (D_{c,32}F_{b,32}+F_{c,32} M_{1,64}D_{b,64}).
$$

第二积分交换两端并换成 t。两时词用 $s M_{1,16}^2D_{a,16}D_{b,16}$，s 为总跨度。$\alpha_*$ 在原来三槽上直接算。无相反腿，$Lf$ 没有迹项。对 $B$ 的各 d 次漂移以 $b_d\|X\|^d$ 控制，$b_d=(82,81g\sqrt{123},123/6)$，由 $\|X\|_\infty\le\sqrt{123}\|X\|$ 与波数上端 9 得到。导数代价为 $d b_d\|X\|^{d-1}$。故每词混导的外导数四范至多
$\sum_d ab(c+2+2d)b_d m_{2(1+d)}^{1/4}$。

[计算](price.py)采用整数卷积、精确有理矩和 55 位区间，对 [60 词](../../goal03_sigma/check/reference.py)给出[逐项收费](price.json)。$T=8$ 时 (2) 的余尾小于 $2.84\cdot10^{-9}$，仅对有限值本身的余尾小于 $1.821\cdot10^{-9}$。尚缺 $[0,8]$ 的有符号主体积分。以上没有新增采样或时间步偏差，未给出有限帧距正号或 KL 正下端。复算使用仓库根目录下的 python -B -X utf8 goal03_dynamic/current/price.py。
