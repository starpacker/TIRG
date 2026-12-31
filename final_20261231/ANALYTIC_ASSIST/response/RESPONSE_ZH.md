# TIRG｜真实自适应切向场、线性响应与局域化

**给主线 D-1 的结论。** 在原 M1 零外场真实连续稳态上，任意随场变化的方向都满足一个耗散下界。它控制空间绝对平均的平方。零裸质量时，单个规范实 Fourier 坐标对同方向无穷小加性力的静态响应绝对值小于 40，零模小于 20，一致于体积。若负质量趋零而涨落易感度发散，其真实梯度必须在空间上越来越集中。两种易感度在非平衡中不能互换。

纯解析，无新增积分或确认集访问。常数由 check_response.py 有理复核。沿用 [R104](https://github.com/starpacker/TIRG/blob/a280933ef46a001ec4fc349270993e3f7dcccd5b/final_20261231/ROUND_104_TRUE_RANDOM_KILLING/REPORT_ZH.md) 的转移回执和 [R106](https://github.com/starpacker/TIRG/blob/299830ae836ed6f5930f40aa8b8029b21427f1be/final_20261231/ROUND_106_DIMENSION_FREE_FROZEN_PROFILE_KILLING/REPORT_ZH.md) 的二次型。

## 1. 原 M1 耗散

空间平均归一化，$R\ge60$，$V=R^3$，$D=1/V$，$K=-\Delta$，$P$ 为物理半径 1 尖球投影，实模数 $4\le N/V\le4.4$。记 $\beta=-\tau\in[0,.234]$，$a=.18\sqrt{3}$，

$$ b=-9KX-\tau X-PX^3/18+aP|\nabla X|^2,\qquad L=b\cdot\partial+D\Delta_X. $$

$\partial$ 表示场变量微分，$\nabla$ 表示空间微分。取 $s=.065$，$G=I-sK\ge gI$，$g=.935$，$c=(1-4s)/6=37/300$。对任意复值保留空间向量场 $u(X)$ 定义

$$
 M(u)=E_\mu\langle u,Gu\rangle,\quad A=E_\mu\|Xu\|_2^2,\quad B=D E_\mu\|\partial u\|_{\rm HS}^2,\qquad Q=cA+gB.
$$

$\mu$ 为原真实稳态，范数下标表示空间范数。先对光滑有界函数计算，再用截断和闭包。真实梯度生成元 $\mathcal A=L+(Db)^T$ 中 $Db$ 表示漂移的 Jacobian。由 $G$ 对称、稳态分部积分及 R106 配方，

$$
 -\Re E_\mu\langle u,G\mathcal A u\rangle+\beta M(u)
 \ge Q(u)+(9-6a^2/s)E_\mu\langle u,GKu\rangle\ge Q(u). \tag{1}
$$

空间项系数 $9-.5832/.065>0$。配方用到
$\Re\langle Ku,X^2 u\rangle=\|\nabla(Xu)\|^2-\|u\nabla X\|^2$
及乘积带宽至多 2。主动项以 $s\|u\nabla X\|^2/6$ 支付。复数分别处理实虚部。$L$ 部分只需稳态生成元的平方恒等式。

## 2. 条件转移直接控制自适应方向

固定任意初态 $x$，$T=.925$，$Y=X_T$。令 $\phi_y=N^{-1}\sum_j e_j(y)e_j$，则 $\phi_y(y)=1$，$\|\phi_y\|^2=1/N$。使用 R104 第 1–5 节对同一初态的三项回执

$$
 E_x\|Y\|^2\le17,\quad
 \int E_x Z_y^2\,dy\le3.0125,\quad
 {\rm Var}_x f(Y)\le3.1 D E_x\|\partial f(Y)\|^2 .
$$

其中 $E_x\partial_{\phi_y}F(Y)=E_x[F(Y) Z_y]$，$Z_y$ 是终端平移鞅。将它用于 $F(Y)=Y(y)|u(Y,y)|$，先用 $\sqrt{|u|^2+\epsilon^2}$ 正则化。对位置积分并用 Cauchy，

$$
 E_x\|u(Y)\|_1
 \le\sqrt{3.0125\,A_x}+\sqrt{(17/4)\,B_x}. \tag{2}
$$

$A_x,B_x$ 把定义中的稳态平均换成条件终态平均。第一项由 $Z_y Y(y)|u|$ 得到。第二项是**随机方向的导数代价**，由
$\int|\partial_{\phi_y}|u(Y,y)||^2dy\le\|\partial u(Y)\|_{\rm HS}^2/N$
及 $1/N\le D/4$ 得到。忽略这一项会错误地把自适应方向视为已知方向。

再对 $f(Y)=\int|u(Y,y)|dy$ 用转移 Poincaré，其场梯度范数不超过 $\|\partial u\|_{\rm HS}$。因此

$$
 E_x\|u(Y)\|_1^2\le
 (\sqrt{3.0125\,A_x}+\sqrt{4.25\,B_x})^2+3.1 B_x
 \le 29.55(cA_x+gB_x).
$$

最后一步为二阶矩阵半正定检验。取初态的真稳态平均得

$$
 \boxed{\quad E_\mu\|u(X)\|_1^2\le29.55\, Q(u).\quad} \tag{3}
$$

允许全部模式、自适应方向及高低频干涉。由带限点值界 $M(u)\le N E\|u\|_1^2$。因此 (1) 至少给出有限盒衰减修正 $1/(29.55N)$，不能把这个全范数修正说成体积一致。

## 3. 真实稳态的平均响应常数

令 $S=\partial\log\rho$ 是真实稳态密度的 score。R104 的转移鞅对每个固定有限盒给有限 Fisher 信息，条件平均回到稳态并对终态条件化即可。稳态概率流无散，故

$$
 D E\|S\|^2=E\langle b,S\rangle=-E\operatorname{div} b
 =N(9\bar k+\tau+E\|X\|^2/6).
$$

确实，可在无散恒等式中用有界截断的 $\log\rho$ 再乘空间截断，先令场坐标截断半径趋于无穷，再去掉对数截断。漂移二矩、score 二矩均有限，足以消除边界项。主动项的散度由 $\sum_j e_j\nabla e_j=0$ 消去。R104 径向不等式在稳态给 $E\|X\|^2\le11.5$，且 $\bar k={\rm tr}K/N\le.701$。故
$\int E|\langle S,\phi_y\rangle|^2dy=E\|S\|^2/N^2\le(9\cdot.701+11.5/6)/4$。

直接重复 (2) 的稳态分部积分，把 $Z_y$ 换为 $-\langle S,\phi_y\rangle$。这次只需平均值，因此

$$
 \boxed{\quad(E_\mu\|u\|_1)^2\le
 \left[\frac{9\cdot.701+11.5/6}{4c}+\frac{11.5}{4g}\right]Q(u)<19.75\,Q(u)\quad} \tag{4}
$$

末项严格不等适用于 $Q>0$。这一步没有用条件稳态的 Gibbs 形式。

## 4. 原动力学线性响应的全部频率

令 $e$ 为归一实 Fourier 向量，$P_t$ 为原半群，$f_e(X)=\langle e,X\rangle$，$u_t=\partial P_t f_e$。由真实生成元的梯度交换 $\partial_t u_t=\mathcal A u_t$，$u_0=e$。由 (1)、(3)，

$$
 M(u_t)^{1/2}\le e^{(\beta-1/(29.55N))t}\sqrt{M(e)}.
$$

固定有限盒时系数光滑，径向耗散及共同度量先给一阶导数的有限时界。更高阶导数可由变分方程逐阶积分，非线性仅产生多项式场因子，有限时间下由径向矩支付。因而可先做有限时间能量估计再取极限。

对 $\Re z\ge\beta$，令 $w_T=\int_0^T e^{-zt}u_t\,dt$，其 $L^2(\mu)$ 极限 $w$ 存在。有限时等式为
$(z-\mathcal A)w_T=e-e^{-zT}u_T$。与 $G w_T$ 配对取实部，用 (1) 得

$$
 Q(w_T)\le \|Ge\|_\infty E\|w_T\|_1
     +e^{-T/(29.55N)}\sqrt{M(e)M(w_T)}.
$$

对固定盒取极限，余项消失。结合 (4)，对任意有界的外力方向 $d$（保留空间）得

$$
 \left|\int_0^\infty e^{-zt}E_\mu\langle d,\partial P_t f_e\rangle dt\right|
 \le 19.75\|d\|_\infty\|Ge\|_\infty. \tag{5}
$$

这里的响应是从原稳态出发在漂移上叠加无穷小外力的一阶因果响应。有限时 Duhamel 公式或对初态变分流的时间积分给核 $E_\mu\langle d,\partial P_t f_e\rangle$。只对零力点取导，不把外场路径当成原始零场数据。

当 $\tau=0$，可取 $z=i\omega$，含 $\omega=0$。对 $d=e$，非零实 Fourier 坐标因 $\|e\|_\infty=\sqrt2$，全频响模长至多 39.5，零模至多 19.75。静态值按先取无穷小导数、再取时间极限定义。这里没有主张稳态极限和外力微分在无限体积可交换。$\tau<0$ 时本证明在 $\Re z\ge\beta$ 才有效，不能据此得出直流结论。

## 5. 涨落发散迫使真实切向局域化

记 $\chi_e=V\,{\rm Var}_\mu f_e$。固定有限盒的非退化扩散由径向耗散、不可约及光滑正转移密度遍历。由平稳平方恒等式

$$
 \int_0^\infty E\|u_t\|_2^2 dt=\chi_e/2.
$$

只需 $P_t f_e\to E f_e$ 在稳态 $L^2$ 中成立，可先对有界截断用有限维遍历，再用半群收缩去截断。积分 (1) 和 (3)，用 $M(e)\le1$ 得

$$
 \boxed{\quad
 \frac{\int_0^\infty E\|u_t\|_1^2dt}{\int_0^\infty E\|u_t\|_2^2dt}
 \le 29.55(\chi_e^{-1}+\beta).\quad} \tag{6}
$$

这个比值是空间参与度 $\|u_t\|_1^2/\|u_t\|_2^2$ 以真实切向能量加权所得的平均，不要求各分量同号。若 $\chi_e\to\infty$ 且 $\beta\to0$，比值必趋零。更具体地，取 $r=29.55(\chi_e^{-1}+\beta)<1$。对每个场和时刻选 $B=\{y:|u_t(y)|>r^{-1/4}\|u_t\|_2\}$，有 $|B|\le\sqrt r$。其补集上的平方积分至多 $r^{-1/4}\|u_t\|_2\|u_t\|_1$，再由 (6) 和 Cauchy，补集占全部时空平均能量的比例至多 $r^{1/4}$。集合允许随状态和时刻变化。

反过来，若该参与度有确定下界 $\delta>29.55\,\beta$，则 $\chi_e\le29.55/(\delta-29.55\,\beta)$。这个命题可用来核对任何假定空间延展的近似。对 $\tau=-.15625,-.234$，右侧所需参与度超过 1，故不能用于深负质量。即使在零质量下，(5) 也不能通过平衡涨落耗散公式替代 (6) 中的涨落。没有证明关联长度有界，也没有判定 Gate D。
