# 真实谱形状给出的预测误差、响应符号和隐电流判据

**同样的实际弛豫时间，谱形状也会改变主动响应抵消的代价。** 在由真实谱确定的指数半值时间 $T_E$ 上，若主动响应降至 $o(\chi)$ 且隐电流没有正的首阶贡献，原时钟门槛 $4.16$ 或 $8.36$ 还须乘一个至少为 1 的因子。它是标准 Cauchy 频谱相对真实归一化频谱的指数相对熵。只要极限弛豫曲线与单指数不同，这个改进就严格为正。

另有一个无需上述响应假设的结论。若缩放后真实频谱有开缺口，或者与 Cauchy 频谱的反向相对熵趋于无穷，则在这条时间尺度上，任意固定有限能量滤波得到的归一化真实响应梯度消失。谱族紧时，给定**完整初始状态**的未来预测误差也趋于零，即使仅凭零模的自相关已经明显衰减。第 4 节给出真实 $J_\psi$ 和非零模式项在这种条件下各自的首阶值。

## 1　真实脉冲梯度是标量功率谱的向量平方根

沿用[全频证明](DYNAMIC_ZH.md)与[预测证明](FORECAST_ZH.md)的原 M1、真稳态与 $D=1/V$。取 $f=q-Eq,\ s^2=E f^2,\ \chi=Vs^2,\ u_t=\partial_X P_t f$。本节的观测也可换成任一实单位 Fourier 波。令 $\rho(t)$ 为归一化自协方差，$S_f(\omega)=\int e^{-i\omega t}s^2\rho(t)\,dt$。任取时间尺度 $T>0$，定义概率谱与半轴向量
$$
 \mu_T(dy)=\frac{S_f(y/T)}{2\pi T s^2}\,dy,\qquad
 w(t)=\sqrt{2T/\chi}\,u_{Tt},\quad
 W(z)=\int_0^\infty e^{-zt}w(t)\,dt,\quad \Re z\ge0 .
$$
$\mu_T$ 的特征函数就是 $\rho(Tt)$。w 取值于保留向量场的稳态二范数空间，随盒长改变。由[稳态平方等式](TIME_POLY_ZH.md)式 (3)–(4)，
$$
 \int_0^\infty\|w(t)\|^2dt=1,\qquad
 \mu_T(dy)=\|W(iy)\|^2\,dy/(2\pi).
$$
固定盒 $u_t$ 的二范数在无穷远指数衰减，因而 W 在开右半平面有界解析，虚轴连续。不假定该界与体积一致。

对 $x>0,\ b\in\mathbb R$ 令
$$
 \pi_{x,b}(dy)=\frac{x\,dy}{\pi(x^2+(y-b)^2)},\qquad
 I_{x,b}={\rm KL}(\pi_{x,b}\Vert\mu_T).
$$
则有
$$
 \boxed{\quad 2x\|W(x+ib)\|^2\le \exp(-I_{x,b}).\quad}          \tag{1}
$$
注意相对熵的方向。它只使用真实两时刻谱，没有将原动力学换成可逆过程。

证明取单位向量 e，使 $|\langle e,W(x+ib)\rangle|=\|W(x+ib)\|$。对标量解析函数 $\langle e,W(z)\rangle$ 作圆盘变换 $z=x(1+\zeta)/(1-\zeta)+ib$，在半径趋于 1 的圆上应用 $\log(\varepsilon+|\langle e,W\rangle|^2)$ 的次调和均值不等式。这可由其 Laplace 算子非负直接验证。固定盒先取圆边极限，有界收敛只需略去映到无穷远的一点；再以 $\varepsilon\downarrow0$ 得
$$
 \log\|W(x+ib)\|^2
 \le \int \log\|W(iy)\|^2\,\pi_{x,b}(dy).
$$
右边等于 $-I_{x,b}-\log(2x)$。确实，$\int \log(2\pi\,d\pi_{x,b}/dy)\,d\pi_{x,b}=-\log(2x)$，以 $(y-b)/x=\tan\phi$ 和 $\int_0^{\pi/2}\log\cos\phi\,d\phi=-(\pi/2)\log2$ 即得。最后一个积分将正弦与余弦两式相加后作倍角代换即可。若向量为零，(1) 自动成立。

## 2　任意指数窗，含可单独量出的谱形状修正

取 $\lambda=x/T$，下文记 $\pi_x=\pi_{x,0}$。按 [FORECAST_ZH](FORECAST_ZH.md) 定义
$$
 \psi_\lambda=(\lambda-L)^{-1} f,\quad
 v_\lambda=\partial\psi_\lambda,\quad N_\lambda^2=E\|v_\lambda\|^2,\quad
 Y_\lambda=\lambda\int_0^\infty e^{-\lambda t} f(X_t)dt,\quad
 e_\lambda=\frac{E{\rm Var}(Y_\lambda\mid X_0)}{s^2}
           =\frac{\lambda N_\lambda^2}{\chi}.
$$
记 $d_\lambda=\int y^2/(x^2+y^2)\,\mu_T(dy)\in(0,1)$。由 (1)，
$$
 \boxed{\quad 4 e_\lambda\le \exp[-{\rm KL}(\pi_x\Vert\mu_T)].\quad} \tag{2}
$$
这个上界总不大于只用当前零模线性预测的 $4d_\lambda(1-d_\lambda)$。为看清两者差异，设 $d=d_\lambda,\ c=xd/(1-d)$，
$$
 \nu(dy)=\frac{d\pi_x}{d\pi_c}(y)\,\mu_T(dy).
$$
这是概率测度，因为其质量为 $(x/c)d+(c/x)(1-d)=1$。径向代换或上节同一积分给
$$
 {\rm KL}(\pi_x\Vert\pi_c)=\log\frac{(x+c)^2}{4xc}
       =-\log[4d(1-d)] .
$$
例如对 $\int\log(c^2+y^2)\,\pi_x(dy)$ 求 c 导数，部分分式给 $2/(x+c)$，再用 $c=x$ 时的值确定常数。由相对熵的对数直接拆分，
$$
 e_\lambda\le d(1-d)\exp[-{\rm KL}(\pi_x\Vert\nu)] .            \tag{3}
$$
因而只有当 $\mu_T=\pi_c$ 时上包本身才等于 $d(1-d)$。这里不声称真实的完整状态预测误差一定达到任何一个上界。

## 3　指数半值时钟的谱判据

取 [FORECAST_ZH](FORECAST_ZH.md) 唯一的 $T_E>0$，即 $\lambda_*=1/T_E$ 满足 $d_{\lambda_*}=1/2$。设
$$
 \mathcal I_E={\rm KL}(\pi_1\Vert\mu_{T_E}),\qquad
 J_\lambda(q)=E[j_0\psi_\lambda\mid q],\quad
 F_\lambda=E\int v_\lambda,\qquad
 A_\lambda=E\int |\nabla X|^2 v_\lambda .
$$
使用[全窗加强版](../joint_flow/CENTERED_ZH.md)的系数，取 $\mathfrak B=4.16$（全部质量）或 $8.36$（$\beta\le.15625$）。沿 $\chi\to\infty$ 的序列，令 $A_{\lambda_*}=o(\chi)$。有
$$
 \boxed{\quad
 \left(\frac12-E J_{\lambda_*}/s^2\right)^2
 \le\frac{T_E}{4\mathfrak B\,\chi}e^{-\mathcal I_E}
       +o(1)\left|\frac12-E J_{\lambda_*}/s^2\right| .
 \quad}                                                       \tag{4}
$$
事实上 $F_{\lambda_*}/\chi=1/2-EJ_{\lambda_*}/s^2$，而[预测证明](FORECAST_ZH.md)式 (6) 给 $c_0 F_{\lambda_*}^2\le\omega N_{\lambda_*}^2+ |F_{\lambda_*}|(|A_{\lambda_*}|+|h|)$，其中 $c_0\ge.0105,\ c_0/\omega>\mathfrak B$。代入 (2) 即得。保留线性误差后，(4) 无须 $T_E/\chi$ 有界。

若另有 $\limsup E J_{\lambda_*}/s^2\le0$，则
$$
 \liminf \frac{T_E}{\chi}e^{-\mathcal I_E}\ \ge\ \mathfrak B . \tag{5}
$$
这对普通零模成立。对[同波长波](MODULATION_ZH.md)的 $\delta\to0$ 序列也成立，因 $c_0/(\omega+C_1\delta^2)$ 的下极限相同。若无需估计整个相对熵，只用某一时刻也可检验。对任意 $t\ge0$，对有界测试 $\cos(ty)$ 用 Pinsker 不等式得
$$
 \mathcal I_E\ge \tfrac12|\rho(T_E t)-e^{-t}|^2 .              \tag{6}
$$
因此若某处差的绝对值下极限至少为 $1/3$，(5) 迫使 $\liminf T_E/\chi>4.39$ 或 $>8.82$。若 $\mu_{T_E}$ 弱收敛，则用相对熵下半连续性直接代入极限谱，任何非标准 Cauchy 极限都有严格形状代价。若只知有限频带质量，可对任意分区直接用离散相对熵下界。式 (5) 为必要条件，没有假设模型具有指数形弛豫。

## 4　无响应假设的分支，有限能量滤波下真实电流追踪全部标量通量

任取时间尺度 T 的序列，假设
$$
 {\rm KL}(\pi_1\Vert\mu_T)\longrightarrow\infty .                 \tag{7}
$$
例如，存在固定 Borel 集 B 满足 $\pi_1(B)>0$ 而 $\mu_T(B)\to0$，用二元相对熵即可。若极限谱存在且其相对 Lebesgue 的密度在一个正长度集合为零，标准 Cauchy 测度对该谱不绝对连续，亦由下半连续性得到 (7)。离散谱极限、紧支撑谱极限均包含在内。下半连续性可由 $\sup_\phi\{\int\phi\,d\pi_1-\log\int e^\phi\,d\mu_T\}$ 的相对熵变分式看出，取有界连续 $\phi$ 即足够，因为可先截断对数似然再在两测度的和下逼近。

**所有固定时间权。** 对任意固定 $g\in L^2(\mathbb R_+)$，
$$
 \left\|\int_0^\infty g(t)w(t)\,dt\right\|\longrightarrow0.       \tag{8}
$$
证明对固定 $x,b$ 有 $d\pi_{x,b}/d\pi_1$ 上下界均为严格正常数。当 $\log(d\pi_1/d\mu_T)$ 的正部积分趋于无穷时，其负部积分始终至多 1，因 $\log^+ t\le t$。故 $I_{x,b}\to\infty$，(1) 给复指数权结论。实数 x 的正衰减指数在半轴二范数中张成稠密子空间，因正交时 Laplace 变换恒零。再用 $\int\|w\|^2=1$ 即得 (8)，无须随盒长的状态空间相同。

若 $T/\chi=O(1)$，对 $g(t)=\mathbf1_{[0,a]}(t)$ 或 $e^{-xt}$，分别令 $\psi$ 为时长 $aT$ 的阶跃解或折扣率 $x/T$ 的解，$v=\partial\psi$。有
$$
 \frac{E\|v\|^2}{\chi^2}\to0,\qquad
 \boxed{\quad
 \left\|\frac{k_{\rm win}-J_\psi}{s^2}\right\|_{L^2(p)}\to0,\qquad
 \frac{\|v-E[v_0\mid q]e_0\|_{L^2(\mu)}}{\chi}\to0 .
 \quad}                                                       \tag{9}
$$
第一项来自 $v/\chi=\sqrt{T/(2\chi)}\int g w$。其余两项由[真实边缘通量](CROSSING_ZH.md)及正交投影给出。$k_{\rm win}$ 为该时滞的 $k_{aT}$ 或其指数混合，$J_\psi=E[j_0\psi\mid q]$。故 $R_F/\chi$ 及 $R_a/\chi$ 在这些时间窗均趋零，使用 $E\|P|\nabla X|^2\|^2\le C$ 即可。隐电流在均方中追踪整条通量，跨模梯度代价为次阶。**当 $T=T_E$ 时有 $E J_{\lambda_*}/s^2\to1/2$**，该结论无需预设任何一条真实响应消失。若 $T_E/\chi$ 不有界，仅有 $T_E e^{-\mathcal I_E}/\chi\to0$，直接由 (2) 仍得同一指数窗的 (9)，不应自动扩大到所有 g。

**紧谱时的完整状态记忆。** 若再有 $\mu_T$ 在频率实轴紧，则对任意固定 $a>0$，
$$
 \int_0^a\|w(t)\|^2dt\to0,\qquad
 \frac{E{\rm Var}(f(X_{aT})\mid X_0)}{s^2}\longrightarrow0 .    \tag{10}
$$
确实，对 w 作时间零延拓，由 Plancherel
$$
 \int_\mathbb R\|w(t+h)-w(t)\|^2dt
 =\int |e^{iyh}-1|^2\mu_T(dy)\to0
$$
当 $h\to0$ 时对全序列一致成立。将 $[0,a]$ 等分成有限个小格。在每格以 w 的时间均值近似，其总平方误差由 Jensen 及上式的一致平移模控制。固定格数时各格均值的范数由 (8) 趋零。先取盒长极限再令网格变细，得 (10) 第一式。稳态平方恒等式说明两式完全相等。于是任意固定倍数时间内完整状态几乎保留全部预测力；该结论不要求自相关趋于 1。若另有同尺度的真实完整状态预测误差正下界，(7) 和谱紧性不能同时成立。

这些结论只用完整真过程的谱和梯度。没有证明原临界候选的谱一定满足 (7)，也没有把有限窗结论当作零频静态结论。配套 [check_spectral.py](check_spectral.py) 核验谱形状修正的归一化及数值阈值。没有新增物理积分或访问确认集。
