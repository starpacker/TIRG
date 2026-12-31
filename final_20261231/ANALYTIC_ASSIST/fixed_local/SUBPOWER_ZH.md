# 全质量窗的真实全向量半群，单位时间的正修正达到次幂量级

原 M1 尖球、零外场、$K=-\Delta$、$a=.18\sqrt3$，$\beta=-\tau\in[0,.234]$，$R\ge60$，$V=R^3$，$D=1/V$。空间为物理边长 $2\pi R$ 的三维环面，积分均按空间平均归一，普通物理积分另标。设 $\ell=1+\log V$、$\omega=\sqrt{\ell\log\ell}$。$G=I-.065K$，$M(f)=E_\mu\langle f,Gf\rangle$，$S_t f(x)=E_x[(J_t^x)^T f(X_t)]$ 是真实向量半群，生成元为 $\mathcal A=L+(Db)^T$。

**定理。** 存在常数 $c,C>0$ 一致于 $R,\beta$，对任意保留空间值 $f\in L^2(\mu)$，
$$
 \boxed{\quad M(S_1 f)^{1/2}\le
 \exp\!\left(\beta-c e^{-C\sqrt{\ell\log\ell}}\right)M(f)^{1/2}.\quad} \tag{1}
$$
尤其每个 $\epsilon>0$ 都可把正修正下包为 $c_\epsilon R^{-\epsilon}$，适用于整个负质量窗，允许真向量随场旋转或空间集中。这里得到的是单位时间的演化下界，不能当作任意静态二次型的同强度下界。正修正仍趋零，不能推出固定 $\beta>0$ 时真实动力学的净收缩。对趋零负质量的已有 [长时同步界](../response/MIXING_ZH.md)，本结果的适用质量范围更广，但没有比较两者指数中的常数。

关键是用 $T=(I-K)^p$ 测试实际条件均值。$T$ 在原保留球的边界有高阶零，在空间中又是有限阶微分算子。因此将 $T$ 用在局部能量时，越过球面的 Fourier 误差可以压到任意固定负幂，而高阶空间微分的乘积仍由原势能支付。下面给出所需的乘积估计及每个投影误差。无新物理积分、模拟或确认集访问。

## 1. 带限乘积的导数可以转移

用 $\partial_r^\nu$ 表示物理位置的多重导数。设 $z,m$ 是任意两个保留三角多项式。对 $j=|\nu|\ge0$ 有
$$
 \|z\,\partial_r^\nu m\|_2
 \le C j!(C\ell)^j
 \left[\|zm\|_2+V^{-8}\|z\|_2\|m\|_2\right]. \tag{2}
$$
这不是对尖球投影的非二次乘子估计。两个函数可以同时有零点，也不需要下界。

固定位置 $r$ 和实单位向量 $e$，考虑单位复圆盘上的全纯函数 $F(w)=z(r+we)$、$H(w)=m(r+we)$。由带宽和 Fourier Cauchy，$|F|\le C\sqrt V\|z\|_2$，$|H|\le C\sqrt V\|m\|_2$。记 $B(r)=\sup_{|w|\le1}|F(w)H(w)|$，也允许对 $e$ 一起取上确界。由于 $zm$ 的带宽至多 2，
$$
 B(r)\le C\int V(1+d(r,u))^{-6}|z(u)m(u)|du,\qquad
 \|B\|_2\le C\|zm\|_2 .
$$
确实，在 Fourier 乘子 $\exp(iw k\cdot e)$ 外乘以在半径 2 内等于 1 的固定紧支撑光滑函数，得到对 $w,e$ 一致的 Schwartz 核，经周期化即得该式。

取 $\rho=1/\ell$，$\theta=(1-\rho)/(1+\rho)$。在 $|w|\le\rho$，单位盘 Poisson 核至少为 $\theta$。因此
$$
 \log |H(w)|\le \theta\fint_{|u|=1}\log|H(u)|
                 +(1-\theta)\log\big(C\sqrt V\|m\|_2\big).
$$
再用 Jensen 的 $\fint\log|F|\ge\log|F(0)|$，推出
$$
 |F(0)H(w)|\le B(r)^\theta\left(C V\|z\|_2\|m\|_2\right)^{1-\theta}
 \le C\left(B(r)+V^{-8}\|z\|_2\|m\|_2\right).
$$
末式先把 $B$ 增大为括号里的和，再用 $V^{9(1-\theta)}\le e^{18}$。若 $F(0)=0$ 或函数恒零则直接成立，其余孤立零点对数可积。取半径 $\rho$ 的 Cauchy 导数估计，再用实对称多线性型极化，单位方向到混合偏导的代价至多 $j^j/j!\le e^j$。对空间取二范数得 (2)。

## 2. 条件均值和原演化

固定完整初态 $x$，期望记 $E=E_x$。先对光滑有界终态测试 $f$，在 $1\le s\le2$ 令
$$
 U_s=S_{2-s} f(X_s),\quad m_s=EU_s,\quad z_s=EX_s,
 \quad e_s(r)=E[|X_s(r)U_s(r)|^2+D|\partial_X U_s(r)|^2+|\nabla U_s(r)|^2],
 \quad E_s=\int e_s .
$$
令 $N_s=E\|U_s\|_2^2$，$\mathcal D=\int_1^2 E_sds$，$\mathcal N=\int_1^2 N_sds$。由 [全切向条件控制](../response/FULL_TANGENT_ZH.md) 和 [真实时间窗](../fixed/TIME_WINDOW_ZH.md)，从任意起点正时间预热后有
$$
 \|z_s\|_2\le C,\qquad E X_s(r)^2\le z_s(r)^2+C,\qquad
 |z_s(r)m_s(r)|^2+E|U_s(r)-m_s(r)|^2\le C e_s(r). \tag{3}
$$
具体地，整段条件 Poincaré 给向量的点值方差，场的点值中心方差和四阶矩一致有界，再用 $z_s m_s=E(X_s U_s)-\operatorname{Cov}(X_s,U_s)$。所有结论在每个确定的 $x$ 下成立。

由 $dU_s=-(Db_s)^T U_s ds+\sqrt{2D}\,\partial_X U_s dW_s$ 和空间分部，对任意确定保留方向 $w$ 有
$$
 \begin{aligned}
 \langle m'_s,w\rangle
 &=\langle m_s,(9K-\beta)w\rangle+\tfrac16 E\int X_s U_s X_s w\\
 &\qquad+2a E\int \big[X_s\nabla U_s\cdot\nabla w+X_s U_s\Delta w\big].
 \end{aligned}\tag{4}
$$
下文先取实方向。记右边为 $\mathcal L_s(w)$，它也可对任意光滑 $w$ 计算，但恒等式 (4) 只用于保留方向。特别要保留右边的主动项。

取
$$
 p=\left\lceil\sqrt{\ell/\log\ell}\right\rceil,\quad
 T=(I-K)^p,\quad v_s=T m_s,\quad A=\exp(40\omega).
$$
以下先对充分大 $R$ 证明，故可取 $10A<\pi R$。记 $B_R$ 表示上界为 $C\exp(C\omega)$ 的正因子，不同出现处常数可变，固定有限次乘积仍属同类。$p\log(p\ell)\le C\omega$，故 (2) 在 $|\nu|\le4p+6$ 时的系数均为 $B_R$。由 (2)–(3) 和带限算子的范数，
$$
 \begin{aligned}
 \|m_s-v_s\|_2^2&\le p E_s,\qquad \|\nabla v_s\|_2^2\le E_s,\\
 \|z_s v_s\|_2^2&\le B_R(E_s+V^{-16} N_s).
 \end{aligned}\tag{5}
$$
首式用 $[1-(1-k)^p]^2\le p k$，$0\le k\le1$。末式展开 $T$，系数绝对和至多 $4^p$。这里是把条件均值与其空间导数作乘积控制，没有假定 $U_s$ 与 $X_s$ 独立。

## 3. 截止在原球面时，局部能量的时间变化

对 $a_0=A$ 或 $4A$，取物理位置 $y$ 附近的光滑截断 $\chi_y(r)=\chi((r-y)/a_0)$，按环面周期化。$0\le\chi\le1$，在单位球为 1，半径 2 外为 0。可取半径 $3/2$ 的球指示函数与 $n=8p+20$ 个半径 $1/(2n)$ 的平滑概率核卷积，每个核是同一固定原型的缩放。于是 $j\le n$ 阶导数的上确界和普通一范数至多 $C(Cn)^j$，因为可将每阶微分落到不同核上。原格点 Fourier 系数满足
$$
 |\widehat{\chi_y}(k)|\le C\frac{a_0^3}{V}
 \min\{1,(Cn/(a_0 |k|))^n\}.
$$
这是沿 $k$ 方向的 $n$ 次分部积分。

对 $g_s=\partial_r^\nu v_s$，$j=|\nu|\le2$，设 $I_{g,s}(y)=\int\chi_y |g_s|^2$。证明以下统一估计
$$
 \int \left|\frac{d}{ds}I_{g,s}(y)\right|dy
 \le B_R\frac{A^3}{V}(E_s+N_s). \tag{6}
$$
定义未投影的微分表达式
$$
 b_y=T(-\partial_r)^\nu(\chi_y g_s).
$$
它只是测试函数，与原漂移 $b_s$ 无关。由 $m_s'$ 保留、$T$ 自伴及 (4)，
$$
 \tfrac12 I'_{g,s}(y)=\langle m'_s,P b_y\rangle=\mathcal L_s(b_y)-\mathcal L_s((I-P)b_y). \tag{7}
$$

**局部主项。** $b_y$ 及其至多二阶空间导数都支撑于 $d(r,y)\le2a_0$。由 Leibniz、截断的导数界和 $T$ 的展开，其绝对值之和至多
$$
 B_R\,\mathbf1_{d(r,y)\le2a_0}
  M_s(r),\qquad M_s(r)=\sum_{|\gamma|\le4p+6}|\partial_r^\gamma m_s(r)|.
$$
系数和可用 $C^{p+1}(Cn)^{2p+4}$ 上包。由带宽和 (2)–(3)，$\|M_s\|_2\le B_R\sqrt{N_s}$，$\|z_s M_s\|_2\le B_R(\sqrt{E_s}+V^{-8}\sqrt{N_s})$。代入原弱式 (4)，可先对中心 $y$ 取绝对值积分，将指示函数换成 $C A^3/V$。其余积分由
$$
 \int M_s(r)\left[|m_s(r)|+(1+|z_s(r)|)\sqrt{e_s(r)}\right]dr
 \le B_R(E_s+N_s)
$$
控制。这里 $E|X_s\nabla U_s|\le (C+|z_s|)\sqrt{e_s}$ 直接来自 (3)。这就给出主项的 (6)。

**球面误差。** 对 $1<|k|\le1+A^{-1/2}$，$T$ 的符号绝对值至多 $(3/\sqrt A)^p$，故这部分 $(I-P)b_y$ 的 $H^2$ 范数至多 $C(3/\sqrt A)^p\|g_s\|_2$。因为 $p\omega\ge\ell$，对充分大 $R$ 已小于 $V^{-12}\|g_s\|_2$。对更远的 $k$，因 $g_s$ 本身在原球内，卷积中 $\chi_y$ 的频率 $q$ 必有 $|q|\ge A^{-1/2}$。从 $T$、$(-\partial_r)^\nu$ 和 $H^2$ 范数来的总乘子绝对值至多 $C^{p+1}(1+|q|)^{2p+4}$。若 $|q|\ge A^{-1/2}$，则 $1+|q|\le2\sqrt A\,|q|$，因此
$$
 \sum_{|q|\ge A^{-1/2}} C^{p+1}(1+|q|)^{2p+4}|\widehat{\chi_y}(q)|
 \le B_R A^{-(n-3)/2}\le V^{-12}. \tag{8}
$$
确实，对半径 $u\ge A^{-1/2}$ 的倍增壳，格点数至多 $C V u^3$。代入 Fourier 界，首壳代价为 $C^{p+1}(Cn)^n A^{3-n+(n-3)/2}$，后续按比值 $2^{2p+7-n}$ 求和。Young 卷积给整个误差 $\|(I-P)b_y\|_{H^2}\le C V^{-12}\sqrt{N_s}$。结合 (4)、(3) 和 $\|z_s\|_\infty\le C\sqrt V$，其贡献至多 $C V^{-11}(E_s+N_s)$，满足 (6)。此处对 $T$ 在球外的增长已经计入，不能仅说截断函数光滑便忽略误差。

## 4. 局部平均与局部波动分别跨越末窗

取 $0<h\le10^{-7}$，$t\in[1+h,2]$。对 $g_s=v_s$、$a_0=A$，令
$$
 H_s(y)=I_{v,s}(y)/\int\chi_y,\qquad
 D_t(y)=\int_{t-h}^t |H_s'(y)|ds .
$$
因 $\int\chi_y\asymp A^3/V$，由 (6)
$$
 \int_{1+h}^2\!\int D_t(y)dy\,dt\le h B_R(\mathcal D+\mathcal N). \tag{9}
$$
另记
$$
 B_t(y)=\sup_{s\in[t-h,t]}\sup_{d(r,y),d(u,y)\le2A}|v_s(r)-v_s(u)|^2 .
$$
这里 $B_t$ 已是平方，区别于 $B_R$ 记号。对固定 $s$，大球 $B(y,4A)$ 内减去 $v_s$ 的球平均，三维尺度不变的 $L^6$ Sobolev–Poincaré 给出该差在任意内部单位球上的普通二范数至多 $C\|\nabla v_s\|_{L^2(B(y,4A))}$。再对单位球用局部 $H^2$ 到连续函数的嵌入，得
$$
 B_t(y)\le C V\sum_{1\le|\nu|\le2}
       \sup_{s\in[t-h,t]} I_{\partial_r^\nu v,s}(y),\qquad a_0=4A .
$$
这里因子 $V$ 用于把局部普通物理体积换回归一化空间积分。每项上确界用时刻 $t$ 的值加上末窗内的绝对变化控制。利用 (5)–(6)，
$$
 \int_{1+h}^2\!\int B_t(y)dy\,dt
 \le C A^3\mathcal D+h B_R A^3(\mathcal D+\mathcal N). \tag{10}
$$

对任意 $s\in[t-h,t]$ 和 $d(r,y)\le2A$，由空间波动估计
$$
 |v_t(y)|^2\le2H_t(y)+2B_t(y),\quad
 H_t(y)\le H_s(y)+D_t(y),\quad
 H_s(y)\le 2|v_s(r)|^2+2B_t(y).
$$
故可将条件均值的末端点值换成同一小窗内任意一个附近位置的值
$$
 |m_t(y)|^2\le C\left[|m_t(y)-v_t(y)|^2+|v_s(r)|^2+B_t(y)+D_t(y)\right]. \tag{11}
$$

## 5. 末窗热噪声与时空联合转移

用 [热噪声重叠](../response/TRUE_ADAPTIVE_ZH.md) 第 1、2、4 节的实归一测试 $a_y$，$K_y(r)=a_y(r)^2$，双归一。可取 [光滑测试](MOVING_ZH.md) 第 2 节的乘子，从而 $d(r,y)>2A$ 时的核尾质量至多 $C V^{-4}$，因为 $A\gg\ell$。该处所用的构造只需把固定光滑截断与 $\lceil\ell\rceil$ 层半径 $.1/\lceil\ell\rceil$ 的概率核卷积，重叠仍超过 .32。此步骤不依赖内缩估计。

令 $Q_h(t,y)=\int_{t-h}^t E\|X_s a_y\|^2ds$，$d_0=10^{-3}$。若 $Q_h\le d_0$，由末段热噪声有号重叠和整段条件方差，$h|m_t(y)|^2\le C e_t(y)$。若 $Q_h>d_0$，由 (3) 以及 $E|X_s(r)-z_s(r)|^2\le 10N/V\le44$，得到
$$
 \int_{t-h}^t\int_{d(r,y)\le2A} K_y(r) z_s(r)^2dr\,ds\ge d_0/2
$$
对充分大 $R$ 一致成立。中心涨落贡献至多 $44h$，核尾贡献用 $\|z_s\|_\infty^2\le C V$。用这份局部正质量归一化平均 (11)。因 $K_y$ 双归一，对时空积分时 $|v_s(r)|^2$ 一项至多贡献
$$
 C h\int_1^2\|z_s v_s\|_2^2ds\le h B_R(\mathcal D+V^{-16}\mathcal N).
$$
合并两类位置，对 (11) 乘 $h$，再用 (3)、(5)、(9) 和 (10)，将 $A^3$、$p$ 等吸收入 $B_R$，得
$$
 h\int_{1+h}^2 N_t dt
 \le C\mathcal D+h B_R\mathcal D+h^2 B_R(\mathcal D+\mathcal N).
 \tag{12}
$$
关键在于右边每个 $\mathcal N$ 的系数都至少有 $h^2$，而条件方差和原热噪声给出的首项不含任何 $R$ 相关因子。

由共同度量及真实 Itô 公式，$J(s)=e^{2\beta s} E\|U_s\|_G^2$ 满足 $J'(s)\ge c_0 E_s$，参见 [原向量时间窗](../fixed/TIME_WINDOW_ZH.md) 第 4 节。于是 $\mathcal N\le C\int_{1+h}^2 N_tdt$，且 $J(1)\le C\int_{1+h}^2 N_tdt$。取 $h=c_1\exp(-C_1\omega)$，固定 $C_1$ 充分大，$c_1$ 充分小，使得 $h B_R$ 一致足够小。在 (12) 吸收并积分 $J'$ 得
$$
 J(2)\ge (1+c_2 h)J(1).
$$
最后按真实稳态混合初态，$X_1$ 与 $X_2$ 边缘同为 $\mu$，得到 (1)。由半群粗界和稠密性可推广至全部 $L^2$ 终态测试，复向量分实虚部。对余下的固定有界 $R$ 区间，以 [原静态形式](../response/FULL_TANGENT_ZH.md) 的 $c R^{-2/3}$ 下界积分演化，减小常数即可。

## 6. 适用范围与复核

对 $\beta<c e^{-C\omega}$ 的窗口，(1) 可迭代到任意时间，非整数部分用共同度量，得到带前因子的真实全向量指数衰减。对固定 $\beta=.15625$ 或 $.234$，式 (1) 中的正修正最终不足以抵消 $\beta$。这个结论没有把对所有质量成立的次幂改进误作固定质量的稳定性判定。

本证明不用 $m_s$ 的独立性，不改变原投影，不对任一给定场的条件杀灭底假设正下界，也不从时间平均外推静态底。第 3 节的误差幂与第 5 节的吸收关系可用 [确定性复核](check_subpower.py) 核对。
