# 任意时间核下的两个体积一致双边谱界

沿用[零频非零模定理](NONZERO_DC_ZH.md)的全部记号，原 M1，$q=\int X$，$\psi=X-q$，$D=1/V$，$\mathcal P=\sigma(\psi_t:t\in\mathbb R)$。令 $B$ 为原零模热驱动，取实时间核 $f$，
$$
 B_f=\int f(t)dB_t,\quad Q_f=\int f(t)(q_t-Eq)\,dt,\quad
 \|f\|_{-1}^2=\int\frac{|\widehat f(\omega)|^2}{1+\omega^2}
                      \frac{d\omega}{2\pi}.
$$

**定理。** 存在与盒长和质量无关的 $0<c<C<\infty$，对充分大盒、全窗 $0\le\beta\le.234$ 和每个 $f\in L^2(\mathbb R)$，
$$
 \boxed{
 \begin{aligned}
 c\|f\|_{-1}^2
 &\le E|E[B_f\mid\mathcal P]|^2
 \le \min\{C\|f\|_{-1}^2,(1-c)\|f\|_2^2\},\\
 cD\|f\|_{-1}^2
 &\le E\operatorname{Var}(Q_f\mid\mathcal P)
 \le CD\|f\|_{-1}^2 .
 \end{aligned}}                                                       \tag{1}
$$
第一行约束热驱动被非零模保留的份额，第二行约束零模信号在给定非零模后剩下的不可预测部分。上下界在全部频率有同阶衰减。这里的 $\mathcal P$ 含完整的过去和未来，因果的有限窗口版本见[前篇](NONZERO_DC_ZH.md)。

## 1. 从热驱动向非零模的可见传递

令 $\phi$ 为紧支光滑时间核。可将其支撑平移到 $t>0$，使用从 $-L$ 起步的 $p$ 和从 0 起步的积分因子 $k$。写 $dY=d\psi-g(p)dt$，$v_1=v(1,0)$，所以 $\langle v_1,g(q)-g(p)\rangle=\delta$。在[积分因子式 (6)](NONZERO_DC_ZH.md)中乘 $\phi$ 积分，分部产生的 $\int\dot\phi\,k\delta$ 再用 $v_1$ 精确消去，得到
$$
 \begin{aligned}
 Z_\phi
 &=\frac1{\sqrt{2D}}\int
  \left[\langle\phi u-\dot\phi\, k v_1,dY\rangle+
                \frac{2D}{18}\phi k\langle b,w\rangle dt\right]\\
 &=\int\phi k\,dB+\int\langle\phi n-\dot\phi\,k v_1,dW\rangle .
 \end{aligned}                                                       \tag{2}
$$
左边只用非零模，右边只有真实鞅。令 $m(t)=E k_t$。由前篇式 (4)–(5)，$c\le m\le C$ 且
$$
 m'(t)=E[1-a_t^* k_t+\delta_t^2 k_t/18],\qquad |m'|\le C .
$$
导数按局部绝对连续理解。由逆矩和鞅等距，
$$
 E|Z_\phi|^2\le C\|\phi\|_{H^1}^2,\qquad
 E[B_f Z_\phi]=\int f\phi m .
$$
式 (2) 可按二范数延拓到紧支 $H^1$ 测试。对任意紧支光滑 $\eta$，在其支撑前起步并取 $\phi=\eta/m$，则 $\|\phi\|_{H^1}\le C\|\eta\|_{H^1}$。对所有 $\eta$ 取上确界即得 (1) 第一行下界。

为证明上界，取全状态变动 $d_t=\phi_t e_0$，由[非零模重建](NONZERO_ZH.md)第 3 节，
$$
 M_\phi=B_{\dot\phi}-\int\phi_t\,Db_{\rm full}(X_t)e_0\cdot d(B,W)_t,
 \qquad E[M_\phi\mid\mathcal P]=0,\qquad E M_\phi^2\le C\|\phi\|_{H^1}^2.
                                                                         \tag{3}
$$
故 $\|E[B_{\dot\phi}\mid\mathcal P]\|_{L^2}\le C\|\phi\|_2$。再用 $\|E[B_g\mid\mathcal P]\|_{L^2}\le\|g\|_2$，对 $f=g+\dot\phi$ 作最优分解即可，因为
$$
 \inf_{f=g+\dot\phi}(\|g\|_2^2+\|\phi\|_2^2)=\|f\|_{-1}^2 .              \tag{4}
$$
此式逐频率完成平方得到，测试类可按 $H^1$ 稠密性逼近。另一上界即[非零模重建](NONZERO_ZH.md)第 3 节的全时间核严格损失。

## 2. 零模信号中剩下的误差

首先，对任意紧支 $g$，
$$
 \int g(t)p_t\,dt+\int g(t)\langle v_1,dY\rangle
       =\int g(t)q_t\,dt+\sqrt{2D}\int g(t)\langle v_1,dW\rangle .
$$
左边只用非零模，故条件残差的二范数至多 $C\sqrt D\|g\|_2$。从 (3) 的原驱动分部还可得到
$$
 E[Q_f M_\phi]=\sqrt{2D}\int f\phi .
$$
由条件正交性、Cauchy 和 $H^1$ 对偶，即得第二行下界。

剩下的关键是对 $\dot\phi$ 测试也要有
$$
 \|Q_{\dot\phi}-E[Q_{\dot\phi}\mid\mathcal P]\|_{L^2}
    \le C\sqrt D\|\phi\|_2 .                                           \tag{5}
$$
因为 $\int\dot\phi\,q=\int\dot\phi\,p-\int\phi\,d\delta$，代入
$$
 d\delta=-\left[(J+m_p)\delta+p\delta^2/6+\delta^3/18\right]dt
       +\sqrt{2D}(dB-\langle b,dW\rangle).
$$
最后的鞅已满足所需界。前两项用 $v(J+m_p,p/6)$ 和 $dY$ 代替，差额只是二范数至多 $C\sqrt D\|\phi\|_2$ 的鞅。三次项若只用逐时矩会出现 $\|\phi\|_1$，不能统一控制窄频带。下面显式构造第二个线性方程消除此问题。

## 3. 对三次余项使用带输入的可观测线性方程

设 $\phi$ 支撑在 $(0,T)$，定义
$$
 dl=-a_t^*l\,dt+\frac{l+\phi}{18}\langle w,dY\rangle,\qquad l_0=0 ,
                                                                         \tag{6}
$$
其中 $w=v(0,1)$，$a_t^*=10^4(1+(B_0^*)^2)(1+\|w\|^2)$ 如前篇。与前篇不同，这里 $\phi$ 只乘入通道，未对其求导。在全滤过下 $\langle w,dY\rangle=\delta^2dt+\sqrt{2D}\langle w,dW\rangle$。设
$$
 U(d)=(1+d^2)^{12},\qquad
 R(t)=E[l_t^4 U(\delta_t)] .
$$
有
$$
 \sqrt{R(t)}\le C\int_0^t e^{-c(t-s)}|\phi(s)|^2ds .                    \tag{7}
$$

详细地，$l^4 U$ 漂移中不含 $\phi$ 的部分由[前篇第 2 节](NONZERO_DC_ZH.md)的同一估计至多为 $-10 l^4 U$，因为 (6) 的常数输入漂移为 0。其余项的绝对值至多
$$
 C U\big[
   |l|^3|\phi|(1+\delta^2+\|w\|^2)
    +l^2\phi^2\|w\|^2
 \big].
$$
此处使用 $|U'|/U\le12$ 及 $b$ 有界。Young 吸收一个 $l^4U$ 后，用 Cauchy 和
$\sup E[U(1+\delta^2+\|w\|^2)^4]<\infty$ 得
$R'\le-9R+C\phi^2\sqrt R$，于是 (7) 成立。为避免预设矩有限，可先在系数和状态出界时将 $l^4U$ 杀死为零。负跳只减小上述微分不等式，正部估计不变，先对 $\sqrt{R+\eta}$ 用链式法则再令 $\eta\downarrow0$。线性方程在任意有限时段的系数具有所需可积性，局部化可用累计系数积分及连续状态界，令停时趋于无穷用 Fatou 即可。

令 $u_l=v((a_t^*+J+m_p)l,lp/6)$。对 $\delta l$ 直接作 Itô 乘法，得到
$$
 \begin{aligned}
 \int_0^T\phi\,\delta^3\,dt/18
 &= [\delta l]_0^T+\int_0^T\langle u_l,dY\rangle
       +\frac{2D}{18}\int_0^T(l+\phi)\langle b,w\rangle dt\\
 &\quad-\sqrt{2D}\int_0^T
   \big[l\,dB+\langle u_l-l b+\delta(l+\phi)w/18,dW\rangle\big] .
 \end{aligned}                                                       \tag{8}
$$
中间两项完全由非零模观察得到。端点的二矩至多为 $C D\|\phi\|_2^2$，因 $E\delta_T^4\le CD^2$ 且 (7) 控制 $E l_T^4$。最后鞅也有同一二矩界。具体地，任意系数 $C_t$ 满足 $\sup E|C_t|^4<\infty$ 时，$E|l_t C_t|^2\le C\sqrt{R(t)}$，时间积分由 (7) 至多为 $C\|\phi\|_2^2$。$u_l$ 中乘在 $l$ 上的系数满足该条件，由[热频带逆矩](GRAM_INVERSE_ZH.md)以及 $p$ 的各阶界即可。可观测项的普通积分在有限窗下也都平方可积。于是 (8) 证明了 (5) 所缺的三次项估计。结合 (4) 得 (1) 第二行上界。

以上均先用紧支测试。对各固定盒，中心化的 $q$ 相关函数由 Poincaré 指数可积，故 $Q_f$ 可从紧支测试按时间二范数延拓，(1) 中所有界均保留原一致常数。

## 4. 对移动临界问题的精确约束

令 $r_t=q_t-E[q_t\mid\mathcal P]$。平稳性和 (1) 给
$$
 \frac{cD}{1+\omega^2}\le S_r(\omega)
                       \le\frac{CD}{1+\omega^2}
 \qquad\text{几乎处处}.
$$
因条件投影与时间平移可交换，残差与整个预测过程在任意时间差下正交。故 $q$ 的原谱是预测谱与此残差谱之和。积分给 $cD\le E r_0^2\le CD$，并且任意频带内都没有超热尺度的不可预测放大。所有超过该量级的静态和低频发散必须完全由非零模历史可预测的分量携带。它是否实际发散仍未由上述双边谱界决定。
