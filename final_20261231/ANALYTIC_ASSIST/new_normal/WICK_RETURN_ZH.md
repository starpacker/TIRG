# 深负质量的精确 Wick 消元与真实噪声分解

**结论。** 原三维 M1、固定主动驱动、零外场、尖球、$R\ge10^6$。对每个 $0\le\beta=-\tau\le.234$ 和全部保留波数 $k$，真稳态的中心化场可以写成
$$
 X_k-E X_k=B_k+H_k .
$$
$B_k$ 含原加性噪声、由非线性反馈产生的乘性噪声，以及下文式 (4) 中全部一次回传的任意次迭代。有与体积、质量和波数无关的常数 $C<\infty$，
$$
 V|E B_k(t)\overline{B_k(0)}|\le C e^{-.02|t|}.
$$
$H_k$ 只由式 (5) 的 **Wick 二至五次** 真实剩余力经稳定线性滤波得到。因而
$$
 \left|\sqrt{V\operatorname{Var} X_k}-\sqrt{V\operatorname{Var} H_k}\right|\le\sqrt C.                 \tag{1}
$$
在任何易感度发散序列上，$H_k$ 必须渐近携带全部归一化二点涨落，任意滞后一致。以下同时给出全频时间滤波判据。没有假定深负质量稳态满足对数 Sobolev 界，也没有将真实稳态设为 Gaussian。Wick 次数是固定参考协方差下的代数分级，**在真稳态下各阶不必正交**。尤其 $H_k$ 仍能和原一次场强烈相关。此结论尚未决定真实易感度是否发散。

## 1. 自洽平移与原生成元

取单位 Haar 空间平均，$K=-\Delta$，$P$ 保留 $k\in R^{-1}\mathbb Z^3,\ |k|\le1$，$V=R^3,\ D=V^{-1}$。在实正交坐标上
$$
 dX=[(-9K+\beta)X-PX^3/18+aP|\nabla X|^2]dt+\sqrt{2D}\,dW,\qquad a=.18\sqrt3 .
$$
采用双边平稳过程及其驱动 Brownian 增量，所有期望均取原过程。固定盒下所需各阶矩有限，见[有限盒证明](../moving_static/CONTINUE_ZH.md)。其中径向界还给 $E\int X^4\le C$，由 $E\int X^4/36\le DN+\beta (E\int X^4)^{1/2}$ 即得。$N$ 为实维数。

对 $r>0$ 定义
$$
 d_k=9|k|^2+r,\quad C_k=d_k^{-1},\quad S=D\sum_k C_k,\quad G=D\sum_k |k|^2 C_k,\quad S_2=D\sum_k C_k^2 .
$$
存在 $m\in(.6,1.7),\ r\in(.22,.45)$ 解
$$
 \beta=m^2/18+S/6-aG/m,\qquad r=m^2/9+aG/m.                         \tag{2}
$$
这里 $m$ 只是平移量。它无需等于 $E X_0$。在 $r\in[.22,.45]$ 有 $.97<S<1.10,\ .415<G<.44,\ S_2<.64$。为核验，按最近格点写成立方体积分，格点误差不超过 $e=10^{-6}$。单位球内用 2048 个等径宽壳，半径 $z$ 所对应的取样点半径在 $[(z-e)_+,\min(z+e,1)]$，下包只用 $z\le1-e$，上包另补 $1<z\le1+e$ 的薄壳。核函数在半径上的单调性及 $3.1415<\pi<3.1416$ 即足够。[有理核验](check_wick_return.py)中乘以 $10^{13}$ 后逐壳向外取整。

对每个 $m$ 先解第二式，右端随 $r$ 递减，按上述界在 $.22$ 处大于 $.22$，在 $.45$ 处小于 $.45$。下界用 $\min_{m>0}(m^2/9+c/m)^3=3c^2/4$，上界用凸性取端点。故 $r(m)$ 唯一且连续。第一式右端在 $m=.6$ 处小于零，在 $m=1.7$ 处大于 $.234$，取中间值。后文对任意这样的解均成立。

复 Fourier 系数按 $Y_{-p}=\overline{Y_p}$ 书写。置 $Y=X-m$，冒号表示按 $\langle Y_pY_q\rangle_0=D C_p{\bf1}_{p+q=0}$ 作 Wick 多项式。写 $b_{pq}=-m/6-a p\cdot q$，则真实漂移精确为 $-d_kY_k+W_k(Y)$，
$$
 W_k(Y)=\sum_{p+q=k} b_{pq}:Y_pY_q:
 -\frac1{18}\sum_{p+q+j=k}:Y_pY_qY_j: .                           \tag{3}
$$
所有输入频率均在原保留球。因为 $Y^3=:Y^3:+3SY$，$|\nabla Y|^2=:|\nabla Y|^2:+G$，式 (2) 正好消去常数，并将一次项合并为 $-d_kY_k$。特别地，驱动与噪声生成的常数 $aG$ 在这里与三次回复力联合定标。没有添加补偿外场。

## 2. 一次回传的整条记忆核

记 $T_s$ 为辅助生成元 $L_0=D\Delta_Y-dY\cdot\partial_Y$ 的半群，只用于求测试多项式。它在 Wick 单项式上仅乘以 $\exp(-s\sum d_{p_i})$。用原生成元 $L=L_0+W\cdot\partial$ 计算
$$
 (W\cdot\partial T_s W_k)(Y)=c_k(s)+\sigma_k(s)Y_k+R_{k,s}(Y).
$$
右侧分别为常数、一次和其余次数。由 (3)，
$$
\begin{aligned}
 \sigma_k(s)
 &=4D\sum_{p+q=k} b_{pq} b_{-q,k} C_q e^{-s(d_p+d_q)}\\
 &\quad+\frac{18D^2}{18^2}\sum_{p+q+j=k} C_q C_j e^{-s(d_p+d_q+d_j)}.                  \tag{4}
\end{aligned}
$$
对第一项，导数有两种位置，剩下一根 $q$ 与第二个二次式的一根配对有两种。对第二项，导数有三种位置，剩下两根配到第二个三次式有六种。混合次数不会产生奇次项。因此给出纯代数残差
$$
 R_{k,s}=(W\cdot\partial T_s W_k)_{\text{Wick 次数 }2,3,4,5}.         \tag{5}
$$
常数项在真中心化后消失。此步不对真实相关作 Wick 因子化。

记 $h_k(s)=e^{-d_k s}{\bf1}_{s\ge0}$，只作因果卷积，$\|g\|_\gamma=\int_0^\infty e^{\gamma s}|g(s)|ds$，取 $\gamma=.02$。有
$$
 \boxed{\quad \|h_k*\sigma_k\|_\gamma<.70 .\quad}                    \tag{6}
$$
证明时置 $x=|k|$。由 $-1\le p\cdot q\le x^2/4$ 和 $.311<a<.312$ 得
$|b_{pq}|\le .284+.078 x^2,\ |b_{-q,k}|\le .284+.312x$。
指数权使各分母的倒数至多增至 $22/21$ 倍。又
$$
 D\sum_{p+q=k}\frac{C_q}{d_p+d_q}\le \tfrac12D\sum_{p+q=k} C_q^{3/2} C_p^{1/2}\le S_2/2,
\quad
 D^2\sum_{p+q+j=k}\frac{C_q C_j}{d_p+d_q+d_j}\le SS_2/2.
$$
前者用 Hölder，后者用 $(d_q+d_j)^{-1}\le(C_q+C_j)/4$，并放宽 $p$ 的保留限制。故
$$
 \|\sigma_k\|_\gamma\le\frac{22}{21}
 [2\cdot.64(.284+.078x^2)(.284+.312x)+.64\cdot1.10/36]
 <.70(.20+9x^2)\le .70(d_k-\gamma).
$$
以 $x^3\le x^2$ 后用二次判别式验证。因此 $M_k=\delta_0+\sum_{n\ge1}(h_k*\sigma_k)^{*n}$ 的指数加权总变差至多 $10/3$，真实一次回传的迭代不会在虚轴形成极点。

## 3. 不截断的原平稳解与真实热噪声

以下上标 $c$ 表示减去原稳态均值。对 $T_{t-v}W_k(Y_v)$ 在 $v\le t$ 用真实 Itô 公式。其漂移正好为式 (4)–(5) 分解前的 $W\cdot\partial T_{t-v}W_k$。在固定盒下令初时趋于负无穷，原测试多项式随 $t-v$ 指数衰减，二阶矩有限。于是
$$
 W_k^c(Y_t)=\sqrt{2D}\int_{-\infty}^t
       \partial T_{t-v} W_k(Y_v)\cdot dW_v
  + (\sigma_k*X_k^c)(t)+J_k(t),\qquad
 J_k(t)=\int_0^\infty R_{k,s}^c(Y_{t-s})ds .
$$
这里 $dW_v$ 表示原噪声，$W_k(Y)$ 是多项式。代入 $Y_k$ 的平稳变常数公式并用 (6)，得到
$$
\begin{aligned}
 H_k &= M_k*h_k*J_k,\\
 B_k(t)&=\sqrt{2D}\int_{-\infty}^t [M_k*A_k](t-v,Y_v)\cdot dW_v,\\
 A_k(s,Y)&=h_k(s)\,\partial Y_k+
      \int_0^s h_k(s-v)\partial T_v W_k(Y)dv .
\end{aligned}                                                        \tag{7}
$$
$M_k*A_k$ 只卷积滞后变量。随机积分中的被积量依赖原场，不能按独立噪声处理。

为验证随机 Fubini 和统一估计，令 $U=e^{-s(9K+r)}Y$。则 $T_s W_k$ 是 (3) 中把 $Y$ 换成 $U$，同时把 Wick 协方差换成 $D C_p e^{-2d_ps}$ 的多项式。这是因为每一配对的两个频率相反。热半群在整个环面上为平移平均，所以 $\|U\|_{L^4}\le e^{-rs}\|Y\|_{L^4}$，且保留方向 $\|\nabla U\|_2\le\|U\|_2$。对单位方向求导，二次项由 $(m/3+2a)e^{-2rs}\|Y\|_2$ 上包，三次项由 $e^{-3rs}(\|Y\|_{L^4}^2+S)/6$ 上包。复系数可分成实虚两项，或将导数复线性延拓后用同一估计。故
$$
 (E\|\partial T_s W_k(Y)\|^2)^{1/2}\le C_1 e^{-2rs},\qquad
 (E\|[M_k*A_k](s,Y)\|^2)^{1/2}\le C_2 e^{-\gamma s}.
$$
由固定盒的平方可积性先对有限卷积区间换序，再用此绝对界取极限。对 $B_k(t),B_k(0)$ 作 Itô 等距，只剩共同噪声时段；取 $t\ge0$ 时
$$
 V|E B_k(t)\overline{B_k(0)}|\le 2 C_2^2\int_0^\infty e^{-\gamma(t+v)}e^{-\gamma v}dv .
$$
这证明开头的界。任意时滞 $\ell$ 上，记 $S_Z=V\operatorname{Var} Z$，
$$
 V\big|\operatorname{Cov}(X_k(\ell),X_k(0))-
       \operatorname{Cov}(H_k(\ell),H_k(0))\big|
 \le C+2\sqrt{C S_{H_k}}.
$$
若 $S_{X_k}\to\infty$，式 (1) 给 $S_{H_k}/S_{X_k}\to1$，上式除以 $S_{X_k}$ 后趋零。即使时滞随体积发散也成立。这里不曾令 $B_k$ 和 $H_k$ 独立。

## 4. 剩余力的必要且充分判据

以 $d\nu_{J_k}$ 表示真实中心化 $J_k$ 的时间谱测度，约定总质量等于方差。平稳卷积的二次型给
$$
 S_{H_k}= V\int_{\mathbb R}
  \frac{d\nu_{J_k}(\omega)}
       {|i\omega+d_k-\widehat\sigma_k(i\omega)|^2}.
$$
由 (6)，分母的平方根在 $.30|i\omega+d_k|$ 和 $1.70|i\omega+d_k|$ 之间。由 (1)，沿任意大盒、质量和波数序列，
$$
 \boxed{V\operatorname{Var} X_k\longrightarrow\infty
 \quad\Longleftrightarrow\quad
 V\int \frac{d\nu_{J_k}(\omega)}{d_k^2+\omega^2}\longrightarrow\infty .}
$$
右侧只用 (5) 的真高阶剩余。相同推导也给两边一致有界的等价性。此判据在两个深负质量点成立。它没有证明右侧有界，也没有将静态易感度的判定等同于所有相关长度定义的判定。未新增物理积分、读取确认集或修改原模型。
