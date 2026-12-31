# 利用真实向量的短时变化改进固定质量窗的半群估计

沿用 [原向量时间窗](../fixed/TIME_WINDOW_ZH.md) 和 [热噪声重叠](../response/TRUE_ADAPTIVE_ZH.md)。原 M1、零外场、尖球投影 $P$、固定驱动 $a=.18\sqrt3$，$R\ge60$，$V=R^3$，$D=1/V$，$\ell=1+\log V$，$\beta=-\tau\in[0,.234]$。空间积分与范数恢复为环面平均归一化。$G=I-.065K$，$K=-\Delta$，$M(f)=E_\mu\langle f,Gf\rangle$。令 $S_t$ 为真实 $\mathcal A=L+(Db)^T$ 生成的保留空间向量半群。

**结论。** 存在 $c>0$ 一致于盒长和质量，使任意全向量 $f\in L^2(\mu)$ 满足
$$
 M(S_1 f)^{1/2}\le \exp\left(\beta-c R^{-13/48}\ell^{-3/2}\right)M(f)^{1/2}.\tag{1}
$$
该估计控制一整段真实演化。不要求 $f$ 固定方向、无场依赖或是梯度。相对 $R^{-6/11}\ell^{-4/11}$ 的时间窗修正，(1) 的正修正增大无界倍数。它仍随体积消失，不解决固定负质量的净收缩。任意静态二次型另见 [单边 Hardy 估计](STATIC_HARDY_ZH.md)。

要点是保留条件均值向量在最后 $h$ 内的真实运动。向量的局部平均可直接与控制热噪声的局域势配对。空间偏差的时间上确界则由空间梯度与时间导数一起控制，避免把每个高势位置都当成任意坏集。

## 1. 条件过程与两个导数界

固定任一完整初态 $x$，以下 $E=E_x$。对光滑有界终态测试 $f$，记
$$
 U_s=S_{2-s}f(X_s),\quad m_s=E U_s,\quad z_s=E X_s,
 \qquad 1\le s\le2.
$$
令 $e_s(y)=E[|X_s(y) U_s(y)|^2+D|\partial U_s(y)|^2+|\nabla U_s(y)|^2]$，$E_s=\int e_s$。$\partial$ 是场导数，$\nabla$ 是空间导数。原转移 Poincaré 及点值方差估计给
$$
 |z_s(y)m_s(y)|^2\le C e_s(y),\qquad
 E|U_s(y)-m_s(y)|^2\le C e_s(y),\qquad
 E X_s(y)^2\le z_s(y)^2+C.\tag{2}
$$
第一式用 $z_s m_s=E[X_s U_s]-\operatorname{Cov}(X_s,U_s)$ 即可。全段条件系数 $(8/3)(e^{.468s}-1)/.468<10$。

对任一确定保留方向 $v$，由 $dU_s=-(Db_s)^T U_s ds+\sqrt{2D}\partial U_s dW_s$，
$$
 \langle m_s',v\rangle
 =-\langle m_s,(-9K+\beta)v\rangle
  + E\langle X_s U_s,X_s v\rangle/6
  -2a E\int U_s\nabla X_s\cdot\nabla v. \tag{3}
$$
最后一项在空间分部后是 $2a E\int X_s(\nabla U_s\cdot\nabla v+U_s\Delta v)$。故由带宽 1 和 [局域内缩估计](DILATION_ZH.md) 式 (2)，有
$$
 \|m_s'\|_2\le C\big(\|m_s\|_2+A_R\sqrt{E_s}\big),\qquad A_R=R^{13/24}.\tag{4}
$$
$E_s$ 中保留了 $\nabla U_s$。若只用带限四次矩的直接点值界，(4) 亦可取 $A_R=R^{3/4}$，由同一证明仍有 $R^{-3/8}\ell^{-3/2}$ 修正。

## 2. 定义局域平均，获得随位置的导数控制

取 $n=\lceil\ell\rceil$。构造实偶光滑乘子 $p_n$，满足 $0\le p_n\le1$，半径 .5 内为 1，半径 .9 外为 0。做法是先取固定光滑乘子 $p_0$，半径 .6 内为 1，半径 .8 外为 0，再与 $n$ 个相同的实偶平滑概率核卷积，每个核由固定单位球核按半径 $.1/n$ 缩放。这只是确定性测试乘子。

记归一化环面卷积核为 $\psi$，定义 $n_s(y)=(\psi*m_s)(y)$，$a_y(r)=\psi(y-r)/\|\psi\|_2$。则 $a_y$ 与点值方向的重叠超过 .32，原因是 $p_n\ge p_n^2$ 且内球格点计数与 [热噪声重叠](../response/TRUE_ADAPTIVE_ZH.md) 第 4 节相同。又 $\|\psi\|_2^2\asymp V$。选非负核
$$
 W_y(r)=|a_y(r)|^2+|\psi(y-r)|+|\nabla\psi(y-r)|+|\Delta\psi(y-r)|.
$$
其质量一致有界。存在固定足够大的 $C_0$，取 $L_0=C_0 n$，则
$$
 \int_{d(y,r)>L_0} W_y(r)dr\le C V^{-4}.\tag{5}
$$
为验证，欧氏逆变换是固定 Schwartz 核乘以 $\widehat\chi(.1r/n)^n$，$\chi$ 为固定平滑概率核。空间二阶以内微分至多去掉两个因子，系数由缩放抵销。取 $C_0$ 使 $|r|>C_0 n$ 时单因子至多 $e^{-10}$。周期化后用普通体积与归一化的换算、$\|\psi\|_\infty\le C V$ 及 $\|\psi\|_2^2\asymp V$ 得 (5)。

对 $v=\psi(y-\cdot)$ 用 (3) 和空间分部，设
$$
 F_s(y)=\int W_y(r)[e_s(r)+|m_s(r)|^2]dr,\qquad
 \Phi_s(y)=1+\int W_y(r)z_s(r)^2dr .
$$
由条件 Cauchy 和 (2) 得
$$
 |n_s'(y)|^2\le C\Phi_s(y) F_s(y).\tag{6}
$$
例如三次项由 $\int |\psi| E|X_sU_s|^2$ 与 $\int|\psi| E X_s^2$ 的几何平均控制，主动项中 $\nabla U_s$ 和 $X_s$ 的配对类似。由 (5) 和 (4) 所用的场上确界，$\Phi_s$ 的远尾部分至多为常数。

## 3. 邻域误差的时间上确界

令 $0<h\le10^{-7}$，$1+h\le t\le2$，
$$
 B_t(y)=\sup_{t-h\le s\le t,\ d(y,r)\le L_0}|m_s(r)-n_s(y)|,
 \qquad
 \mathcal D=\int_1^2 E_s ds,\quad
 \mathcal N=\int_1^2 E\|U_s\|_2^2 ds .
$$
证明
$$
 \int_{1+h}^2\!\int B_t(y)^2dy\,dt
 \le C L_0^3\big[(1+h A_R)\mathcal D+h\mathcal N\big].\tag{7}
$$

先设 $2L_0\le\pi R$。令 $q_s=m_s-n_s$。对固定 $s$，在物理球 $B(y,2L_0)$ 内，局部 $H^2$ 到连续函数的嵌入应用于单位球，给
$$
 \sup_{d(y,r)\le L_0}|m_s(r)-n_s(y)|^2
 \le C\int_{B(y,2L_0)}
 \left(\sum_{j=0}^2|\nabla^j q_s|^2+|\nabla n_s|^2+|\nabla^2 n_s|^2\right)dr_{\rm phys}.\tag{8}
$$
具体地，对 $q_s$ 直接用局部嵌入。对 $n_s$ 先减去大球的平均值，大球上的 $L^6$ 范数由三维 Sobolev–Poincaré 控制在 $C\|\nabla n_s\|_{L^2}$ 以内，缩放后常数与半径无关。于是任何单位球的局部二范数也由该梯度控制，再作局部嵌入即可。式 (8) 右端特意使用**普通物理体积**，对中心 $y$ 作归一化平均后因子恰为 $O(L_0^3)$。

把括号里的各个被平方分量合记为 $g_s$。由于 $q_s$ 的频率至少为 .5，且全部频率不超过 1，故
$$
 \|g_s\|_2^2\le C\|\nabla m_s\|_2^2\le C E_s,\qquad
 \|g_s'\|_2\le C\|m_s'\|_2 .
$$
逐物理点有 $\sup_{s\in[t-h,t]}|g_s|^2\le |g_t|^2+2\int_{t-h}^t |g_s||g_s'|ds$。代入 (8) 后交换时空积分，用 (4) 与 $2\sqrt{E_s}\|m_s\|_2\le E_s+\|m_s\|_2^2$ 即得 (7)。若 $2L_0>\pi R$，对带限 $g$ 用全环面上确界与二范数间的 $C V$ 平方代价，加上 $\|n_s-\int n_s\|_2\le R\|\nabla n_s\|_2$ 即可；此情形 $R$ 限制在一个固定有界区间，代价并入统一常数。

## 4. 按局部势截取均值振幅

固定 $t,y$，末段局域势为 $Q_h(t,y)=\int_{t-h}^t E\|X_s a_y\|_2^2ds$，$d_0=10^{-3}$。若 $Q_h\le d_0$，由 [热噪声重叠](../response/TRUE_ADAPTIVE_ZH.md) 第 1–2 节，
$$
 h|m_t(y)|^2\le C e_t(y).\tag{9}
$$
该处噪声有号重叠只用最后 $h$，条件 Poincaré 和中心四矩改为整段 $t\le2$ 的一致系数。

若 $Q_h>d_0$，则由 (2) 有 $\int_{t-h}^t\Phi_s(y)ds\ge c>0$。对这一对 $t,y$ 固定同一阈值 $B_t(y)$，设
$$
 w_s=(|n_s(y)|-B_t(y))_+,\qquad s\in[t-h,t].
$$
在半径 $L_0$ 的整个邻域，$w_s\le |m_s(r)|$。因此由 (2)、(5) 和 $w_s\le |m_s(y)|$，
$$
 \Phi_s(y)w_s^2\le C\left(|m_s(y)|^2+F_s(y)\right),\qquad
 |(w_s^2)'|\le C\left(\Phi_s(y)w_s^2+F_s(y)\right).\tag{10}
$$
第二式直接来自 (6) 和 Young。$B_t$ 在本段不随 $s$ 变化，阈值不需要可预见性，因为 (10) 是条件均值的确定性估计。用 $\Phi_s$ 对 $w_s^2$ 作归一化时间平均，再用第二式控制其与 $w_t^2$ 的差，得到
$$
 w_t^2\le C\int_{t-h}^t (|m_s(y)|^2+F_s(y))ds .
$$
再用 $|m_t(y)|\le w_t+2B_t(y)$。与 (9) 合并，积分并加回 (2) 的条件涨落，得
$$
 \begin{aligned}
 h\int_{1+h}^2 E\|U_t\|_2^2dt
 &\le C\mathcal D+C h\int_{1+h}^2\int B_t(y)^2dy\,dt+C h^2(\mathcal D+\mathcal N)\\
 &\le C[1+hL_0^3+h^2L_0^3A_R]\mathcal D+C h^2L_0^3\mathcal N .
 \end{aligned}\tag{11}
$$
这里不曾把大局域势下的空间偏差直接乘以 $\sup|X|^2$。这种做法会丢失 (11) 中的时间尺度。

## 5. 回到真实演化

令 $J(s)=e^{2\beta s}E\|U_s\|_G^2$。由原共同度量和真实向量 Itô 公式，$J'(s)\ge c E_s$，见 [时间窗法](../fixed/TIME_WINDOW_ZH.md) 第 4 节。因此 $\mathcal N\le C\int_{1+h}^2 E\|U_t\|_2^2dt$。取
$$
 h=h_* R^{-13/48}\ell^{-3/2},
$$
其中 $h_*>0$ 一致足够小，则 $h\le10^{-7}$、$h L_0^3$ 可任意小、$h^2L_0^3A_R\le C$。吸收 (11) 末项得
$$
 J(2)-J(1)\ge c\mathcal D\ge c' h\,J(1).
$$
最后才对初态 $x$ 作稳态平均，$X_1,X_2$ 的边缘同为真实稳态，得到式 (1)。从光滑有界终态扩展到全 $L^2$ 由共同度量的粗界及稠密性完成；复向量可分实虚部。幂次由 [有理检查](check_dilation.py) 复核。没有新增物理积分、模拟或确认集访问。
