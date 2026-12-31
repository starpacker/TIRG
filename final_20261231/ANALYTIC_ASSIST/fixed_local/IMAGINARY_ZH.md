# 虚平移保住乘积，真实向量的次幂修正再去掉一项对数

本篇接续 [全向量单位时间次幂估计](SUBPOWER_ZH.md)，采用相同的原 M1、参数窗、归一化空间积分、条件记号及真实向量半群。$\ell=1+\log V$。

**结论。** 对 $R\ge60$，$0\le\beta=-\tau\le.234$，任意真实全向量终态 $f\in L^2(\mu)$，有
$$
 \boxed{\quad M(S_1 f)^{1/2}\le
 \exp\!\left(\beta-c e^{-C\sqrt{\ell}}\right)M(f)^{1/2}.\quad} \tag{1}
$$
常数 $c,C>0$ 独立于质量和体积。与上篇相比，去掉了指数内的 $\sqrt{\log\ell}$。这是仍然趋零的正修正。该定理既不给出固定正 $\beta$ 的净衰减，也没有把演化下界外推至任意静态试探。

原方法的额外损失来自高阶实导数。对实带限函数，沿纯虚方向平移时，共轭对称使得零点附近的一阶实增长抵消。这里据此构造一个球面消零乘子，用虚方向积分同时控制局部能量及主动项。

## 1. 虚平移的乘积界

设 $z,m$ 是任意实保留三角多项式，取整函数延拓。令
$$
 H(r)=\int V(1+d(r,u))^{-6}|z(u)m(u)|du .
$$
则对每个实位置 $r$ 和每个 $\xi\in\mathbb R^3$，
$$
 |z(r)m(r+i\xi)|\le C e^{C|\xi|} H(r),\qquad
 \|H\|_2\le C\|zm\|_2. \tag{2}
$$
无须任何体积误差。

**证明。** 设 $t=|\xi|>0$、$e=\xi/t$，$F(w)=z(r+we)$、$G(w)=m(r+we)$。$F,G$ 在实轴实值，均为指数型整函数。对 $G$ 的零点 $a_j$ 按重数计，先假设 $F(0)G(0)\ne0$。有
$$
 \log|G(it)|-\log|G(0)|
 \le \frac12 \sum_j \log(1+t^2/|a_j|^2). \tag{3}
$$
给出验证细节。在半径 $B>2t$、边界无零点的盘上，对 $it,-it$ 的 Poisson–Jensen 公式取平均，再减去中心公式。左边因共轭对称等于 (3) 的左边。边界 Poisson 核平均后与 1 的差一致为 $O(t^2/B^2)$。边界 $\fint|\log|G||$ 为 $O_G(B+1)$，因为正部用指数型上界，均值用 Jensen 下界。对单个盘内零点，剩余贡献为
$$
 \tfrac12\log|1+t^2/a_j^2|-\tfrac12\log|1+t^2\bar a_j^{\,2}/B^4|
 \le \tfrac12\log(1+t^2/|a_j|^2)+O(t^2/B^2).
$$
盘内零点数为 $O_G(B+1)$，这可在半径 $2B$ 处使用 Jensen 公式得到。令 $B\to\infty$ 即得 (3)，不要求该零点计数常数对场一致。如果 $G(it)=0$，结论本来就成立。

取正随机半径 $S$，$\Pr(S>s)=t^2/(t^2+s^2)$，则 $E S=\pi t/2$，且对任意 $a>0$，
$$
 E\log^+(S/a)=\int_a^\infty \frac{t^2}{s(t^2+s^2)}ds
 =\tfrac12\log(1+t^2/a^2).
$$
因此对 $FG$ 作圆周 Jensen 平均，$G$ 的零点贡献至少抵消 (3) 右边，$F$ 的零点贡献非负，得到
$$
 \log |F(0)G(it)|\le E_S\fint_{|w|=S}\log |F(w)G(w)|.
$$
这里 $S$ 只用于表示一个标量积分。由 $zm$ 带宽至多 2，乘以固定光滑 Fourier 截断后用再生核，
$$
 |F(w)G(w)|\le C e^{C|w|} H(r).
$$
特别地，只需对 $\exp(iw k\cdot e)$ 与光滑截断的积在 $k$ 上积分分部六次，多项式因子可并入指数。代回得到 (2)。$t=0$ 用再生核本身，$F(0)=0$ 直接成立。$G(0)=0$ 时，若 $m$ 不恒零，可从非零位置连续逼近。整个证明在每个实方向 $e$ 上成立，不需要取有理方向。

## 2. 球面高阶消零，微分代价只指数依赖阶数

取固定非负径向 $C^\infty$ 概率密度 $\rho$，支撑在单位球内，定义
$$
 H_0(k)=\int e^{-k\cdot u}\rho(u)du,\qquad
 \sigma(k)=\frac{H_0(2e_1)H_0(k)-H_0(e_1)H_0(2k)}
 {H_0(2e_1)-H_0(e_1)} .
$$
$H_0$ 关于半径的偶次级数系数均为正。$\sigma(0)=1$，$\sigma=0$ 于 $|k|=1$。为保证在原球内 $0\le\sigma\le1$，选 $\rho$ 支撑足够靠近零，使 $H_0(2e_1)/H_0(e_1)<4$；于是 $\sigma$ 每个正偶次的系数都严格为负。也有 $1-\sigma(k)\le C |k|^2$ 在原球内成立。写 $\sigma$ 为某个实偶光滑紧支撑有号密度 $\lambda$ 的双边 Laplace 变换，密度直接由上式两项缩放而得。

置 $p=\lceil\sqrt\ell\rceil$，$A=\exp(40\sqrt\ell)$。下文 $B_R$ 统一表示可由 $C e^{C\sqrt\ell}$ 控制的正因子。用 Fourier 符号 $\sigma(k)^p$ 定义 $T$，任意有限三角多项式 $m$ 上有
$$
 Tm(r)=\int \lambda^{*p}(u)m(r+iu)du .
$$
密度支撑于半径 $2p$，且对 $|\nu|\le4$，$\|\partial^\nu\lambda^{*p}\|_{L^1(\mathbb R^3)}\le C^p$，微分只落在一个因子上。对空间微分用 $\partial_{r_j} m(r+iu)=-i\partial_{u_j}m(r+iu)$ 并在 $u$ 上分部即可。于是由 (2)，
$$
 |z(r)\partial^\nu Tm(r)|\le B_R H(r),\qquad |\nu|\le4. \tag{4}
$$
特别地，取 $v_s=T m_s$，由上篇式 (3) 的条件界，
$$
 \|m_s-v_s\|^2\le C p E_s,\qquad
 \|\nabla v_s\|^2\le E_s,\qquad
 \|z_s v_s\|^2\le B_R E_s . \tag{5}
$$
第一式用 $0\le1-\sigma^p\le\min(1,Cp|k|^2)$。这里始终对实向量使用 (2)，结论对一般复向量由实虚部分别估计。

## 3. 局部能量测试改成严格小带宽

在本篇取空间带宽 $O(1/A)$ 的非负窗。这里给出可兼顾实空间尾和虚平移的具体构造。设 $\psi$ 为固定带宽 1 的实 Schwartz 函数，单位球上 $\psi\ge1$，$\eta$ 是支撑在单位球的实偶光滑概率密度的 Fourier 变换，$n=\lceil\ell\rceil$。在欧氏空间取
$$
 \chi(r)=\psi(r)^2\eta(r/n)^{2n}.
$$
$\chi$ 实轴上非负，带宽 4，单位球上一致下界为正，因为 $\eta(r/n)=1+O(n^{-2})$。对 $|r|>C_0 n$，取足够大的固定 $C_0$，则 $|\eta(r/n)|\le e^{-12}$。对 $|w|\le1$，还有 $|\chi(r+iw)|\le C(1+|r|)^{-8}$，因 $\eta$ 项的增长至多 $e^{2|w|}$。

令 $L_0=C_0 n A$，$a_0=A$ 或 $2L_0$，在环面上取 $\chi_y$ 为 $\chi((r-y)/a_0)$ 的周期和。充分大 $R$ 时 $10L_0<\pi R$。则
$$
 \begin{aligned}
 &\operatorname{supp}\widehat{\chi_y}\subset\{|k|\le4/a_0\},\quad
 \int\chi_y\asymp a_0^3/V,\quad
 \chi_y\ge c\ \text{在 }d(r,y)\le a_0,\\
 &|\chi_y(r+iu)|\le C(1+d(r,y)/a_0)^{-6}\quad (|u|\le4p),\\
 &\int_{d(r,y)>C_0 n a_0}\chi_y(r)dr\le C V^{-20}\int\chi_y .
 \end{aligned}\tag{6}
$$
第二行用 $4p/a_0\le1$ 及周期求和。第三行是在实轴上用 $\eta$ 的高次幂，未对复平移要求同一尾界。

对 $g_s=\partial_r^\nu v_s$，$|\nu|\le2$，定义 $I_{g,s}(y)=\int\chi_y |g_s|^2$。证明
$$
 \int |I'_{g,s}(y)|dy\le B_R\frac{a_0^3}{V}(E_s+N_s). \tag{7}
$$
如上篇式 (7)，未投影测试为 $b_y=T(-\partial_r)^\nu(\chi_y g_s)$，实际配对恰为 $\mathcal L_s(b_y)-\mathcal L_s((I-P)b_y)$，其中 $\mathcal L_s$ 是上篇式 (4) 的真实弱式。先估主项。对 $b_y$ 再微分至多两阶，将所有微分移到外层卷积密度，$g_s$ 中的微分移到内层卷积密度。每项所得的核一范数乘积至多 $C^{2p}$，被积函数为
$$
 \chi_y(r+iu)\,m_s(r+i(u+w)),\qquad |u|,|w|\le2p .
$$
所以若 $H_s^1,H_s^2$ 分别是 (2) 中对乘积 $1\cdot m_s$、$z_s\cdot m_s$ 取的正核卷积，则
$$
 (1+|z_s(r)|)\sum_{|\gamma|\le2}|\partial_r^\gamma b_y(r)|
 \le B_R(1+d(r,y)/a_0)^{-6}(H_s^1(r)+H_s^2(r)).
$$
又 $\|H_s^1\|_2\le C\sqrt{N_s}$，$\|H_s^2\|_2\le C\sqrt{E_s}$。主项对 $y$ 积分，由上篇式 (3)–(4) 的条件方差、空间分部和 Cauchy，所得上界正是 (7)。

误差只含 $1<|k|\le1+4/a_0$ 的频率，因为 $g_s$ 已保留。$\sigma$ 在单位球面消零且一阶导数在半径 2 内有界，所以
$$
 \|(I-P)b_y\|_{H^2}\le C(C/a_0)^p\|\chi_y g_s\|_2
 \le C V^{-12}\sqrt{N_s}.
$$
最后一步用 $p\log A\ge40\ell$。再以 $\|z_s\|_\infty\le C\sqrt V$ 估计误差在 $\mathcal L_s$ 中的配对，得到 (7)。特别地，此处没有把未投影局部表达式直接代替实际保留测试。

## 4. 返回真实末段

这里只列出与上篇第 4–5 节的差别，以便复核局部窗实空间尾的处理。对 $1+h\le t\le2$，取 $a_0=A$，定义
$$
 H_s(y)=I_{v,s}(y)/\int\chi_y,\qquad D_t(y)=\int_{t-h}^t|H_s'(y)|ds ,
$$
$$
 B_t(y)=\sup_{s\in[t-h,t]}\sup_{d(r,y),d(u,y)\le L_0}|v_s(r)-v_s(u)|^2 .
$$
在大球半径 $2L_0$ 上减去球平均，仍由局部 Sobolev–Poincaré、单位球嵌入和 (6) 的核心下界，用 $a_0=2L_0$ 的 $1\le|\nu|\le2$ 导数局部能量控制 $B_t(y)$。由 (7) 得
$$
 \int_{1+h}^2\!\int (D_t+B_t)dy\,dt
 \le B_R\mathcal D+h B_R(\mathcal D+\mathcal N). \tag{8}
$$
$L_0^3$ 被吸收进 $B_R$。对 $s\in[t-h,t]$，$d(r,y)\le L_0$，用 (6) 和 $\|v_s\|_\infty^2\le C V N_s$ 有
$$
 |v_t(y)|^2\le C(H_t(y)+B_t(y)),\qquad
 H_s(y)\le 2|v_s(r)|^2+2B_t(y)+C V^{-19}N_s.
$$
前式只用核心下界和质量，后式把尾部单列。真实共同度量使 $J(s)=e^{2\beta s}E\|U_s\|_G^2$ 不减，因此 $N_s\le C N_t$。这给上篇式 (11) 增加的唯一余项是 $C V^{-19}N_t$。

最后 $Q_h\le10^{-3}$ 仍用末段热噪声，另一类位置用 $[t-h,t]$ 和 $d(r,y)\le L_0$ 中的局域 $z_s^2$ 质量作归一化平均。由 (5)、(8) 以及上篇的时空积分，得
$$
 h\int_{1+h}^2 N_tdt
 \le C\mathcal D+h B_R\mathcal D+h^2 B_R(\mathcal D+\mathcal N)
       +C h V^{-19}\int_{1+h}^2 N_tdt .
$$
取 $h=c_1 e^{-C_1\sqrt\ell}$ 即可吸收。由 $J'(s)\ge c_0 E_s$，先对每个初态得到 $J(2)\ge(1+c_2h)J(1)$，再按真稳态混合，得到 (1)。有限有界 $R$ 区间、复向量与一般终态的推广同上篇。

本篇证明只使用真实尖球动力学。虚平移、正随机半径的分布和卷积密度均为证明中的确定性积分工具，未生成任何物理样本，也不涉及确认集。
