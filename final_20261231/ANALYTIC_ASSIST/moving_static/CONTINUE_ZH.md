# 从条件估计跨到体积无关的固定质量区间

考虑原 M1，零外场，物理驱动 $a=.18\sqrt3$，$\beta=-\tau\in[0,.234]$。取实正交 Fourier 坐标，空间积分为单位 Haar 平均，$V=R^3$，$D=1/V$，$K=-\Delta$，$P$ 为半径 1 物理尖球。设
$$
 b(x)=-9Kx+\beta x-Px^3/18+aP|\nabla x|^2,\qquad
 dX=b(X)\,dt+\sqrt{2D}\,dW.
$$
$\partial$ 代表场坐标微分，$\nabla$ 代表物理空间微分。下文 $\|\cdot\|$ 在场坐标中为欧氏范数。以 $\mu=\mu_{R,\beta}$ 为稳态，$E$ 为其期望，定义最优常数
$$
 C(R,\beta)=
 \sup_f\frac{\operatorname{Ent}_\mu f^2}{4D E\|\partial f\|^2},\qquad
 \operatorname{Ent}_\mu h=E[h\log h]-(Eh)\log(Eh).
$$
上确界取非恒定实 Sobolev 函数。等价地，$\operatorname{Ent}_\mu g\le C D E(\|\partial g\|^2/g)$，在零点用 $g=f^2$ 的平方根形式。允许取紧支光滑测试，或取有界、光滑、有正下界且在紧集外恒定的密度 $g$。确实，前者可由截断、局部磨光逼近并用熵下半连续性，后者再取 $g=f^2+\epsilon$ 及归一化即可。

**命题。** 每个固定有限盒的 $C(R,\beta)$ 有限，并且关于 $\beta$ 连续。若不存在
$$
 R_j\to\infty,\qquad C(R_j,\beta_j)\to\infty,\qquad
 0\le\beta_j\le.234,\qquad \beta_j C(R_j,\beta_j)\le1/4,          \tag{1}
$$
则有 $R_0,M<\infty$ 和固定 $\beta_*>0$，使
$$
 C(R,\beta)\le M\quad(R\ge R_0,\quad 0\le\beta\le\beta_*).
$$
前半部分的估计均可依赖盒长。后半部分的体积一致性只使用 (1) 的排除和连续性。

## 1. 有限盒的稳态与参数连续性

固定 $R$，坐标维数为 $N$。由 $2\int x|\nabla x|^2=\int x^2 Kx$ 和 $\|Kx\|\le\|\nabla x\|$，
$$
 \langle x,b(x)\rangle
 \le .234\|x\|^2-(9-9a^2/4)\|\nabla x\|^2-\tfrac1{36}\int x^4
 \le .234\|x\|^2-\|x\|^4/36 .
$$
因此解不爆炸，时间平均律紧，存在稳态。对每个固定 $k>0$，生成元 $\mathcal L=b\cdot\partial+D\Delta_x$ 满足
$\mathcal L e^{k\|x\|^2}\le A_k-e^{k\|x\|^2}$，$A_k$ 可对本盒全部 $\beta$ 统一选取。对指数函数先施以递增凹截断，截断在低值处的斜率为 1，在高值处恒定，积分后令截断趋于无穷，即得 $E e^{k\|x\|^2}\le A_k$。正时间转移律均等价于 Lebesgue 测度，因可逐球停止，用有界漂移的 Girsanov 变换比较 Brownian 路径，再取球的并。若有两个不同稳态，其差的 Jordan 正负部分经转移后有重叠，必严格缩小总变差，故稳态唯一。对参数收敛列，先在有界球用同步解的连续依赖，再用径向不等式控制紧集初态的有限时出球概率，得半群在紧集对有界连续测试的收敛。利用稳态紧性和唯一性可得稳态弱收敛。

还需要密度在紧集的一致收敛。写 $p$ 为稳态密度，从 $D\Delta_x p=\operatorname{div}(bp)$ 得到对光滑紧支 $\chi$
$$
 (1-\Delta_x)(\chi p)
 =(\chi+\Delta_x\chi+D^{-1}b\cdot\partial\chi)p
 -\operatorname{div}\big[(2\partial\chi+D^{-1}\chi b)p\big].
$$
概率测度在 $H^{-m}(\mathbb R^N)$ 中一致有界，取整数 $m>N/2$ 即可。上式右边先放一个较大支撑的截断，光滑乘法在整数阶 Sobolev 空间有界，$(1-\Delta_x)^{-1}$ 提升两阶，故每回缩小截断支撑可多得一阶局部界。迭代和 Sobolev 嵌入给任意阶局部光滑界。密度严格正可由球内漂移 $-b$ 的扩散 $Y$ 验证。停在出球时，$p(Y_t)\exp(-\int_0^t\operatorname{div} b(Y_s)\,ds)$ 是非负鞅。若球内从一点起值为零，球内转移的满支撑和连续性迫使 $p$ 在整球为零，矛盾。因此随 $\beta_j\to\beta$，由紧性、弱收敛及密度唯一性，$p_j\to p$ 在紧集一致，且在每个紧集具有共同正下界。

## 2. 任意小导数系数的有缺陷熵界

对每个 $\epsilon>0$，存在只依赖于 $R,\epsilon$ 的 $B_\epsilon<\infty$，使
$$
 \operatorname{Ent}_\mu f^2\le \epsilon E\|\partial f\|^2+B_\epsilon E f^2.   \tag{2}
$$
以下给出非平衡漂移下的证明。固定有限维时存在共同单边 Lipschitz 上界 $L_R\ge0$。确实，$\|xh\|\ge c_R\|x\|\|h\|$，因两个非零实三角多项式的乘积不恒为零，可用单位球面的紧性。故 $\langle h,Db(x)h\rangle$ 中的 $-\|xh\|^2/6$ 可支付至多线性于 $\|x\|$ 的主动项。

以 $P_t$ 表示标量半群。对固定 $t>0$，从 $x,y$ 同噪声驱动 $U,Z$，在 $Z$ 漂移上加 $(U_s-Z_s)/(t-s)$。距离至多 $e^{L_R s}(1-s/t)\|x-y\|$，在 $t$ 时刻两解重合，额外漂移的能量至多 $e^{2L_R t}\|x-y\|^2/t$。Girsanov 变换撤掉控制，以逆密度二矩和 Cauchy 得
$$
 |P_t f(x)|^2\le P_t f^2(y)
 \exp\big(e^{2L_R t}\|x-y\|^2/(2Dt)\big).
$$
若 $E f^2=1$，则存在固定半径球内的 $y$ 满足 $P_t f^2(y)\le2$，因为该球的稳态质量可统一取大于 $1/2$。以第 1 节任意高斯尾积分，得 $\|P_t\|_{2\to4}\le M_t<\infty$，对 $\beta$ 一致。与 $1\to1$ 收缩插值，在 $1/p=1-\theta/2$、$1/q=1-3\theta/4$ 时有 $\|P_t\|_{p\to q}\le M_t^\theta$。在 $\theta=0$ 求右导数，得
$$
 \operatorname{Ent}_\mu(P_t f^2)
 \le \tfrac23\operatorname{Ent}_\mu f^2+\tfrac43\log M_t\, E f^2 .
$$

另一方面，对固定初态，终态随 Cameron–Martin 位移的 Lipschitz 常数不超过 $\sqrt{2Dt}\,e^{L_R t}$，由同噪差不等式直接积分。高斯对数 Sobolev 不等式给
$$
 P_t(f^2\log f^2)-(P_t f^2)\log(P_t f^2)
 \le 4Dt e^{2L_R t} P_t\|\partial f\|^2 .
$$
可先把 Brownian 路径换成分段线性插值，对归一化独立增量用有限维高斯不等式，位移常数相同。加性噪声下路径一致收敛蕴含终值收敛，可沿真实路径在有限球上局部化。对光滑紧支测试取极限即可。积分并与前式合并，导数系数为 $12Dt e^{2L_R t}$，选择足够小的 $t$ 即得 (2)。

## 3. 熵紧性与最优常数

设 $\beta_j\to\beta$，用 $E_j$ 表示对应稳态期望。若
$$
 \sup_j E_j(f_j^2+\|\partial f_j\|^2)<\infty,
$$
则存在子列和 $f$，使一、二阶矩及 $E_j[f_j^2\log f_j^2]$ 收敛到 $f$ 在极限稳态下的相应量，并且导数能量下半连续。局部部分由密度收敛、局部 $H^1$ 弱紧性和有界球上 $L^{2+\delta}$ 紧嵌入得到，$\delta>0$ 可取足够小。为处理尾部，由 (2) 的熵上界和
$$
 E_j[f_j^2\mathbf1_A]\log(1/\mu_j(A))
 \le \operatorname{Ent}_{\mu_j}(f_j^2)+(\log2)E_j f_j^2
$$
可知二阶矩在大球外一致小。该式直接由熵变分式代入 $\mathbf1_A\log(1/\mu_j(A))$ 得到。取截断 $\chi_M$ 在半径 $M$ 内为零，在 $2M$ 外为 1，导数一致有界。对 $\chi_M f_j$ 用 (2)，其二阶矩一致趋零，导数能量一致有界，且 $s\log s\ge-1/e$。先令 $M\to\infty$，再令 $\epsilon\downarrow0$，可知 $E_j[|f_j^2\log f_j^2|\mathbf1_{\|x\|>2M}]$ 一致趋零。

由此得到本盒对所有 $\beta$ 一致的 Poincaré 常数。否则取均值零、二阶矩 1、导数能量趋零的序列，极限为常数，和矩收敛矛盾。

为控制趋向常数的测试，令 $f_j\ge0$，$E_j f_j^2=1$，$s_j^2=E_j\|\partial f_j\|^2\to0$ 且 $s_j>0$。记 $m_j=E_j f_j$ 及 $k_j=(f_j-m_j)/s_j$。Poincaré 给 $E_j k_j^2=O(1)$，且 $m_j^2=1-s_j^2 E_j k_j^2$。此时
$$
 \operatorname{Ent}_{\mu_j} f_j^2=2s_j^2 E_j k_j^2+o(s_j^2).            \tag{3}
$$
确实，对 $F(z)=z^2\log z^2$，从 $m_j$ 展开到一次，余项除以 $s_j^2$ 在有界 $k_j$ 上为 $3k_j^2+o(1)$，在全域由 $C k_j^2(1+\log^+ k_j^2)$ 控制。后者由上面的局部紧嵌入和尾部估计一致可积。再用 $F(m_j)=-s_j^2 E_j k_j^2+o(s_j^2)$ 得 (3)。

任取参数收敛列和熵比值具有固定正下界的测试列，取绝对值并令 $E_j f_j^2=1$。由 (2) 选足够小的 $\epsilon$ 得导数能量有界。若其子列收敛到严格正数，则熵紧性给比值有界，且上极限至多 $C(R,\beta)$，极限函数为常数时比值趋零。若导数能量趋零，则 (3) 给比值有界，且沿子列 $k_j$ 收敛到均值零的 $k$，$E\|\partial k\|^2\le1$。对极限稳态测试 $1+\delta k$ 并令 $\delta\to0$，或先作有界截断再取极限，得 $E k^2\le2D C(R,\beta)$。故此时比值上极限同样至多 $C(R,\beta)$。

先对常参数列使用上述有界性，得到每个 $C(R,\beta)$ 有限。再对趋近最优值的测试列应用上极限结论，得到上半连续性。下半连续性由任意固定光滑紧支测试的比值连续和取上确界立得。

## 4. 跨越

若不存在 (1)，则存在 $M\ge1$ 和 $R_0<\infty$，使所有 $R\ge R_0$ 且 $\beta C(R,\beta)\le1/4$ 的参数点满足 $C(R,\beta)\le M$。否则依次取 $R\ge j$ 和 $C>j$ 就得到 (1)。

令 $\beta_*=\min(.234,1/(8M))$。对每个 $R\ge R_0$，连续函数 $\beta C(R,\beta)$ 从零出发。若在 $[0,\beta_*]$ 达到 $1/4$，该点又必须满足 $C(R,\beta)\le M$，故其乘积至多 $1/8$，矛盾。于是整个固定小窗都有 $C(R,\beta)\le M$。

这一步没有估出 $M$，也没有给出 $\beta_*$ 覆盖 $.15625$ 或 $.234$ 的依据。它以排除 (1) 为前提，无需任何物理积分或确认集数据。
