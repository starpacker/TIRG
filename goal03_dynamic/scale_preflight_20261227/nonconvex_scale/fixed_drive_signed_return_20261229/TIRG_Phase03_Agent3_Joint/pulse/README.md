# D-B02 · 临时观测的总信息费和两个高斯参照

本篇证明 [公共低历史比较](../mean/README.md) 的输入 (3)–(5)，特别包括**整个起始段**的编码费用。全程只有原来的主动 SDE 在产生物理数据。编码只在证明中扩大条件信息，最后由公共比较消去。以下均为有限 $R$，常数对足够大的 $R$ 一致。

## 1. 命题与起点

沿用同一文的快时间、实正交坐标、壳、质量窗、$f,g,A,D_x,\psi_x$ 和收缩不等式 (1)。空间微分另写 $\nabla_*=\nabla/R$。真实 $X=L+H$ 的两块漂移是下式的正交投影
$$
 b(X)=-(9(-\Delta)/R^2+\tilde r)X-\Pi X^3/(18R)
       +9\tilde g\,\Pi|\nabla_* X|^2/\sqrt R ,
 \qquad \tilde g=\pm .02\sqrt{3}.
$$
设 $\ell=\log(eR)$，$\lesssim_*$ 允许任意固定对数幂。取任意路径权 $0\le W\le1$，$E W\ge e^{-C\ell^2}$，$dQ=W\,d\mathbb P/EW$（可先平均外部随机性）。在长 $2T$ 的区间 $[0,2T]$ 上，$T=\ell^2$ 或固定正倍数，取以下确定性编码及一对代理 $z,h$。它们均适应低路径加已收到的码。令 $\hat\pi$ 为这个信息下的真实 $Q$ 后验，$\beta$ 为该信息下 $L$ 的实际快漂移，记
$$
 \Gamma_y=N(y,P/R^2),\quad D_y^{\rm KL}=\mathcal D(\hat\pi\|\Gamma_y).
$$
结论为
$$
\begin{split}
 H_Q(\mathrm{全部码}) &\lesssim_*R,\\
 \sup_{T\le t\le2T} E_Q[1_{\rm live}(D_z^{\rm KL}+D_h^{\rm KL})] &\lesssim_*R,\\
 E_Q\int_T^{2T}1_{\rm live}\Big(
 |\beta-g(z)|^2+|\beta-g(z)-D_z(h-z)|^2+|\beta-\pi g|^2\Big)dt&\lesssim_*R^{-1}.
\end{split}                                                    \tag{P}
$$
$\pi$ 始终是原律原低历史后验。终止例外的概率小于任意负幂，区域外的代理可重置。实际用到的低历史和原场积分的固定幂矩在原律下至多多项式。下述例外甚至在乘以 $\exp(C'\ell^2)$ 后仍小于任意负幂。

在原全过滤上，改测度后额外漂移为 $\sqrt2 u/R$，$E_Q\int |u|^2\le 2\log(1/EW)$。这是对密度鞅作对数 Itô 与 Brownian 表示，先停在上下正界内，初始信息的 KL 非负。也适用于起点之前一小段。原场在此时间窗有
$$
 \mathbb P\{\sup |X|>C_0\sqrt R\}\le C e^{-cR^3},\qquad
 E_Q\int\|X/\sqrt R\|_4^4dt\lesssim_*1 .                         \tag{1}
$$
确实写 $Z=|X|^2/R$，则原漂移上界 $C-c\|X/\sqrt R\|_4^4$，变差率 $8Z/R^3$。主动项分部积分后用
$9|\tilde g|\,\|\psi\|_4^2\|\nabla_*\psi\|_2/2$ 控制内积，利用 $\|\Delta\psi/R^2\|\le\|\nabla_*\psi\|$，可吸收进动能和四次势。故 $e^{\epsilon R^3 Z}$ 在大常数球外的漂移至多其负值，在球内至多 $e^{C R^3}$。用递增凹截断取平稳平均再停在更大的球即得尾界。倾斜额外项对 $Z$ 的贡献用 $C Z+C|u|^2/R^3$ 控制。由上轮 [中心矩](../../TIRG_Phase03_Agent3_Current/critical/gain.md) 第 2 节，初始 $E_Q|H-m|^2\le C$。可直接取 $p=2\lceil R^2\rceil$ 用 Hölder 转移无条件 $p$ 矩。

初始 $P=I$，$z=h=m$，其中 $m$ 按原低历史计算。两个 KL 的期望均 $\lesssim_* R^2$。为核对这一点，给出 $-\delta$ 时的全部历史，$\delta=R^{-40}$，在接下来一小段以无漂移全 Brownian 为参照，保持该段初始历史的 $Q$ 分布。路径 KL 至多
$C R^2 E_Q\int_{-\delta}^0|b|^2+C E_Q\int|u|^2\lesssim_* 1$
（此处及下文星号表示同一个对数幂约定）。用 (1) 和带限 $\|X\|_\infty\le C R^{3/2}|X|$ 即可，有限能量的熵上界也可先停漂移再用下半连续。给定初始历史与低路径，参照的高端点密度至多 $(R^2/(4\pi\delta))^{n/2}$。链式法则、删去初始高历史的凸性和 $\Gamma_m$ 的交叉熵故给上界
$C n\log R+C R^2 E_Q|H-m|^2+O(\ell^2)$，其中 $n\le C R^2$。这一步没有假设初始高斯性。


## 2. 两套参照与条件熵

设 $A=A_z,\ D=D_z,\ K=PD^\top$。在两次消息间
$$
\begin{split}
 P'&=AP+PA^\top+2I-KK^\top/2,\\
 dy&=[f(z)+A(y-z)]dt+\tfrac12 K[dL-(g(z)+D(y-z))dt],
                    \qquad y=z,h .
\end{split}                                                       \tag{2}
$$
脉冲时只有 $z$ 跳，$P,h$ 均连续。记 $S=P^{-1}$。由 $A$ 的耗散，$0<P\le C_P I$，且
$S'=-SA-A^\top S-2S^2+D^\top D/2$。在 $\|A\|+\|D\|\le C R^4$ 的区间上，最大特征值给 $S\le C R^4 I$。下文在低信息可测的越界时停止，见第 5 节。

令 $e=H-z$，$N=b(X)-b(L+z)-(Ae,De)$，按高、低次序排列。记 $\delta_y=\beta-g(z)-D(y-z)$。对每一个 $y$ 都有连续段上的期望不等式
$$
 d E_Q D_y^{\rm KL}\le E_Q\left[
 -c_1 D_y^{\rm KL}-\tfrac{R^2}4|\delta_y|^2
 +C R^2 |N|^2+C|u|^2\right]dt .                                 \tag{3}
$$
这里及以下的微分指积分形式，若停止则只保留存活时段，丢弃停止时的非负势。在低路径加历史消息下，真实高密度为 $p$，参照为 $q$。令 $\sigma=\sqrt2/R$，真实两块漂移（包括控制）再给定当前 $H=x$ 取条件均值，记 $b_1(x),b_2(x)$。参照漂移 $r_i(x)$ 是在 $z$ 处的仿射线性化。真实密度的弱方程为
$$
 dp=(-\operatorname{div}(p b_1)+R^{-2}\Delta p)dt
     +p(b_2-\beta)\cdot(dL-\beta dt)/\sigma^2 .
$$


可对光滑测试函数投影并和任意低创新积分取括号得到。低路径相对 Brownian 路径有有限熵，给定段首信息可用局部换测度得到创新表示，独立的高噪声无直接括号。参照密度由 (2) 直接代入同式，将 $b_i,\beta$ 换成 $r_i,\bar r_2=\int q r_2$，使用同一条 $dL$。因此相对熵的漂移为
$$
 -R^{-2} I(p\|q)+\int p(b_1-r_1)\cdot\nabla\log(p/q)
 +\tfrac{R^2}4\left(\int p|b_2-r_2|^2-|\beta-\bar r_2|^2\right).
$$
末项来自两密度随机项之差的平方，以及参照创新中 $\beta-\bar r_2$ 的漂移。Young 后保留一半 Fisher，$\Gamma_y$ 的高斯对数 Sobolev 给 $I\ge 2R^2 D_y^{\rm KL}/C_P$。两个参照的 $r_i$ 相同，所以误差都由同一 $N$ 和控制定价。

为明确弱密度步骤，可将真实条件测度在高变量与独立 $N(0,\epsilon I)$ 卷积。弱方程保持该形式，漂移改为给定加噪高点取条件均值。参照仿射漂移多出的误差二范平方至多 $\epsilon E_Q(\|A\|_{\rm HS}^2+\|D\|_{\rm HS}^2)$，先在固定盒让它趋零。卷积后可直接对 $p\log(p/q)$ 作 Itô，先用空间截断并局部化条件矩、参照参数和控制能量。卷积密度由条件二矩及 Jensen 给出对数下界 $-C_\epsilon(1+|x|^2)$，空间 Fisher 有限。截断边项由矩和 Cauchy 消掉，漂移中只需控制的二次能量。起点卷积熵不增（指 $\int p\log p$），对参照交叉熵的增量为 $\epsilon R^2\operatorname{tr}S/2$，末端用下半连续。保留的负项移至左侧用 Fatou。该推导也给有界停时形式。有限码后条件密度由条件化得到，熵增在下一节单算。


## 3. 同时控制误差与似然

只在末段付 KL 不能保证老码的总费用。取
$$
 a(t)=e^{-\omega t}+\ell^{16}/R,\quad
 U(t)^2=R a(t)/\ell^{12},\qquad 0<\omega<c_1/2.
$$
令 $F=A-KD/2$，$W_s=(I-sP)^{-1}$，取足够小的常数 $s_*>0$ 使 $s_* C_P\le1/2$ 且 $2s_*<c$（$c$ 为壳收缩常数）。取 $j=\lceil 40\ell\rceil$，$\mathcal S$ 为 $[s_*/j^2,s_*]$ 上 $j+1$ 个 Chebyshev 极值节点。记
$$
 B=S+\ell^{-4}\sum_{s\in\mathcal S}W_s,\qquad
 \mathcal V=\frac{D_z^{\rm KL}+D_h^{\rm KL}}{R^2 a}+e^\top B e .
$$
此处 $\mathcal V$ 只在期望意义下相加。对 $S$ 和 $v=W_s e$，由 (2)
$$
\begin{split}
 e^\top(S'+SF+F^\top S)e&=-2|Se|^2-|De|^2/2,\\
 e^\top(W_s'+W_sF+F^\top W_s)e
 &=2v^\top A v+2s|v|^2-s|K^\top v|^2/2-v^\top KDe .
\end{split}                                                       \tag{4}
$$
第二行最后一项由 $s|K^\top v|^2/4+|De|^2/s$ 支付，$\ell^{-4}\sum 1/s=O(1/\ell)$。误差过程漂移为 $Fe+n_H-Kn_L/2$，$n=N+\sqrt2 u/R$。利用 $K^\top S=D$，把与 $n$ 的交叉配进 (4) 剩余负项，得到
$$
 \operatorname{drift}(e^\top Be)
 \le -c'\left(|Se|^2+|De|^2+\ell^{-4}\sum_s\|\psi_z W_s e\|_2^2\right)
       +C|n|^2+\frac{2}{R^2}\operatorname{tr}B(I+KK^\top/4).      \tag{5}
$$
每个 $s$ 所需的正代价为 $C(1+1/s)|n|^2$，随 $\ell^{-4}$ 相加仍有界。为还原空间权，$W_s$ 的 Neumann 多项式截到 $j$，误差至多 $2^{-j}$。在 $s=0$ 外推的 Lagrange 系数绝对值和是
$|T_j(-(1+j^{-2})/(1-j^{-2}))|\le C$，因在区间左外系数交替，$T_j$ 为第一类 Chebyshev 多项式。乘上 $\psi_z$ 只损至多 $C R^2$（停止前），故
$$
 \|\psi_z e\|_2^2\le C\sum_s\|\psi_z W_s e\|_2^2+R^{-10}|e|^2 .
$$
只要 $\|e\|_\infty+\sum_i\|\nabla_{*,i}e\|_\infty\le C U$，
$$
 |N|^2\le C\frac{U^2}R\big(\|\psi_z e\|_2^2+|e|^2\big).           \tag{6}
$$
这是对投影前 $-\psi_z e^2/(6\sqrt R)-e^3/(18R)+9\tilde g|\nabla_* e|^2/\sqrt R$ 的直接估计，使用 $U^2/R\le1$。故 (3) 除以 $R^2a$ 后连同 (5) 的所有 $N$ 费用都可吸收。$a^{-1}$ 导数由 (3) 支付。控制费用至多 $C E_Q\int |u|^2/(R^2a)$。

最后，$B\le S+C I$ 且 $\operatorname{tr}(SKK^\top)\le C\|D\|_{\rm HS}^2$。对整壳求平方和有
$$
 \|A\|_{\rm HS}^2+\|D\|_{\rm HS}^2
 \le C R^2(1+\|\psi_z\|_4^4+\|\nabla_*\psi_z\|_2^2).
$$
由 (1)、(6) 的适用条件及第 5 节例外，右侧的期望积分 $\lesssim_*R^2$。用
$(\log\det P)'=2\operatorname{tr}A+2\operatorname{tr}S-\operatorname{tr}(PD^\top D)/2$
和末端 $\log\det P\le n\log C_P$ 即得 (5) 的噪声项积分 $\lesssim_*1$。$P$ 在脉冲时连续，故没有重复的端点费用。


## 4. 离散消息与支付

在 $[0,2T]$ 取含零点、步长至多 $R^{-80}$ 的均匀网格，网格数至多 $R^{82}$。在环面上取 $O(R^3)$ 个等距点，细到对任一带限函数有 $\|v\|_\infty\le2\max |v(x_i)|$，由一维三角 Bernstein 逐坐标即可。在每个时刻依次测试 $e,\nabla_{*,i}e$ 在这些点的两种符号。其在壳上的线性泛函记 $\lambda$，均有 $|\lambda|\le C_wR$。若 $\lambda^\top e>U$，取固定顺序的第一个，发送该编号并跳
$$
 v=\alpha U\lambda/R^2,\qquad d=(S+2aB)^{-1}v,\qquad z\gets z+d .
$$
其余量 $P,h$ 不跳。重复到没有超限。$\alpha>0$ 固定足够小。令 $J=S+2aB$，则
$$
 -e^\top Jd+d^\top Jd/2
 \le -\alpha U^2/R^2+C_P\alpha^2 C_w^2 U^2/(2R^2)
 \le -c U^2/R^2 .                                               \tag{7}
$$
因此单次网格内 $e^\top Je$ 逐次下降。执行前限定 $|X|,|z|\le C\sqrt R$，两者超限则终止（若需看高场，用一个终止符）。由 $S$ 上界，起始 $e^\top Je\le C R^5$，故至多 $R^{10}$ 步，期间也只有多项式大小。完成后 $|z|\le |H|+2U$。

令 $n_j$ 为本次步数，$b_j$ 为终止符指标。整串消息给定先前码的条件熵上界为
$$
 C R^{-100}+C\ell E_Q[n_j+b_j]
$$
（写成平均熵）。例如以概率 $1-2R^{-100}$ 结束空串，以 $R^{-100}$ 给终止符，余下质量按 $2^{-n}$ 分到正长度再均分编号串，用交叉熵即可。即使先前低路径不提供给解码者，该上界仍成立。对两份 KL，消息条件化本身增加的平均 KL 分别至多该熵，即条件互信息。$z$ 的高斯交叉熵另有改变。恰与 $e^\top Be$ 的变化相加后，每步对 $\mathcal V$ 贡献 (7) 除以 $a$，至多 $-c/(R\ell^{12})$。$h$ 不跳，无交叉熵改变。整串只需一次条件化，因为跳的总改变量可逐步望远镜相加。终止后可丢掉两份非负势。


由于 $R^2a\ge R\ell^{16}$，条件熵中的步数费用被负项吸收。终止最多一次。积分 (3)–(6)，对任意固定终点（含网格两侧）得
$$
 E_Q[1_{\rm live}\mathcal V]
 +\frac{c}{R\ell^{12}}\sum_{j\ {\rm 已执行}} E_Q n_j
 +c E_Q\int_{\rm live}\frac{|\delta_z|^2+|\delta_h|^2}{a}\,dt
 \lesssim_*1.                                                     \tag{8}
$$
因此**整个时段**的码熵 $\lesssim_*R$。在后半段 $a\le 2\ell^{16}/R$，(P) 的前两行和第三行前两项得到证明。

给定整串码后的 $Q$ 低路径（含时段开始前的低历史）相对原低历史律的平均 KL 至多 $\mathcal D(Q\|\mathbb P)+H_Q(\mathrm{全部码})$，按链式法则和数据处理。原律低漂移为 $\pi g$，其创新为低过滤的 Brownian。平均熵从下控制漂移差平方积分乘 $R^2/4$，这也直接由对原创新的有界可预测指数鞅测试、再截断优化得到。再把整串码缩为当下已知码，漂移作可预测投影，用 Jensen 即给 (P) 最后一项。提前知道未来码的低路径不用于 (3)。

## 5. 停止与网格间隔

在各网格以 $|X|>C_0\sqrt R$ 为终止消息，$|L|$ 或 $|z|$ 连续达到 $4C_0\sqrt R$ 时按已知信息停止（初值另查）。网格内多步跳合并为一次后再查连续阈值。两种停止都对收码方可见，以后码为空。停止前 $\|A\|+\|D\|\le CR^4$、$|f(z)|+|g(z)|\le CR^5$ 由 Bernstein 直接得出。$h-z$ 在脉冲间满足 $q'=Fq$，(4) 首行使 $q^\top S q$ 不增，脉冲次数及大小上界给停止前 $|h|$ 的确定多项式界。


只为估计例外概率，回到原律，在 $|X|$ 也达到 $2C_0\sqrt R$ 时截停增量。此时 $X,z$ 各分量的漂移、扩散行范均小于 $R^{12}$，网格间隔小于等于 $R^{-80}$。分量指数鞅最大不等式及并集界给每个间隔两向量的欧氏振荡小于 $R^{-4}$，例外概率至多 $C e^{-cR^3}$。结合 (1) 和初始 $m$ 的 Jensen 尾界，真正的停止概率同样小。$U$ 在一个间隔内比值不超过 2。故除上述例外，(6) 的适用条件由网格保证，且每个网格前后的值可分别处理。这个全场事件**不用于条件化或提前停止滤波**。实际积分里 (6) 失败所需额外费用由停止前 $z$ 界、$|X|$ 的径向矩和 Cauchy 支付，乘上 $1/EW$ 仍小于任意负幂。由此证明 (8) 和 (P)，没有使用未来信息选择低频创新漂移。


最后明确 [公共比较式 (17)](../mean/README.md) 所需的未条件化界。在后半窗 $U\le\sqrt2\ell^2$。存活且网格良好时 $|e|\le CU,\ |\psi_z|\le C$，因此 (6) 给 $|N|^2\le C U^4/R$。用上述坏集估计和控制能量即得
$$
 E_Q\int_T^{2T}1_{\rm live}|N+\sqrt2u/R|^2dt\lesssim_*R^{-1}.
$$
这一步先估真实路径，再用 Jensen 得条件误差界。
