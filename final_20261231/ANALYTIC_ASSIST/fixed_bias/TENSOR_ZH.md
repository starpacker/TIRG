# 原 M1 全阶张量能量与真响应的整函数延拓

原三维 M1，$a=.18\sqrt3$，$\beta=-\tau\in[0,.234]$，零外场，尖球不变。$V=R^3$，$D=1/V$，$K=-\Delta$，N 为实保留模数。以下取充分大的 R 使 $n=N/V\le5$。$\partial$ 是实保留场坐标微分，$\nabla$ 是空间微分，空间范数取单位 Haar 平均。令 $f(X)=\langle e,X\rangle$，e 可为任意单位保留方向，包括零模。

## 1. 统一结果

同时考虑两种真响应，记 $\mathcal N^2=E_\mu\|u\|^2$。

* 时间向量 $u(X)=(\partial P_t f(X))_{t\ge0}$，范数含 $dt$，$\mathcal N^2=V\operatorname{Var}_\mu(f)/2$。
* 静态向量 $u(X)=\partial(-L)^{-1}(f-E f)$，先在固定盒积分。此时 $\mathcal N$ 为 [CURRENT_MEMORY_ZH](CURRENT_MEMORY_ZH.md) 的静态范数。

对每个整数 $j\ge0$，
$$
 \boxed{
 \frac{D^j}{\mathcal N^2}E_\mu\left(
 \|\partial^j u\|_{\rm HS}^2+\|X\partial^j u\|_{\rm HS}^2+
 \|(\nabla X)\partial^j u\|_{\rm HS}^2\right)
 \le 20000\cdot300^j(j!)^{3/2}.}                             \tag{1}
$$
这里乘法作用在 u 的空间输出位置，**没有先作投影**。具体如 $\|X\partial u\|_{\rm HS}^2=\sum_i\int X(y)^2|\partial_i u(y)|^2dy$。由于梯度张量对称，也可把场乘子放在任意一个张量指标上。未要求 $X$ 在单点有任意阶矩。

一个直接后果是对原响应的**任意场方向解析延拓**。在每个固定盒，u 有整个复化场空间上的整函数版本，且对任意 $B\ge0$，
$$
 E_\mu\sup_{\|v\|\le B}\left(
 \|u(X+\sqrt D\,v)\|^2+
 \|X u(X+\sqrt D\,v)\|^2+
 \|(\nabla X)u(X+\sqrt D\,v)\|^2\right)
 \le C e^{CB^4}\mathcal N^2.                                  \tag{2}
$$
允许 v 在看见 X 后选择，是场坐标位移。未声称把漂移的外力参数改动后也有同样的整函数界。

## 2. 张量微分方程与真实共同度量

实际漂移为 $b=-9KX+\beta X-PX^3/18+aP|\nabla X|^2$，
$L=D\Delta_X+b\cdot\partial$。对每个 v 定义
$$
 G=I-.15K,\qquad g=.85,\qquad \|v\|_G^2=\langle v,Gv\rangle.
$$
共同度量给逐状态不等式
$$
 -\langle v,Db\,Gv\rangle\ge
 -\beta\|v\|_G^2+\tfrac1{15}\|Xv\|^2+\tfrac1{120}\|v\nabla X\|^2.   \tag{3}
$$
如 [双壳证明](TWO_BAND_WARD_ZH.md) 第 2 节，先用 $\langle Kv,X^2v\rangle=\|\nabla(Xv)\|^2-\|v\nabla X\|^2$ 及乘积带宽 2，再以 $.10\|v\nabla X\|^2/6+6a^2\|\nabla Gv\|^2/.10$ 支付主动项。剩余梯度项系数 $9-6a^2/.10>0$。

写 $T_j=\partial^j P_t f$，$j\ge1$，定义 $|T_j|_G$ 为各指标都作用 $G^{1/2}$ 后的 Hilbert–Schmidt 范数。令 $\mathcal Q_j(T_j)$、$\mathcal R_j(T_j)$ 分别为其余 $j-1$ 个指标施加 $G^{1/2}$，第一个指标在空间乘 X 或 $\nabla X$ 后所取的范数平方。$T_j$ 对所有指标对称，故可任取一个指标。按真实生成元的 Leibniz 法则，
$$
 \partial_t T_j=LT_j+\sum_{i=1}^j(Db^*)_i T_j+F_j .            \tag{4}
$$
$F_j$ 由 $\binom j2$ 个二阶漂移导数与 $T_{j-1}$ 的缩并及 $\binom j3$ 个三阶漂移导数与 $T_{j-2}$ 的缩并组成。更明确地，每个二指标集合 $\{r,s\}$ 的一项是在 $T_{j-1}$ 一个槽放 $b''[h_r,h_s]$，其余槽依次放未用的 $h_i$，三指标项同理。超过三阶再无漂移项。

对任一实向量 v，二阶与三阶施力张量满足
$$
\begin{aligned}
 D\|\langle v,b''\rangle\|_{\rm HS}^2
 &\le 2n\|Xv\|^2/9+8a^2 n\|v\|^2
 \le 2\|Xv\|^2+5\|v\|_G^2,\\
 D^2\|\langle v,b'''\rangle\|_{\rm HS}^2
 &\le n^2\|v\|^2/9\le4\|v\|_G^2 .
\end{aligned}                                                   \tag{5}
$$
确实 $b''[h,k]=-P(Xhk)/3+2aP(\nabla h\cdot\nabla k)$，$b'''[h,k,l]=-P(hkl)/3$。固定第一个基向量 $e_i$，对第二个用 Bessel，
$\sum_j|\int Xv e_i e_j|^2\le\|Xv e_i\|^2$。
主动部分用从保留空间到空间向量的梯度算子范数至多 1，
$\sum_j|\int v\nabla e_i\cdot\nabla e_j|^2\le\|v\nabla e_i\|^2$。
求和用 $\sum e_i^2=N,\sum |\nabla e_i|^2\le N$。三阶项对最后一个指标用 Bessel 后有两次 N。两个或三个新指标的 $G^{1/2}$ 都是收缩，其他指标的度量原样保留。故 (5) 在张量化时不产生逐阶累积的 $g^{-j}$ 损失。

## 3. 归一化递推

对时间向量，以下括号表示 $\int_0^\infty E_\mu(\cdot)dt$。静态时改成单次 $E_\mu$。令
$$
 (M_j,Q_j,R_j)=
 D^{j-1}\mathcal N^{-2}
 \big\langle (|T_j|_G^2,\mathcal Q_j(T_j),\mathcal R_j(T_j))\big\rangle ,
$$
$$
 E_j= D^{j}\mathcal N^{-2}\Big\langle\sum_i|\partial_i T_j|_G^2\Big\rangle
       +j(Q_j/15+R_j/120).
$$
于是 $M_1\le1$，$M_{j+1}\le E_j$，后一式只对新增指标用 $G\le I$。

**初始阶。** 真实稳态 $E\int X^4\le300$ 由原径向式，亦可用
$9EG_X+EQ/18\le .234\sqrt{EQ}+5+(a/2)\sqrt{EQ\,EG_X}$
直接验证，$G_X=\int|\nabla X|^2,Q=\int X^4$。平移不变性给
$(E\|Db\,e\|^2)^{1/2}\le9.234+\sqrt{300}/6+2a\,300^{1/4}<16$。
时间向量的 $\mathcal N^2$ 用单位时长线性 [终端平移](BIAS_ZH.md) 给
$D E|\partial_e\log\rho|^2\le1+16^2/3$，分部及 Cauchy 得 $1/(2\mathcal N^2)\le1+16^2/3$。静态用 $1=-E\langle Db\,e,u\rangle$ 得 $1/\mathcal N\le16$。故时间向量由 (4) 积分有 $E_1\le\beta+1/(2\mathcal N^2)$，静态由源 e 的配对有 $E_1\le\beta+1/\mathcal N$。两者均小于 100。

**高阶。** 对 (4) 作稳态度量配对。各漂移指标用 (3)，$L$ 用平方恒等式，$F_j$ 用 (5) 和三角、Cauchy。$j\ge2$ 时有
$$
 E_j\le j\beta M_j+\sqrt{M_j}
 \left[\binom j2\sqrt{2Q_{j-1}+5M_{j-1}}+
       2\binom j3\sqrt{M_{j-2}}\right].                       \tag{6}
$$
$j=2$ 省掉最后一项。时间向量先到有限 T，$T_j(0)=0$，末端范数非负可丢，最后作单调极限。实际有限维导数在有限时间内由变分方程、共同度量及多项式矩给出，可先用截断。

静态版本用 $T_j=\partial^j\psi$，$\psi=(-L)^{-1}(f-Ef)$。为避免预设高阶可积性，先取 $\psi_T=\int_0^T P_t(f-Ef)dt$。在 (4) 中将左端换为 $\partial^jP_T f-\partial^j f$。固定盒对任意有限阶数 J，刚证明的时间积分界容许沿同一列 $T\to\infty$ 使 $\partial^jP_T f\to0$ 于二范数，$1\le j\le J$。[固定盒存在性](../fixed_test/RESPONSE_WARD_ZH.md) 给 $\partial\psi_T\to u$ 于二范数。对该列的 $E_j$ 依次取上极限，上一步的导数代价保证下一步 $M_j$ 有界，故末时刻残差的配对皆趋零。这样 (6) 成立于这些上极限。由弱紧性、局部正光滑密度及弱导数唯一性，缩并和乘子对应的张量极限确是 $\partial^j\psi$ 及其乘积。下半连续性将全部上界传回静态解。未要求固定盒的混合常数在体积上统一。

设 $B_j=100^j(j!)^{3/2}, B_0=1$。归纳假设 $E_i\le B_i$ 对 $i<j$ 成立，则 $M_j\le B_{j-1}$，$Q_{j-1}\le15 B_{j-1}/(j-1)$，$M_{j-1}\le B_{j-2}\le B_{j-1}/(j-1)$。三阶项还用
$M_{j-2}\le B_{j-3}\le B_{j-1}/[(j-1)(j-2)]^{3/2}$。
故 (6) 右端至多
$$
 B_{j-1}\left[j\beta+3j\sqrt{j-1}
                  +\tfrac13 j((j-1)(j-2))^{1/4}\right]
 \le 4 j^{3/2}B_{j-1}< B_j .
$$
现在 $M_{j+1}\le B_j$，$Q_{j+1}+R_{j+1}\le12000\sqrt{j+1}\,B_j$。在最后一步才去掉 G，分别付 $g^{-j-1}$ 和 $g^{-j}$。用 $\sqrt{j+1}\le2^j$ 即证 (1)。

## 4. 从全阶估计到整函数和自适应位移

对任意 B，Taylor 各项在 $\|v\|\le B$ 的上确界，由 Hilbert–Schmidt 范数直接上包。再取包含两个乘子的联合二范数，按 (1) 求和，至多
$$
 C\mathcal N\sum_{j\ge0}\frac{(\sqrt{300} B)^j}{(j!)^{1/4}}
 \le C'\mathcal N e^{C' B^4}.
$$
末式将分子先乘 $2^j$ 再用 Hölder 和 $\sum 2^{-4j/3}<\infty$。因此几乎每个 X 处该级数在每个复球上一致绝对收敛。为核对它确实延拓原函数，在每个固定盒的任意紧集上，真实密度有正下界，全部弱导数局部平方可积，故有光滑版本。对任一固定实 v，在紧集上作带积分余项的 Taylor 展开，沿线段平移的紧集仍包含在另一紧集内，其密度上下界只影响一个与阶数无关的常数。余项的局部二范数因此由上式的第 j 项乘固定常数控制，趋零。对可数稠密的实 v 取交，再由连续性延拓到所有实 v。每个良好中心给出的整函数在实空间上一致，因而彼此一致。时间向量取值于 $L^2(dt)$ 时同样可用 Hilbert 值局部 Sobolev 嵌入。上式平方即为 (2)。

## 5. 真实条件涨落的局域加权版

任取 $0<h\le1$，从 $x\sim\mu$ 出发，在真实转移上写
$z_h(x,y)=E_x X_h(y)$，$m_h(x,y)=E_x u(X_h,y)$。则对以上两类真响应，
$$
 E\int (1+z_h^2)\operatorname{Var}_x u(X_h,y)dy\le C h\mathcal N^2,
 \qquad
 E\int X_h^2|u(X_h,y)-m_h|^2dy\le C h\mathcal N^2 .             \tag{7}
$$
第一式的外部期望对初态，第二式含转移。还可把 $X_h,z_h$ 同时换为空间梯度及其条件均值。这些是对当前状态自适应的真梯度的估计。

证明。$\xi=X_h-z_h$ 满足 $E_x e^{c\xi^2/h}\le C$，并有转移 Poincaré 及 LSI 常数 $ChD$。对任意点值向量函数 W，熵变分给
$$
 E_x\xi^2|W|^2\le C h E_x |W|^2+C h^2 D E_x|\partial W|^2 .
$$
由 Poincaré，$z_h^2\operatorname{Var}_x u\le C hD E_x z_h^2|\partial u|^2$。代入 $z_h^2\le 2X_h^2+2\xi^2$，用熵式取 $W=\partial u$，再对位置和初态平均。式 (1) 的 $j=1,2$ 恰好支付 $D E\|X\partial u\|^2$ 和 $D^2 E\|\partial^2 u\|^2$。这证明第一式。第二式把 $X_h^2$ 展开同样的两部分，$\xi$ 项用 $W=u-m_h$ 即可。对空间导数逐分量重复，点值再生向量的导数范数不超过 $\sqrt N$。

这去掉了直接估计带权条件方差时的 $\|X\|_\infty$ 代价，仍未把整个双频带证明中的 $R^{13/24}$ 消掉。尤其 (7) 的均方根为 $O(\sqrt h)$，恰与真实噪声探针同阶，不能当成更小的误差。未宣布原固定负质量的临界判定。配套 `check_tensor.py` 复核常数与阶乘指数。仅解析和确定性算术，未新增物理积分、未读确认集。
