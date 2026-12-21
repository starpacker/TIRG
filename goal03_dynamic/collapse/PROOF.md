# 反向漂移之后沿真实半群正推

在[上一条精确分解](../six/PROOF.md)的三维连续稳态上，用无量纲时间 $y\le t\le x$，实际时距须再乘 $h=.004$。沿用 $q_i=K_i+2.974$，$D_i=B_i+q_i X_i$，$D_i^-=D_i-2v_i$。下式把可观测量作用在时刻 s 的简写为 $X_i(s)$，把某一时刻的全场写为 $X(s)$。复 Fourier 坐标的梯度按实内积的双线性延拓，$dX_j\cdot df=\partial_{-j} f$。最后取实部。

## 正推及未来零模

设标记槽 i 已在早端 y 微分，其余槽 $b\ne i$ 的读出时刻为 $r_b=\min(x,\max(y,\tau_b))$。写 $Z=Y^6$，$Y=X_0-.824$，$P$ 为物理前向半群。用
$$
 G_i(z)=E\left[D_i^-(X(0))\prod_{b\ne i}X_b(0)\, Z(X(z))\right],\qquad
 C_i(z)=E\left[D_i^-(X(0)) Z(X(z))\prod_{b\ne i}X_b(z)\right].
$$
这两个量各只依赖 $z=x-y$。第二项并非等时积分。令
$$
 \begin{aligned}
 Z_t&=P_{h(x-t)}Z,\quad
 R_{\tau i}(t)=\exp[-h\sum_{b\ne i}q_b(r_b-t)_+],\\
 A_{\tau ij}(y,t,x)
 &=E\left[D_i^-(X(y))\prod_{b\ne i,j} X_b(\min(t,r_b))
 \big(D_j Z_t+2\partial_{-j} Z_t\big)(X(t))\right].
 \end{aligned}
$$
对早端反向漂移相关有恒等式
$$
 H_{\tau i}(y,x)=R_{\tau i}(y)G_i(x-y)+
 h\int_y^x R_{\tau i}(t)\sum_{j\ne i:r_j>t} A_{\tau ij}(y,t,x)\,dt. \tag{1}
$$

证明取 $H(t)=E[D_i^-(X(y))\prod_{b\ne i}X_b(\min(t,r_b)) Z_t(X(t))]$。每个开段仅对还在移动的腿与 $Z_t$ 的乘积求导。$\partial_t Z_t=-h LZ_t$ 抵掉自身演化，非相反动量使移动腿间没有缩并。梯度乘积留下 $2\partial_{-j}Z_t$，不能删掉。$R'(t)H(t)$ 抵消 $-hq_jX_j$。在 y 和 x 之间对 $R(t)H(t)$ 积分给 (1)。反向得分只作早端系数，证明没有对它求导。由[切流矩估计](../current/PROOF.md)及[得分正则性](../../research159/proof.md)，可在截断球上先算，利用有限时距导数、场及得分的有限幂矩去截断。各观测时刻由连续性衔接。

## 固定两段时距的积分

原核记作 $k_\tau(x)$，反向传输因子 $E_\tau(y)=\exp[-h\sum_b q_b(y-\tau_b)_+]$。将 (1) 代入
$$
 J_6=C M_*+\sum_{\tau,i} h\int_{\tau_i<y<x}k_\tau(x) E_\tau(y) H_{\tau i}(y,x)\,dy\,dx.
$$
原切点上界仍是 $\max_b\tau_b$。第一项 $CM_*$ 沿用同一静态价格。记乘 $G_i(z)$ 的积分核为 $g_i(z)$。固定 x、y 所在格，设 $y=l+v,\ x=l+m+u$，小数部分在 $[0,1]$ 内。将所有 $\tau_b>x$ 的时刻编码为 $-1$。有
$$
 E_\tau(y)R_{\tau i}(y)=\exp[-h\sum_b q_b|\min(x,\tau_b)-y|]
$$
（此式里的 $\tau_b$ 用原时刻）。[kernel2.py](kernel2.py) 按 $z=p+\lambda$ 固定 $v=m+u-p-\lambda$，逐指数沿 u 积分后才合并权重。积分区间由 $0\le v\le1$ 给出。零斜率按长度处理。复用原一维 Bernstein 外包。去掉正推指数时回到上一轮有符号总质量。

余项有 $\tau_i<y\le t<r_j$，权为 $h^2 k_\tau(x) E_\tau(y) R_{\tau i}(t)$。剩下两条腿位置可能是 y、t 或中间整数帧。若仍有中间帧，保留其相对早端格的整数位置。设 $t=l+n+w$，有 $n>0$，$v\in[0,1]$，$w\in[0,1]$ 或 $w\in[0,u]$。合并后 v、w 方向共同因子为
$\exp[(-Rv+B w)/250000]$，R 是 i 和停在 y 的余腿的千倍率和，B 是 j 和停在 t 的余腿的千倍率和。只有对绝对质量取界时才把这两个正因子直接积掉。另一类没有中间帧，固定
$$
 z=x-y=p+\lambda,\qquad t-y=q+\rho.
$$
在 $\lambda\ge\rho$ 和 $\rho\ge\lambda$ 两个三角形上，分别取 $s=\min(\lambda,\rho), r=|\lambda-\rho|$。若 $p=q$，只用第一个三角形。v 的积分以 $1-s-r,1-s$ 分成三段，每段上 u 和 w 都是仿射函数，雅可比为 1。逐项精确积出 v，然后对所有可能的整数平移和同标记相加。斜率为零时由 $1-s-r,r,s$ 分别乘对应项。

[second.py](second.py) 对每个剩余指数写成 $\exp[(t_0+u_1 s+u_2 r)/250000]$，检验常数部分绝对值至多 3，变化部分绝对值至多 $1/2$。一维常数沿用 [56 阶保护](../six/PROOF.md)。变化部分取 N=18 阶或乘线性因子时取 17 阶，尾项逐项支付 $54(\max |u_j|/250000)^{n+1}/(n+1)!$。Horner 递推每步用重心坐标升一次阶，最终整数分母为 $(n!)^2 250000^n$，再向下取至 $10^{-32}$。若另乘重心坐标，再升阶、再截位。两次截位乘常数指数的误差至多 $56\,10^{-32}$，常数误差乘变化部分至多 $4\,10^{-38}$。另付组合系数的最后一次向下舍入。三角形上每个 Bernstein 基函数的积分均为 $1/[(N+1)(N+2)]$，故总有符号质量与绝对质量分别由系数和与绝对值和外包，一致误差乘面积 $1/2$。零数组同样适用。

独立恒等式为每个 i 上对 j、标记及两个时距积分后的第二核有符号总和，按 $q_j$ 加权，恰好等于不含 R 和含 R 的两个早端核有符号质量之差。这由积分 $R'$ 得到。[四面体复核](../collapse_review/REVIEW.md)另用原始 60 组切点指数直接核对了 344 个标签和汇总。

## 在早端和晚端之间重分配

令 $Q_i=\sum_{b\ne i}q_b$，$A^*_{ij}$ 为 (1) 中余下两腿同时在 t 的相关，取 $y=0,x=z$。把 (1) 的其他三腿全置于 x，解出
$$
 G_i(z)=e^{hQ_i z} C_i(z)
 -h\sum_{j\ne i}\int_0^z e^{hQ_i a} A^*_{ij}(0,a,z)\,da . \tag{2}
$$
因此可从 $g_i(z)$ 减去任意 $b_i(z)$，把 $e^{hQ_i z} b_i(z)$ 加在 $C_i$ 上，同时从相应第二核减去 $h b_i(z)e^{hQ_i a}$。标记 i 已汇总，剩余 j 的出现次数必须另计。a 标记后 d 出现两次，d 标记后 d 只出现一次。D 和梯度两部分共用同一新核。中间帧及仍有腿停在 y 的核不动。

[transport.py](transport.py) 固定 $p=0,1,2$、$i=a,d$，令 b 为小数部分 $\lambda$ 的 8 阶 Bernstein 多项式，[参数](params.json) 单位 $10^{-15}$，其他格为零。仅对这六组外加核，核对每个 $q=0,\ldots,p$、每个允许三角形以及每个 j 的标签都存在。用一维升阶给 $g_i-b_i$ 的系数，晚端取指数在格内的最大值乘 b 的 Bernstein 绝对积分上界。对第二核，指数变化部分用 10 阶，再乘 b 得总次数 18。指数常数和余项误差逐项支付。给定三角形控制点 $(I,J,N-I-J)$，取八次部分的三重指标 $(g,d,8-g-d)$，相乘时的系数为
$$
 \frac{\binom I g \binom J d\binom{N-I-J}{8-g-d}}{\binom N8}.
$$
若 $\lambda=s+r$，b 取 $g+d$，另一因子取 $I-g$。若 $\lambda=s$，b 取 g，另一因子取 $I+J-g-d$。这样先在同一基上相减再取绝对值。对转换矩阵向下舍入的总误差用每行 9 个元素乘网格再乘 $\max |b_j|$。浮点线性规划只提议系数，复算从有理数开始。未证明最优性。
