# B 组一维周期环的静态矩界

取 $N\ge9$，$z_i=(x_i,y_i)\in\mathbb R^2$，$z_{N+1}=z_1$，Gibbs 权重为
$$
 \exp\left[-\sum_{i=1}^N\left(\frac m2|z_i|^2+
 \frac u4|z_i|^4+\frac\kappa2|z_i-z_{i+1}|^2\right)\right],
 \qquad (m,\kappa,u)=(4/5,9/20,2/5).
$$
温度已吸收到系数中。对每个这样的有限环，有
$$
 \begin{aligned}
 U&=E x_i^2\le0.458670361310795<0.45868,\\
 C_1&=E x_i x_{i+1}\ge0.091010966002718>0.09100,\\
 C_2&=E x_i x_{i+2}\ge0.018059547186310>0.0180.
 \end{aligned}
$$
[程序](b_static.py) 只用 Python 标准库的整数和分数运算。执行
`python3 b_static.py` 可复现 [输出](b_static.txt)。下文把无限项和所有环长归约到同一组有限判据。

## 1. 角向分解

写 $s=|z|^2/2$、$a=m+2\kappa=17/10$，
$$
 I_k=\int_0^\infty s^k e^{-as-us^2}\,ds,\qquad
 \nu(ds)=e^{-as-us^2}\,ds/I_0,\qquad M_k=I_k/I_0.
$$
以 $\nu(ds)d\theta/(2\pi)$ 为单站基准测度。对角差 $\theta$，边权
$e^{2\kappa\sqrt{st}\cos\theta}$ 的第 $\ell\in\mathbb Z$ 个 Fourier 系数定义
$L^2(\nu)$ 上的核
$$
 T_\ell(s,t)=\sum_{n\ge0}d_{l,n}(st)^{n+l/2},
 \qquad l=|\ell|,\qquad d_{l,n}=\frac{\kappa^{2n+l}}{n!(n+l)!}.
$$
这是将两个共轭指数展开相乘的直接结果。每项都是正的秩一算子。
记 $S$ 为乘以 $s$ 的算子，$\operatorname{tr}(S T^k)$ 按
$\operatorname{tr}(S^{1/2}T^k S^{1/2})$ 理解。由对角求和，
$$
 \sum_{\ell\in\mathbb Z}\operatorname{tr}(S^jT_\ell)
 =E_\nu[s^j e^{2\kappa s}]
 \le F_j:=\frac{(a+2u M_1)j!}{m^{j+1}},\qquad j=0,1.
$$
这里 $1/I_0=a+2uM_1$ 来自分部积分，且 $a-2\kappa=m$。
故各核为正迹类，带 $S$ 的迹也有限。涉及 $S$ 的正算子比较可先用
$\min(s,R)$ 截断，再令 $R\to\infty$。

将角度积分逐站做完，归一化后的配分函数和三矩满足
$$
 \begin{aligned}
 Z&=\sum_{\ell\in\mathbb Z}\operatorname{tr}(T_\ell^N),\\
 ZU&=\sum_{\ell\in\mathbb Z}\operatorname{tr}(S T_\ell^N),\\
 ZC_d&=\sum_{\ell\in\mathbb Z}
 \operatorname{tr}(S^{1/2}T_{\ell+1}^d S^{1/2} T_\ell^{N-d}),
 \qquad d=1,2.
 \end{aligned}
$$
同时旋转所有站点的平均把 $x_i^2$ 变成 $s_i$，把 $x_i x_{i+d}$ 变成
$\sqrt{s_i s_{i+d}}\cos(\theta_i-\theta_{i+d})$。余弦的两项由
$\ell\mapsto-\ell$ 等量，故最后一式只需把 $d$ 条相邻边的模式加一。
各项非负。交换求和与积分合法，因为每条边的 Fourier 绝对和为
$e^{2\kappa\sqrt{st}}\le e^{\kappa(s+t)}$，全环乘积加上矩因子仍可积。

## 2. 一次谱估计覆盖所有环长

令 $p=6$，$\lambda=\|T_0\|$，$A_k=\operatorname{tr}(T_0^k)$。
取 $0<L\le A_p/A_{p-1}$ 和 $H\ge A_p/L^{p-1}$，则
$L\le\lambda\le H$，因为 $A_p\le\lambda A_{p-1}$ 且
$\lambda^p\le A_p$。取
$$
 \gamma\ge\operatorname{tr}T_0-L,\qquad
 \rho\ge\max(\operatorname{tr}T_1,\operatorname{tr}T_2).
$$
移去一个最大特征值后，$T_0$ 剩余谱之和至多 $\gamma$。
对 $l\ge0$、$s,t>0$，逐项相减给
$T_l(s,t)-T_{l+2}(s,t)=(l+1)T_{l+1}(s,t)/(\kappa\sqrt{st})$。
只需在对角线上积分，即得所有 $\ell\ne0$ 的算子范数至多 $\rho$。

程序核实 $\gamma,\rho<L$。取 $b_*=(\rho/L)^8/L$，则
$$
 1\le Z/\lambda^N\le Z_*:=1+(\gamma/L)^9+b_* F_0,\qquad
 U\le \frac{\operatorname{tr}(S T_0^p)}{L^p}+b_*F_1 .
$$
确实，零模式余谱的 $N$ 次幂和至多 $\gamma^N$，
$T_0^N\le\lambda^{N-p}T_0^p$，非零模式满足
$T_\ell^N\le\rho^{N-1}T_\ell$。指数在 $N=9$ 给出共同上界。

令 $B_d=S^{1/2}T_1^dS^{1/2}\ge0$，
$J_d=\operatorname{tr}(B_dT_0^p)$，$P$ 为上述一个最大特征向量的正交投影。
由 $T_1^d\le(\operatorname{tr}T_1)^{d-1}T_1$ 和
$0\le T_0^p-\lambda^pP\le\gamma^p I$，
$$
 \lambda^p\operatorname{tr}(B_d P)
 \ge J_d-\gamma^p(\operatorname{tr}T_1)^{d-1}\operatorname{tr}(S T_1)=:J_{d,*}.
$$
右端由程序证实为正。只保留 $ZC_d$ 中 $\ell=0$ 的项，再用
$T_0^{N-d}\ge\lambda^{N-d}P$，得到
$$
 C_d\ge \frac{J_{d,*}}{H^{p+d} Z_*}.
$$
这一步保留了绕环的归一化误差，不需要取热力学极限。

## 3. 分数计算和截断误差

**径向矩。** 设 $r_k=I_{k+1}/I_k$。对
$s^{k+1}e^{-as-us^2}$ 分部积分给
$r_k=(k+1)/(a+2u r_{k+1})$。由 $0\le r_{160}\le161/a$ 出发，
递推是递减映射，故每步交换上下端。再从 $M_0=1$ 累乘区间得到
$M_1,\ldots,M_{25}$。程序中 `down`、`up` 分别向下、向上舍入到
$10^{-24}$ 的整数倍，所有判据均用有理数比较。

**单边。** 将核截在 $0\le n\le K=10$。对 $j=0,1$，
$\operatorname{tr}(S^j T_l)$ 的第 $n$ 项为 $d_{l,n}M_{2n+l+j}$。
由分部积分 $M_{k+2}\le(k+1)M_k/(2u)$，相邻项之比至多
$$
 \frac{\kappa^2(2n+l+j+1)}{2u(n+1)(n+l+1)}
 \le \frac{\kappa^2}{u(n+1)}.
$$
故余项至多第 $K+1$ 项的上界除以 $1-\kappa^2/[u(K+2)]$。
令 $D$ 为 $\operatorname{tr}(T_0)$ 和 $\operatorname{tr}(S T_0)$ 的共同上界，
$E$ 为这两条单边余项的共同上界。

**环迹。** 对依次标为 $l_j$ 的边和其后的插入 $s^{w_j/2}$，
截断后的环迹就是下列矩阵依次相乘后取迹，指标按环长循环，
$$
 (G_j)_{ik}=d_{l_j,i} M_{i+k+(l_j+l_{j+1}+w_j)/2},
 \qquad 0\le i,k\le K .
$$
程序 `cycle` 中的 `twice_weights` 就是 $w_j$。混合迹 $J_d$ 用
$d$ 条模式 1 的边、$p$ 条模式 0 的边，在两次切换处均插入 $w_j=1$；
所有矩的阶均为整数。各项非负，所以截断配合矩下界可直接给出
$A_p$ 和 $J_d$ 的下界。

对 $k=p-1,p$ 的纯零模式环迹，允许至多一个站点插入 $s$。
其截断误差至多 $k D^{k-1} E$。为证此式，用并集界指定一条边取
尾核 $R$，其余均取全核 $T_0$。每条正核 $Q$ 满足
$|Q(s,t)|\le\sqrt{Q(s,s)Q(t,t)}$。所以尾边两端的积分分别至多
$\sqrt{DE}$，这是对 $s^j\sqrt{R(s,s)T_0(s,s)}$ 用 Cauchy 不等式，
$j=0,1$。其余 $k-2$ 个站点各至多 $D$，再乘尾边的 $k$ 种位置。
这给出 $A_{p-1},A_p,\operatorname{tr}(S T_0^p)$ 所需的上界。

最后，程序用 $A_p$ 下界除以 $A_{p-1}$ 上界构造 $L$，用 $A_p$
上界除以 $L^{p-1}$ 构造 $H$，按第 2 节逐式取安全端点。输出中的
小数也按所标方向舍入。结论限定在上述 B 组 Gibbs 参数和一维周期边界。

