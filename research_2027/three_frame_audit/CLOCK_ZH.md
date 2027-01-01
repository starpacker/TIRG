# 允许连续时间解释，费用在哪个时钟上算？

[精度界](PRECISION_ZH.md)中的一步代价 $D_h$ 是隐状态隔 $h$ 的边律与其转置的 KL。连续时间过程还可按完整隐路径的 KL 率 $S$ 计费。总有 $D_h\le hS$。这一方向只允许把采样**下界**转给路径，不能把采样上界转给路径。

**结论。** 对原三帧 $0,h,2h$ 联合分布，固定充分小 $h$，放宽全场 TV 到 $\epsilon$。在存在连续时间平稳全偶 Markov 解释且完整路径率有限的候选中，若 $\epsilon\to0,\ \log(1/\epsilon)=o(N)$，最低 $D_h$ 仍为 $\log(1/\epsilon)+O(1)$。用到的连续时间解释允许跳跃。若改为按完整路径计费，则证明了
$$
 4\left[\log\frac{c}{e^{-aN}+\epsilon}\right]_+
 \le \inf hS \le \min\!\left(BN,\frac{2(1+\sqrt2)^2}{\pi\epsilon^2}\right)
$$
其中 $c,a,B>0$ 允许随模型和 $h$ 变化。这两个界没有确定路径率的小误差最优阶。上界利用实数平移群和独立时钟，隐状态可为无限维，保存和读取全场的代价不包含在这个熵率定义中。

下面沿用[精度界](PRECISION_ZH.md)的坏事件 $\mathcal B$ 以及 $a,c$ 的记号。不同帧距与不同测试的常数可以不同。几何平均、亲和度与余正检验已有直接先例，详见[查新](LITERATURE_ZH.md)。这里只给适用于本候选类的推导。

## 一、原精度证明的反向核查

设 $D_h=D(\pi P_h\Vert\pi P_h^*)$。对称坏事件 $\mathcal B$ 在给定中间状态和中心发射后，若两侧用同一任意端点分布，则其概率至少 $c=\delta/(2M+\delta)$。原文算术几何平均得到

$$
\widetilde P(\mathcal B)\ge c\int\pi(ds)\rho_h(s)^2
\ge c A_h^2,\qquad
A_h=\int\pi(ds)\rho_h(s)=\operatorname{Aff}(\pi P_h,\pi P_h^*).
$$

其中 $\rho_h(s)=\int\sqrt{P_h(s,du)P_h^*(s,du)}$，亲和度约定为平方根密度乘积的积分。标准 Borel 空间可用 $(P_h+P_h^*)/2$ 做逐行共同支配核，不必预设全局转移密度。奇异部分可直接保留，亲和为零时不归一化。使用 $A_h\ge e^{-D_h/2}$ 给出原文的系数 1。若 $\mathcal B$ 只用两端读数，根本不涉及中心发射。混合核保留相邻二帧是因为可见原律可逆，两个连续选择一致的三帧真律也是如此。精度界的上、下量词没有混淆。对 $\epsilon\ge1/2$ 可取 $r=1/2$，$\epsilon=0$ 取真实链，正负闭合。只有相邻两帧而不要求时间细分时，可见过程自身的对称联合律就是一步可逆模型。

还可给离散下界一个常数量级改进。置联合对称测度 $m=(P+Q)/2$，$P=\pi P_h,Q=\pi P_h^*$，$dP/dm=1+v,dQ/dm=1-v$。因为 $P,Q$ 互为交换，有
$D_h=2E_m[v\operatorname{atanh}v]$，$A_h=E_m\sqrt{1-v^2}$。函数 $G(x)=2\sqrt{1-x^2}\operatorname{atanh}\sqrt{1-x^2}$ 在 $(0,1]$ 凸且递减。令 $w=\sqrt{1-x^2}$，则 $G''(x)=2( w/x^2-\operatorname{atanh} w)/w^3\ge0$。故对 $p=e^{-aN}+\epsilon<c$，有
$D_h\ge G(A_h)\ge G(\sqrt{p/c})=\log(4c/p)+o(1)$，末式在 $p\to0$ 时成立。这里未改动首项系数。

## 二、布朗加跳时钟核查

令 $\Omega=C(\mathbb R,\mathbb R^{2N})$ 取紧开拓扑，真实干净场的双向平稳版本律为 $\zeta$。取 $\theta\in\mathbb R/\mathbb Z$ 独立均匀，读出时用 $[0,1)$ 代表元。定义保测群

$$
T_a(\omega,\theta)=(\omega(\cdot+ah),\theta+a\bmod1).
$$

隐过程从 $\zeta\otimes\mathrm{Unif}$ 出发，沿 $T_{A_t}$ 运动。$A_0=0$，时钟独立于初始状态。以 $h$ 为时间单位，$A_t=t+\eta B_t+2(N_s(t)-N_r(t))$，其中相互独立的泊松过程速率为 $s>0$ 与 $r>0$。先取 $s=r$。平稳独立增量给齐次 Markov 性，保测性给平稳性，反核由 $-A_t$ 生成。全偶反演不翻转录像内部坐标。独立的三次传感器噪声按真实律附加。可观测过程为

$$
Y_t=\operatorname{Re}\omega((\lfloor\theta+A_t\rfloor-\theta)h)+\xi_t.
$$

这里只需在每次实际采样时独立读出，不需连续时间白噪声的点值。给定相位和时钟，若两个整数增量均为 1，三帧就是从随机起点 $-\theta h$ 开始的真律。虽然成功事件与起始相位相关，逐个起始时刻的平稳性保证该条件分布不变。每一步的起始相位仍均匀，独立于该步增量。并集界给出

$$
\mathrm{TV}\le 2\sqrt{2/\pi}\eta+2(1-e^{-(s+r)})\le2\eta+2(r+s).
$$

故对称时钟确有 $2\eta+4r$ 的上界。

给定当前状态的逆向转移即独立使用 $-A_1$。投影到隐转移前，先把两个时钟的布朗部分写成同分布的 $-1+\eta Z$。真正的一步增量用 $-1+\eta Z+2(J+1)$，反向用 $-1+\eta Z+2(-J)$，$J=N_s-N_r$。对称时 $J\overset d=-J$。两次数据处理给出

$$
D_h\le D(J+1\Vert J)\le D(1+\operatorname{Pois}(r)\Vert\operatorname{Pois}(r))
=E\log[(1+N_r)/r]\le\log(1+1/r).
$$

不必假定由两端隐状态可反推出增量。对完整路径，用相同初态和两套独立驱动的正、反输入。反向输入把漂移变号、交换跳率。两个布朗驱动的方差速率都是 $\eta^2$，故每物理时间路径熵率满足

$$
hS\le2/\eta^2+(r-s)\log(r/s).
$$

这可直接对任意有限划分用独立增量和数据处理，随后取路径熵的上确界。对右连续有左极限的轨道，时间倒转用通常的左极限版本或等价的有限维柱测度，避免人为产生正反路径的奇异性。对称率下恰有提议的路径上界。$\eta>0$ 不能直接置零。

### 收紧采样上界

非对称率时两种泊松输入分别为 $(1+N_s,N_r)$ 与 $(N_r,N_s)$ 的乘积律。上式中的采样界相应变为

$$
D_h\le D(1+\operatorname{Pois}(s)\Vert\operatorname{Pois}(r))
 +D(\operatorname{Pois}(r)\Vert\operatorname{Pois}(s))
\le\log((1+s)/r)+(r-s)\log(r/s).
$$

取 $\eta=\epsilon^2,s=r^2,r=\epsilon/2-2\epsilon^2$，对充分小的 $\epsilon>0$，TV 界小于 $\epsilon$ 且
$D_h\le\log(2/\epsilon)+O(\epsilon\log(1/\epsilon))$。两方向跳率皆正，路径率仍有限，故取下确界时即使只允许有有限路径率的连续时间解释，采样上界也成立。若优先降低此例的路径开销，可保留对称跳率，例如 $\eta=\epsilon/4,r=s=\epsilon/8$，此时 $hS\le32/\epsilon^2$，同时 $D_h\le\log(1+8/\epsilon)$。

## 三、连续时间的路径下界有额外系数

记 $S=\liminf_{L\to\infty}L^{-1}D(\mathbb P_{[0,L]}\Vert\mathbb P_{[0,L]}^{\rm rev})$。固定任一隐间隔 $t>0$，取 $m=2^k$，$d=t/m$。令

$$
H_d(x,dy)=\sqrt{P_d(x,dy)P_d^*(x,dy)} .
$$

它是次概率核，$\pi(dx)H_d(x,dy)$ 对称，在 $L^2(\pi)$ 上是自伴收缩。有限骨架路径正反亲和度等于 $\langle1,H_d^m1\rangle$，因为两边初态相同且每个条件转移分别为 $P_d,P_d^*$。丢掉中间时刻只会增加亲和度。由 Cauchy 逐次平方，

$$
A_t\ge\langle1,H_d^m1\rangle\ge\langle1,H_d1\rangle^m=A_d^m.
$$

用 $P=\pi P_d,Q=\pi P_d^*$ 互为交换，以及标量不等式
$(x-y)\log(x/y)\ge4(\sqrt x-\sqrt y)^2$，得
$D_d=\tfrac12(D(P\Vert Q)+D(Q\Vert P))\ge4(1-A_d)$。
长路径投影到等距骨架给 $D_d\le d S$。故若 $S<\infty$，取 $m\to\infty$ 得

$$
A_t\ge\lim_{m\to\infty}(1-t S/(4m))^m=e^{-t S/4}.
$$

第一节的几何平均事件界因此强化为
$e^{-aN}+\epsilon\ge c A_t^2\ge c e^{-tS/2}$。以原三帧 $0,h,2h$ 构造坏事件取 $t=h$，给 $hS\ge2[\log(c/(e^{-aN}+\epsilon))]_+$。再将三帧投影至相邻的 $0,h$，用 [两帧证明](TWO_FRAMES_ZH.md) 的两端见证，$t=h/2$ 是共同半步，此时

$$
\boxed{\quad hS\ge4[\log(c'/(e^{-a'N}+\epsilon))]_+ .\quad}
$$

常数改为相邻两帧见证自己的常数，帧距取对应的充分小范围。这个结论同样适用于仅匹配相邻两帧的连续解释。若只有跨度 $2h$ 的两个端点，公式按真实跨度 $2h$ 改写为 $2hS\ge4[\log(c/(e^{-aN}+\epsilon))]_+$。这里只下界实际路径率，不能推出采样 $D_h$ 的系数也变为 4。以真实模型或纯布朗时钟（不加跳跃）作候选，三帧最优成本 $h S_{\inf}\le\min(BN,2(1+\sqrt2)^2/(\pi\epsilon^2))$，常数推导见下。因此对于路径成本，亚指数精度并未全部分类。已知 $\log(1/\epsilon_N)=\Omega(N)$ 足以迫使正密度，$\epsilon_N\sqrt N\to\infty$ 足以构造零密度极限，中间区间仍待处理。

纯漂移布朗时钟取整的失败概率单步恰为 $E\min(1,\eta|Z|)$，$Z$ 标准正态。要让这一机制的单步整数误差概率为 $O(\epsilon)$，必有 $\eta=O(\epsilon)$。这只解释上述时钟为何得到逆平方的驱动成本，不是对所有连续模型的下界，也没有从 TV 接近直接反推时钟必须成功。

## 四、纯布朗上界常数与可靠时钟的额外代价

只有漂移布朗时钟时，两个整数增量都恰为 1 的条件概率等于
$(1-\eta R)_+$，其中 $R$ 是 $0,Z_1,Z_1+Z_2$ 的极差，$Z_1,Z_2$ 为独立标准高斯。理由是三个累计误差加同一均匀相位后都应在 $[0,1)$。三个实数的极差是两两距离和的一半，故
$E R=(1+\sqrt2)/\sqrt\pi$，三帧 TV 至多 $\eta(1+\sqrt2)/\sqrt\pi$。选 $\eta=\epsilon\sqrt\pi/(1+\sqrt2)$ 即得上界。

进一步，假设某个平稳连续时间候选有 $|f|=1$ 的实值隐状态函数，$E f(X_0)f(X_h)=-\rho<0$，且半群在 $L^2(\pi)$ 强连续。则
$$
h S\ge\rho^2(1+\rho)^2/(1-\rho^2).
$$
特别地，若隐相位奇偶在一步内以 $1-\epsilon$ 的概率翻转，则 $hS\gtrsim1/\epsilon$。这对附加一个独立均匀奇偶标记并随整数移位切换、且该标记不增加路径熵的时钟适用。任一相位在周长 2 的圆上由前述时钟驱动、按前后半圈取 $f=\pm1$ 的例子都在此列，使用的是驱动或附加标记后的路径成本。真实 M2 观测逼近本身不保证这样的奇偶标记。

证明只需惰性骨架。固定 $0<q<1$，取偶数 $n$，$d=h/(nq)$，$K=(1-q)I+qP_d$。则 $D_K\le qD_d\le hS/n$ 且 $K^n f\to P_h f$，后一式是二项随机步数集中与强连续性。记 $\mathcal E(v)=\langle v,(I-K)v\rangle$，有
$$
\|v\|_2^2-\|Kv\|_2^2\ge2(1-q)\mathcal E(v).
$$
直接展开平方并用 $\|P_d v\|_2\le\|v\|_2$ 即得。对 $\|u\|_\infty\le1$，令 $P=\pi K,Q=\pi K^*$，利用 $(a-b)\log(a/b)\ge 2(a-b)^2/(a+b)$ 得
$$
|\langle u,(K-K^*)v\rangle|^2
=\left|\int u(x)(v(y)-v(x))(dP-dQ)\right|^2
\le 4D_K\mathcal E(v).
$$
对 $G_j=\langle K^{n-j} f,K^j f\rangle$，差 $G_{j+1}-G_j$ 恰是上式双线性型，$u=K^{n-j-1}f,v=K^j f$。从 0 到 $n/2$ 求和后用 Cauchy 与前述耗散式，
$$
(G_{n/2}-G_0)^2\le h S (1-\|K^n f\|_2^2)/(1-q).
$$
$G_{n/2}=\|K^{n/2} f\|_2^2\ge\|K^n f\|_2^2\ge G_0^2$，令 $n\to\infty$ 再令 $q\downarrow0$，得到结论。这个附加结果只说明追求时钟本身高度可靠有成本，不能作为一般三帧拟合的最优阶。


## 五、采样误差极小也可能漏掉全局方向随机化

在离散构造中令 $r=N^{-2}$，$\rho=2r(1-r)$。一次正向一次反向时，两端给定中间场后同核独立，另一种次序由反射给出相同可见律。记这个可见律为 $Q_N$，则
$$
 P_r=(1-\rho)P_N+\rho Q_N,\quad
 D(P_N\Vert P_r)\le-\log(1-\rho),\quad
 D(P_r\Vert P_N)\le\rho D(Q_N\Vert P_N)\le \rho BN .
$$
最后一步是对真实模型应用[改写律不等式](../fixed_axis/THREE_FRAMES_ZH.md)。两向 KL 和 TV 同时趋零，任何有界测试的一个或两个矩的偏移均为 $O(\rho)$，所以原空间平均的方差仍为 $O(1/N)$，候选的总采样代价却只有 $O(\log N)$。这恰好是[局域恢复定理](LOCAL_ZH.md)要求条件矩母函数、不能只要求稳态方差的原因。

另一方面，若每部只给一段三帧，独立收集 $n$ 部，取 $\epsilon=1/(4n)$。在允许一般连续时间隐过程时，纯布朗移位上界给 $hS=O(n^2)$，故 $n=o(\sqrt N)$ 仍存在完整路径率次线性、等先验误判率至少 $3/8$ 的对手。离散模型的亚指数样本障碍不能原封不动地写成完整路径率的结论。
