# 零模临界涨落中可由非零模读出的信息量

沿用[全局割线](SECANT_ZH.md)的原 M1 设定。仅讨论真实物理场，非相机读出。$Q=q(X_0)$，$s^2=\operatorname{Var}Q$，$D=1/V$，$\chi=Vs^2$。记
$$
 K=\lfloor Q/\sqrt D\rfloor,\qquad
 \mathscr P=\sigma(\psi_t:-\infty<t<\infty).
$$
$\psi=X-q$ 不含任何零模。取割线定理的标量估计 $\widehat Q$，在 $[-C_0\log V,0]$ 上从 0 出发，只读取
$$
 A_t=\int\psi_t^2,\qquad F_t=a\int|\nabla\psi_t|^2-\int\psi_t^3/18
$$
两条标量记录，$C_0$ 为足够大的一致常数。以下互信息、离散熵 $H$ 和微分熵 $h$ 均用自然对数。

**结论。** 有体积与质量一致的 $c,C>0$，
$$
 \begin{aligned}
 c/V&\le E\operatorname{Var}(Q\mid\mathscr P)
       \le E\operatorname{Var}(Q\mid\widehat Q)\le C/V,\\
 H(K)-C&\le I(Q;\widehat Q)\le I(Q;\mathscr P)\le H(K)+C,              \tag{1}\\
 I(Q;\widehat Q)
 &=\tfrac12\log\chi-
  \operatorname{KL}(\mathcal L(Q)\Vert\mathcal N(EQ,s^2))+O(1).
 \end{aligned}
$$
用 $\mathscr P$ 替换末行的 $\widehat Q$ 同样成立。故即使提供全部非零模的无限过去与未来，相比这一个由有限历史构造的标量，额外可得的零模信息也只在一致常数内。这个陈述针对零模本身，未把驱动 Brownian 运动等同于零模。

## 1. 全部非零模历史下仍有热不确定性

取固定光滑紧支撑 $\phi(t)$，$\phi(0)=1$。沿原轨道作纯零模位移 $\phi(t)e_0$，$e_0=1$ 是常量方向。定义
$$
 S=\frac1{\sqrt{2D}}\int_{\mathbb R}
   \langle\dot\phi(t)e_0-\phi(t)Db(X_t)e_0,dW_t\rangle ,
$$
其中 $b$ 是全场原漂移。因 $Db(X)e_0=\beta e_0-PX^2/6$，稳态四阶矩及 Itô 等距给 $E S^2\le C/D$。对任意 $f\in C_c^\infty(\mathbb R)$ 及有界 $\mathscr P$ 可测 $G$，
$$
 E[G f'(Q)]=E[G f(Q) S].                                              \tag{2}
$$
具体地，先取 $G$ 为有限时刻的光滑柱测试，从柱时刻及 $\phi$ 支撑共同之前的时刻出发。上式的适应布朗积分方向在真实线性化流中给出状态变动 $\phi(t)e_0$，因此 $G$ 的方向导数为零，$Q$ 的方向导数为 1。有限盒变分由共同度量与多项式矩保证。可先用简单可预测方向的 Gaussian 增量分部，再在二范数中逼近，正如[终端平移](../fixed_bias/BIAS_ZH.md)第 2 节。最后用柱测试稠密性得 (2) 的完整历史形式。

条件于 $\mathscr P$，记后验概率测度 $\rho$，$J=E[S^2\mid\mathscr P]$。由 (2)，$\rho$ 的分布导数是总变差不超过 $\sqrt J$ 的有号测度。可先取可数稠密测试使其同时成立。与光滑概率核卷积后得到的密度，其导数一范数不超过 $\sqrt J$，故密度上界也是 $\sqrt J$。取弱极限，原 $\rho$ 有密度且同样至多 $\sqrt J$。因而
$$
 h(Q\mid\mathscr P)\ \ge\ -\tfrac12 E\log J
                   \ \ge\ \tfrac12\log D-C .
$$
可先用 $1+J$ 代替 $J$ 避免对数的零端点。微分熵上界只需二矩，后验方差再用 Gaussian 最大熵及 Jensen 即得 $E\operatorname{Var}(Q\mid\mathscr P)\ge cD$。下界和上界合用保证各平均熵有限。

## 2. 两条隐藏标量历史足以接近该界

割线定理给 $E|Q-\widehat Q|^2\le C D$。故
$$
 \tfrac12\log D-C\le h(Q\mid\mathscr P)
   \le h(Q\mid\widehat Q)\le\tfrac12\log D+C.
$$
这已证明 (1) 首行及末行，后者用
$h(Q)=\tfrac12\log(2\pi e s^2)-\operatorname{KL}(\mathcal L(Q)\Vert\mathcal N(EQ,s^2))$。
这里正态律只给出熵差的精确写法，未假定零模接近正态。

还有 $h(Q)\le H(K)+\tfrac12\log D$，因为每个格子宽 $\sqrt D$。令 $\widehat K=\lfloor\widehat Q/\sqrt D\rfloor$。差值 $K-\widehat K$ 的二矩一致有界，因此离散熵一致有界，可与整数上正比于 $e^{-j^2}$ 的概率作相对熵比较。于是
$$
 I(Q;\widehat Q)\ \ge\ I(K;\widehat K)\ \ge\ H(K)-H(K-\widehat K)\ge H(K)-C .
$$
每个固定盒 $H(K)$ 有限，同样由二矩得到。合并即证 (1) 的离散部分。

## 3. 区分连续缩放与分离的窄峰

沿 $\chi\to\infty$ 的序列，若标准化 $Y=(Q-EQ)/s$ 弱收敛，且极限有正质量的无原子部分，则 $I(Q;\widehat Q)\to\infty$。确实，取极限概率的任意有限区间分割，分界点取连续点。用 $(\sqrt D K-EQ)/s$ 所得分割的概率也收敛，因为它与 $Y$ 相差至多 $1/\sqrt\chi$。故 $H(K)$ 下极限至少为每个这样的有限分割熵。若无原子部分质量为 $\delta>0$，将该部分等概率分成 $n$ 段并略移分界点避开原子，按熵的凹性，分割熵可达 $\delta\log n-o(1)$。令 $n\to\infty$ 即证。

若标准化后的熵差有界，增长量更精确为 $\tfrac12\log\chi+O(1)$。反之，若 $\chi$ 发散但可读信息有界，则标准化后的任一子序列弱极限都只能是纯原子的，允许方差逃向尾部。这里并未排除原模型可能支付这些信息量或形成窄峰，所以不能单凭信息界裁决移动临界性。

