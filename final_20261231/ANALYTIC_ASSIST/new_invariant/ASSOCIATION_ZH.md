# 给定真实非零模历史后，零模残差没有负的时间相关

原 M1，$q=\int X$，$\psi=X-q$，$\mathcal P=\sigma(\psi_t:t\in\mathbb R)$。记
$$
 r_t=q_t-E[q_t\mid\mathcal P],\qquad K(t)=E[r_t r_0].
$$
沿用[双边谱界](TRANSFER_ZH.md)的体积和质量范围。这里的时间滞后取原物理时间。

**结论。** 给定全部非零模历史，零模路径是正关联的。特别地
$$
 \operatorname{Cov}(q_s,q_t\mid\mathcal P)\ge0
   \quad\text{几乎必然},\qquad K(t)\ge0 .                               \tag{1}
$$
于是 $K$ 绝对可积，并有真正的点值谱和时钟界
$$
 \boxed{\quad
 \frac{cD}{1+\omega^2}\le \int_{\mathbb R}e^{-i\omega t}K(t)dt
       \le\frac{CD}{1+\omega^2}\quad(\text{所有 }\omega\in\mathbb R),
 \qquad
 cD\le\int_0^\infty K(t)dt\le CD .
 \quad}                                                               \tag{2}
$$
特别是在零频，该分量的有号时钟和绝对时钟相等，不可能靠正负长尾相消掩盖超热尺度的放大。

## 1. 先证有限时间段的条件关联

固定一盒、有限时间段 $[l,r]$。取参考律 $Q$，起点分布取原稳态 $\mu$，此后零模和非零模为相互独立、扩散系数 $D$ 的无漂移 Brownian 增量。原路径密度为
$$
 G=\exp\left(\frac1{2D}\int_l^r b(X_u)\cdot dX_u
                 -\frac1{4D}\int_l^r\|b(X_u)\|^2du\right),
$$
其中 $b$ 为原全漂移。停在有限球后换测度，再用两律不爆炸去停，即得 $G>0,\ E_Q G=1$。

取光滑有界、导数有界的 $b_n$，在半径 $n$ 球内等于 $b$。沿包含指定的有限组测试时刻的网格，用左端点和 $b_n$ 替代上式两积分得到 $G_n$。网格随 $n$ 变细，并满足每段长度 $\Delta_j$ 有 $\Delta_j\sup_x|\partial_q (b_n)_0(x)|\le 1/2$。每一步都是归一化的 Gaussian 密度比，故 $E_Q G_n=1$。而 $G_n\to G$ 于概率，由固定球内 Itô 和的收敛，再取球增大得到。因此非负性与期望相等给 $G_n\to G$ 于一范数。这些网格只证明连续方程的测度恒等式，不作数值积分。

固定整段 $\psi$ 记录，$G_n dQ$ 下网格零模 $q_j$ 的条件分布有以下乘积结构。起点因子为 $\mu(dq_l\mid\psi_l)$，其余来自非零模观测增量的正因子每个只依赖该段左端点 $q_j$。相邻两个零模值之间的因子为
$$
 \exp\left(-\frac{(q_{j+1}-m_j(q_j))^2}{4D\Delta_j}\right),\qquad
 m_j(q)=q+\Delta_j(b_n)_0(q,\psi_j).
$$
这里 $m_j$ 严格递增。将未来坐标从末端向前积分，条件转移核仍是上面因子乘右端点的正权后归一化。因此两个不同左端点 $q'<q''$ 所给出的右端点密度之比，即 $q''$ 对 $q'$ 的密度比，是右端点的递增函数。由一维协方差的独立副本公式，该转移核具有随机单调性。用各步相互独立的均匀随机数和分位数函数生成此链，得到每个 $q_j$ 对全部输入随机数单调不减的表示。于是对任意两个逐坐标非降有界测试，其条件协方差非负。最后一步可对独立输入逐个条件化并用一维协方差公式来证。

这给出固定 $\psi$ 的正关联。为通过连续极限，对测试 $F_1,F_2,F_1F_2,1$，$E_Q[G_n F\mid\psi_{[l,r]}]$ 各自在一范数中收敛。取共同几乎处处收敛子列，分母 $E_Q[G\mid\psi_{[l,r]}]$ 严格正，故真实条件律保留该符号。这一步很重要，单靠路径律弱收敛未必能传递条件协方差的符号。

## 2. 整个过去和未来及真实点值谱

将 $[l,r]$ 递增到全时间轴，保持测试时刻不动。条件期望的鞅收敛给出对完整 $\mathcal P$ 的同一结论。对 $q_t$ 作双侧单调函数截断再用固定盒矩界去截断，得 (1)。更一般地，只要两个非降柱测试平方可积，结论都成立。

取 $f=1_{[0,T]}/\sqrt T$，由[双边谱界](TRANSFER_ZH.md)第二行，
$$
 0\le\int_{\mathbb R}(1-|t|/T)_+K(t)\,dt
   = E\operatorname{Var}(Q_f\mid\mathcal P)\le C D.
$$
由 $K\ge0$ 和单调收敛，$K$ 绝对可积。故其 Fourier 变换连续，此前的几乎处处双边界立即提升为每一点的 (2)。$K(0)\asymp D$ 由频率积分得到，且 $0\le K(0)-K(t)\le CD\min\{|t|,1\}$。这还给出一个与体积无关的短时段，其上 $K(t)\ge c'D$。

## 3. 真实驱动与非线性反馈的符号

令 $h_s(v)=F_s+(\beta-\|\psi_s\|^2/6)v-v^3/18$，其中 $F_s$ 由非零模给定。对任意有界、逐坐标非降的零模柱测试 $U$，由正关联，
$$
 \operatorname{Cov}(U,-h_s(q_s)\mid\mathcal P)
 \ \ge\ (\|\psi_s\|^2/6-\beta)
                  \operatorname{Cov}(U,q_s\mid\mathcal P).
$$
因为三次函数非降。故对任何非负紧支光滑时间核 $f$，
$$
 \sqrt{2D}\operatorname{Cov}(U,B_f\mid\mathcal P)
 \ge\int\left[-\dot f(s)+f(s)(\|\psi_s\|^2/6-\beta)\right]
                \operatorname{Cov}(U,q_s\mid\mathcal P)ds .
$$
这里只用原 $dq=h(q)dt+\sqrt{2D}\,dB$ 分部。括号可能为负，因此该式没有把真实外场响应无条件判为正。

若记 $\bar q_t=E[q_t\mid\mathcal P]$，则全部时滞均有
$$
 \operatorname{Cov}(q_t,q_0)=\operatorname{Cov}(\bar q_t,\bar q_0)+K(t).
$$
每盒原协方差绝对可积，故两项分开也都绝对可积。原时钟 $D^{-1}\int_0^\infty\operatorname{Cov}(q_t,q_0)dt$ 与 $\bar q$ 的时钟之差在两个固定正数之间。被隔离出的 $K$ 确实没有隐藏符号抵消，未能据此判定 $\bar q$ 的集体慢反馈是否发散。
