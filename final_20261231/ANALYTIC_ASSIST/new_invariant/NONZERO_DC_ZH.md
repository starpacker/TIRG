# 非零模中零模驱动的保留份额在真正零频也一致离开两个端点

原 M1，零外场，固定 $a=.18\sqrt3$，$0\le\beta\le.234$。沿用[非零模重建](NONZERO_ZH.md)的 $q,\psi,B,W,h,g,p,b,J,\delta$。$B$ 是零模热驱动，$\mathcal P_{s,t}=\sigma(\psi_u:s\le u\le t)$。以下给出任意长时间上的严格结论，取消前篇 $T=o(V^2)$ 限制。

**主定理。** 对充分大的盒，存在与盒长和质量无关的 $c>0,T_0,C<\infty$，令 $L=C\log V$。则对全部 $T\ge T_0$，
$$
 \boxed{\quad
 c\le E|E[N_T\mid\mathcal P_{-L,T}]|^2
 \le E|E[N_T\mid\mathcal P_{-\infty,\infty}]|^2\le1-c,\qquad
 N_T=\frac{B_T-B_0}{\sqrt T}.
 \quad}                                                              \tag{1}
$$
特别地，无需前置窗口也有
$$
 c\le\liminf_{T\to\infty} E|E[N_T\mid\mathcal P_{0,T}]|^2
 \le\limsup_{T\to\infty} E|E[N_T\mid\mathcal P_{0,T}]|^2\le1-c .         \tag{2}
$$
这里先固定盒取无限时，两个界仍对体积一致。额外给出 $X_0$ 且观察 $[0,T]$ 时，上下界也成立于同一极限。

其物理含义是，加入独立均匀外场后，**整个非零模历史对这一扰动的 Fisher 信息率**为全驱动信息率的一个严格正且严格小于一的份额。具体地，从原稳态出发只在 $[0,T]$ 内加外场，初律不变，归一化前的全得分为 $\sqrt{T/(2D)}\,N_T$。边缘得分为它的条件期望。这一结论控制了真正零频上的噪声传递，仍须区别于某个特定均值的静态响应。

## 1. 可观测的积分因子

真实非零模漂移的差为
$$
 g(q)-g(p)=-(H\psi^2/6+p\psi/3)\delta-(\psi/6)\delta^2 .
$$
由[热频带逆矩](GRAM_INVERSE_ZH.md)，对任意已知标量 $r,s$，在 $\{S\psi^2,S\psi\}$ 张成的二维空间中可以取 $v(r,s)$，使
$$
 \langle v(r,s),\psi\rangle=-6s,\qquad
 \langle v(r,s),H\psi^2\rangle=-6r+12ps .
$$
从而 $\langle v(r,s),g(q)-g(p)\rangle=r\delta+s\delta^2$，且
$$
 \|v(r,s)\|\le C s_*^{-1}(|r|+(1+|p|)|s|).
$$
$s_*$ 为最小奇异值。在奇异时刻可令 $v=0$，因 (1) 的逆矩结论及 Fubini，这样的时刻构成的集合几乎必然 Lebesgue 零测。原估计 $p$ 仍按[非零模重建式 (2)](NONZERO_ZH.md)从 $-L$ 起步，使用截断的有界 $b$，令 $B_0^*=\sup\|b\|<\infty$。

现在取 $w=v(0,1)$，$a_t^*=K_0(1+\|w_t\|^2)$，$K_0=10^4(1+(B_0^*)^2)$。在 $t\ge0$ 根据同一非零模记录定义正标量
$$
 dk_t=(1-a_t^* k_t)dt+\frac{k_t}{18}
                \langle w_t,d\psi-g(p)dt\rangle,\qquad k_0=1 .
                                                                         \tag{3}
$$
这是一个由已知路径构成的线性方程。$w$ 在每个所需固定阶概率矩中一致有界，因 $p=q-\delta$ 的矩界和 $s_*^{-1}$ 的逆矩界。这里及下文仅需有限个固定阶，盒长一次取充分大。可预测积分的构造与前篇相同，先截断、逼近，再以原律下二矩和漂移一矩去截断。

在全驱动下，(3) 的真实形式为
$$
 dk=(1-a_t^* k+\delta^2 k/18)dt+
                     \sqrt{2D}\,\frac{k}{18}\langle w,dW\rangle .       \tag{4}
$$
正的 $\delta^2$ 项将精确消去前篇的三次余项。它不能单独从 (4) 删掉。

## 2. 不能让积分因子趋零或爆炸

有统一的
$$
 \inf_{t\ge0} E k_t\ge c_0>0,\qquad
 \sup_{t\ge0} E[k_t^4(1+\delta_t^2)^{12}]\le C_0 .                      \tag{5}
$$
首先，线性方程的变分常数公式给
$k_t=\mathcal E_{0,t}+\int_0^t \mathcal E_{s,t}\,ds$，其中
$$
 \log\mathcal E_{s,t}=\int_s^t
     (-a_r^*+\delta_r^2/18-D\|w_r\|^2/324)\,dr
        +\frac{\sqrt{2D}}{18}\int_s^t\langle w_r,dW_r\rangle .
$$
各项在有限时间内存在，随机积分均值为零。因 $\sup E\|w\|^2<\infty$，Jensen 给 $E\mathcal E_{s,t}\ge e^{-C(t-s)}$。对 $t\le1$ 用初值项，对 $t>1$ 用最近一个单位的积分，得正下界。

再取 $U(d)=(1+d^2)^{12}$。由[非零模重建式 (3)](NONZERO_ZH.md)，
$$
 d\delta=-(\lambda+J)\delta\,dt+\sqrt{2D}(dB-\langle b,dW\rangle),
 \qquad \lambda\ge-\beta+\delta^2/72 .
$$
因此 $|U'|/U\le12,\ U''/U\le552$，且
$$
 -(\lambda+J)\delta U'(\delta)/U(\delta)
      \le24\beta+1/3-\delta^2/3 .
$$
在 $k^4 U(\delta)$ 的 Itô 漂移中，除 $4k^3 U$ 外，除以 $k^4 U$ 后的各项之和至多为
$$
 -4a_t^*+\frac{2\delta^2}{9}+\frac{12D}{324}\|w\|^2
 +24\beta+1/3-\delta^2/3+552D(1+\|b\|^2)
 +\frac{8D}{18}\|b\|\|w\|\frac{|U'|}{U} .
$$
最后一项保留了两个方程共享 $W$ 的交变差。由 $D\le1$ 及 $K_0$ 的取值，上式至多为 $-10$。吸收 $4k^3U$，漂移至多为 $-k^4U+C U$。用停止的指数积分因子和 Fatou，结合 $\sup E U(\delta_t)<\infty$ 得 (5)。尤其 $\|k_t\delta_t\|_{L^2}\le C\sqrt D$，由 (5) 及前篇的 $E\delta_t^4\le C D^2$。

## 3. 联合抵消后没有任何随时长积累的误差

置 $m_p=A/6+p^2/6-\beta$，再取可观测向量
$$
 u=v\big(a_t^* k+k(J+m_p)-1,\ kp/6\big).
$$
由 (5)、逆矩及 Hölder，$\sup E\|u\|^2<\infty$。对 $k\delta$ 作 Itô 乘法。$d\delta$ 中的 $-k\delta^3/18$ 与 $\delta\,dk$ 中的 $+k\delta^3/18$ 逐时消失，剩余的 $\delta$ 和 $\delta^2$ 由 $u$ 同时匹配，交变差为 $-2D k\langle b,w\rangle dt/18$。得到原过程上的精确式
$$
 \boxed{\quad
 \langle u,d\psi-g(p)dt\rangle+\frac{2D}{18}k\langle b,w\rangle dt
  =\sqrt{2D}\big[k\,dB+\langle n,dW\rangle\big]-d(k\delta),\qquad
 n=u-k b+\delta k w/18 .
 \quad}                                                               \tag{6}
$$
左侧完全由非零模历史得出。右侧除端点外只有真实鞅，$\sup E\|n\|^2<\infty$ 仍由 (5) 和逆矩得出。式 (6) 没有时间积分的剩余力，也没有在条件律下独立重抽高噪声。

把左侧在 $[0,T]$ 积分再除以 $\sqrt{2DT}$，记所得观测为 $Z_T$。则
$$
 E[Z_T N_T]=\frac1T\int_0^T E k_t\,dt+O(T^{-1/2}),\qquad
 E|Z_T|^2\le C(1+T^{-1}) .
$$
因为 $B,W$ 正交，且 $\|k_t\delta_t\|_{L^2}\le C\sqrt D$。第一式的主项由 (5) 一致为正。对条件期望应用 Cauchy 得 (1) 左端。右端已由[非零模重建](NONZERO_ZH.md)第 3 节给出。

## 4. 每盒无限时及补充初态

只给 $[0,T]$ 记录时，将 $p$ 从时刻 0 起步，积分因子从 $L$ 起步，(6) 测试用 $[L,T]$。与 $N_T$ 配对时主项多乘 $\sqrt{1-L/T}$，端点误差为 $O((T-L)^{-1/2})$。固定盒后令 $T\to\infty$ 即得 (2)，若 $T\ge2L+2T_0$ 也已有统一常数下界。

给出 $X_0$ 后下界不变。为保留上界，用[非零模重建](NONZERO_ZH.md)第 3 节的纯零模变动，取 $\phi$ 在 $[0,T]$ 两端为 0，在 $[1,T-1]$ 为 1，端段线性接到 0。变动得分仍与 $\sigma(X_0,\mathcal P_{0,T})$ 正交，与 $N_T$ 的配对为 $\bar m(T-1)/\sqrt T$，二矩至多 $CT$。故丢失份额仍一致为正。

## 5. 适用边界

(6) 严格排除在整个非零模轨道层面将长窗均匀外场信息完全屏蔽的可能，也排除无损重建原零模驱动。这是原动力学的双边信息界。未证明非零模集体反馈对 $q$ 本身的静态放大有界，未把全历史得分与零模均值响应相等同，不能单独判定移动临界点。
