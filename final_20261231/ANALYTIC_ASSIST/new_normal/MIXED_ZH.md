# 原稳态必须支付的混合累积量，以及对高斯临界机制的排除

沿用[割线定理](SECANT_ZH.md)的真实模型和记号。以下均为原稳态 $\mu$ 的**无权**约束。$m=E q,\ x=q-m,\ s^2=E x^2,\ \chi=Vs^2$，置
$$
 B_c=F-c A/6,\qquad \epsilon_0=.004/24=1/6000 .
$$

## 1. 等时真正的混合项

有下列不含任何纯零模高次累积量的有号下界，无需慢时间假设，
$$
 \boxed{\quad E[x B_m]-\tfrac16\operatorname{Cov}(x^2,A)
 \ \ge\ \epsilon_0 s^2+s^4/72-D .\quad}                               \tag{1}
$$
事实上对 $x^2$ 用真实生成元，
$$
 E[x B_m]=E[x^2\lambda(m)]-D,\qquad
 \lambda(m)=A/6-\beta+(q^2+qm+m^2)/18.
$$
原稳态有 $E\ell=E[A/6+q^2/24-\beta]>\epsilon_0$。直接完成平方，
$$
 E[x^2(q^2+qm+m^2)]
 = \tfrac34 m^2 s^2+E[x^2(x+3m/2)^2]
 \ge \tfrac34 m^2 s^2+s^4 .
$$
代回即得 (1)。特别是把任意偏度、任意双峰或任意重尾都留给 $q$ 自身，也不足以抵消其实际回复力。

用 $p,j,n$ 表示非零保留波数，$\kappa$ 表示原稳态联合累积量。因 $X_p=\psi_p$ 与任一纯零模函数不相关，(1) 的左侧正好等于
$$
 \sum_p (a|p|^2-m/6)\kappa(x,\psi_p,\psi_{-p})
 -\tfrac1{18}\sum_{p+j+n=0}\kappa(x,\psi_p,\psi_j,\psi_n)
 -\tfrac16\sum_p\kappa(x,x,\psi_p,\psi_{-p}).
$$
这给出混合三、四次的实际符号门槛，没有用 Gaussian 配对代替真实联合律。

## 2. 真慢模式必须在正时滞上得到反馈

若 $\chi\to\infty$，且任一固定物理时长 $t$ 有 $E x_0 x_t/s^2\to1$，则可去掉 (1) 左侧第二项，
$$
 \boxed{\quad \liminf E[x B_m]/s^2\ \ge\ \epsilon_0 .\quad}          \tag{2}
$$
证明只需把 $x^2$ 的权冻结到固定窗口起点。对任一固定 $t$，
$$
 E|x_t^2-x_0^2|\le2s(2s^2-2E x_t x_0)^{1/2}=o(s^2).
$$
由[尖球证明](WICK_SHELL_ZH.md)第 4 节的指数尾界，$U=9\|\nabla X\|^2/2+\int X^4/72$ 在充分大固定阈值外有任意固定幂矩至多 $C e^{-c V}$。故上式乘上 $|\ell(X_t)|$ 后仍是 $o(s^2)$，用 Cauchy 支付尾部和 $E x_0^4=O(1)$ 即可。固定区间平均时同样由有界收敛成立，因为 $s^2\gg D$。取割线定理 (5) 的固定长窗，Markov 性给
$$
 E[x_t^2\ell(X_t)]=E[x_0^2\fint_0^T\ell(X_u)du]+o(s^2)\ge\epsilon_0 s^2+o(s^2).
$$
用 $\lambda(m)\ge\ell$ 得 (2)。没有假定标准化 $x^2/s^2$ 一致可积。

更强地，取任意 $T=T_R\to\infty$ 使
$$
 \fint_0^T(1-E x_0x_t/s^2)dt\to0 .
$$
只要所有固定时长相关系数趋于 1，即可经对角化取出这种窗口。记 $\bar B_{m,T}=\fint_0^T B_m(X_t)dt$。则
$$
 \boxed{\quad
 \liminf E[x_0\bar B_{m,T}]/s^2\ge \epsilon_0,\qquad
 \liminf\operatorname{Var}(\bar B_{m,T})/s^2\ge\epsilon_0^2 .\quad}   \tag{3}
$$
对真实 $q$ 方程积分后与 $x_0$ 配对，布朗增量均值项为零，边界项绝对值至多 $2s^2/T$，剩下 $E\fint x_0 x_t\lambda_t(m)dt$。同样用指数尾界和时间 Cauchy，可把 $x_t$ 换成 $x_0$，误差为 $o(s^2)$。其后用任意初态长窗及 $\lambda_t(m)\ge\ell$。第二式由 Cauchy 得到。故若有真实临界慢化，正反馈不能仅集中在等时或几个固定物理时刻。

## 3. 即使配准实测谱，高斯非零模也不够

令 $c_p=E|\psi_p|^2$。取中心高斯非零模过程 $\psi^{\rm G}$，用真实非零模的全部二点函数作为其协方差，仅作比较。固定时间有
$$
 \operatorname{Var}_{\rm G} B_c
 =2\sum_p(a|p|^2-c/6)^2c_p^2
  +\tfrac1{54}\sum_{p+j+n=0}c_p c_j c_n
 \ \le\ C\sum_p c_p^2                                               \tag{4}
$$
对有界 $c$ 一致。因为二次与三次正交，三次和中内部配对必留下零根而不存在，跨组配对有 $3!$ 个。对双和固定 $n$ 用 Cauchy，再用 $\sum c_n=EA=O(1)$。时间平均的比较方差也不超过右端，由 Jensen 即得，允许任意真实二点记忆。

若沿候选序列 $\chi\to\infty$，且
$$
 \sum_{p\ne0} c_p^2=o(s^2)
 \quad\Longleftrightarrow\quad
 \sum_{p\ne0}\chi_p^2=o(V\chi),\qquad \chi_p=V c_p ,                   \tag{5}
$$
则高斯比较方差是 $o(s^2)$。与此相对照有两项原模型结论。

* 不需任何慢化，取割线定理 (3) 的锚 $b$，它由 $H$ 上下有界和 $E q^2=O(1)$ 知一致有界。由该文 (4)，
$$
 \liminf \frac{\operatorname{Var}_\mu B_b-\operatorname{Var}_{\rm G} B_b}{s^2}>0 .
$$
* 在第 2 节的慢窗条件下，用真均值 $m$ 即可，且
$$
 \liminf \frac{\operatorname{Var}_\mu\bar B_{m,T}
              -\operatorname{Var}_{\rm G}\bar B_{m,T}}{s^2}
 \ge\epsilon_0^2 .
$$

两个差都只来自至少含一组三至六次非高斯累积量的项，后一式还要求这些项在时间平均后持续。这排除了仅靠放大二点谱、再对非零模作 Gaussian 配对来产生临界性的机制。并非单纯声明有限盒分布非高斯。

例如 $\chi\asymp R^{2-\eta}$ 且 $\chi_p\le C |p|^{-2+\eta}$ 对全部非零保留波数成立，$-1<\eta<2$，即蕴含 (5)。把格点按整数半径分壳，有
$$
 \sum_{p\ne0}\chi_p^2\le C R^{4-2\eta}\sum_{n=1}^{\lceil R\rceil} n^{-2+2\eta}
      =o(R^{5-\eta}).
$$
这一谱假设用于示例，模型并未被强制赋予相应指数。即使 (5) 成立，真正的非高斯混合回传仍有可能达到 (1)–(3) 的门槛。以上没有证明其不能达到，也未构造临界稳态。
