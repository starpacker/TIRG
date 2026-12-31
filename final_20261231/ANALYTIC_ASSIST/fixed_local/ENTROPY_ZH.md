# 从共同噪声压缩到全态对数 Sobolev 与静态全向量界

沿用 [逐路径矩阵估计](QUENCHED_ZH.md) 的记号和结论。取充分大 $R$，$\ell=1+\log V$，$\gamma=\gamma_R=c e^{-C\sqrt\ell}\le1$，$G=I-.065 K$，$H=G^{-1}$，$D=1/V$，$\beta=-\tau\ge0$。$\mu$ 为真实稳态，$P_t$ 表示真实标量转移。

**结论。** 存在绝对常数 $b_*>0$，在
$$
 0\le\beta\le b_*\gamma
$$
有
$$
 \operatorname{Ent}_\mu(f^2)\le C(D/\gamma)E_\mu\|\partial_X f\|^2,\qquad
 \|P_{C/\gamma}\|_{L^2(\mu)\to L^4(\mu)}\le1 . \tag{1}
$$
这里 $\operatorname{Ent}(g)=E[g\log(g/Eg)]$。对任意可依赖完整场和位置的静态 $u$，
$$
 E_\mu[\|Xu\|^2+D\|\partial_Xu\|_{\rm HS}^2]\ge c_1\gamma E_\mu\|u\|^2. \tag{2}
$$
式 (2) 连空间梯度费用也不需要。在这个趋零窗口内，(1)–(2) 是真实全态和静态形式的结论，未推广到固定 $\beta>0$。特别地，正修正 $\gamma$ 来自上篇整个质量窗的随机流估计，这里的**净**收缩和熵不等式才需要小 $\beta$。

## 1. 张量化的距离浓缩

先取 $\beta\le\gamma/4$。任意 $n$ 个独立副本的直积过程，用 $\|z\|_{H,n}^2=\sum_{j=1}^n\|z_j\|_H^2$，$P_t^{[n]}$ 表示直积转移，稳态为 $\mu^{\otimes n}$。上篇式 (10) 取 $q=2$，同步第二矩收缩逐坐标相加，非整数时间用粗界。因此对任意 1-Lipschitz 的实函数 $F$，有
$$
 \operatorname{Lip}_{H,n}(P_t^{[n]}F)\le C e^{-\gamma t/4}. \tag{3}
$$
固定点出发，对 $P_{T-s}^{[n]}F(X_s)$ 用真实转移鞅。其二次变差至多
$$
 2D\int_0^T \|\partial_X P_{T-s}^{[n]}F\|^2 ds\le C_0 D/\gamma .
$$
这是点态界，因为 (3) 是任意两点的 Lipschitz 估计，$G\ge.935 I$。由指数鞅及有限盒遍历，稳态下 $F-EF$ 为代理方差 $C_0 D/\gamma$ 的次高斯量。可先取光滑有界函数，再对 Lipschitz 函数截断逼近，稳态矩保证极限。

故对任意 $\mu^{\otimes n}(B)\ge1/2$，存在 $c_2,C_2>0$ 独立于 $n$，使
$$
 E_{\mu^{\otimes n}}\exp\!\big[c_2(\gamma/D)d_{H,n}(\cdot,B)^2\big]\le C_2. \tag{4}
$$
确实，距离为 1-Lipschitz 且有至少一半质量为零，下尾界先给平均距离至多 $C\sqrt{D/\gamma}$，再用上尾界积分即可。

## 2. 用真实漂移的单边增长把浓缩变成超收缩

对同一对初态 $x,y$，令 $U$ 从 $x$ 按原律出发，$Z$ 从 $y$ 同噪但加漂移 $v_s=(U_s-Z_s)/(T-s)$。逐副本的共同度量给
$$
 \|U_s-Z_s\|_{H,n}\le e^{\beta s}(1-s/T)\|x-y\|_{H,n},\qquad
 \int_0^T |v_s|^2ds\le e^{2\beta T}\|x-y\|_{H,n}^2/T .
$$
因确定性能量上界，Girsanov 改测度合法，$Z_T=U_T$，且 $Z$ 在新测度下有原律，见 [原末窗耦合](../response/MIXING_ZH.md) 第 2 节。对旧测度相对新测度的密度作二阶矩估计，指数鞅给
$$
 |P_T^{[n]}f(x)|^2\le P_T^{[n]}|f|^2(y)
 \exp\!\left(\frac{e^{2\beta T}}{2DT}\|x-y\|_{H,n}^2\right). \tag{5}
$$

取 $T=L/\gamma$，先取固定 $L$ 足够大，再取 $0<b_*\le1/4$ 使 $e^{2b_*L}/L\le c_2$。对 $\|f\|_2=1$，集合 $B=\{P_T^{[n]}|f|^2\le2\}$ 的概率至少为一半。将 (5) 在 $B$ 内取下确界，平方积分并用 (4)，得 $\|P_T^{[n]}\|_{2\to4}\le (4C_2)^{1/4}$。此上界与 $n$ 无关。在 $f=f_0^{\otimes n}$ 上取 $n$ 次根并令 $n\to\infty$，就得原单个半群的 $2\to4$ 范数至多 1。

## 3. 真实稳态的对数 Sobolev

在 $1\to1$ 与 $2\to4$ 间插值，得 $\|P_T\|_{p(\theta)\to q(\theta)}\le1$，其中
$$
 1/p=1-\theta/2,\qquad 1/q=1-3\theta/4.
$$
对有界非负密度在 $\theta=0$ 求右导数并利用不变性，得到 $\operatorname{Ent}_\mu(P_T g)\le(2/3)\operatorname{Ent}_\mu(g)$。没有对非可逆半群假设自伴性。

对任一点初态，$X_T$ 是 Brownian 路径的 Cameron–Martin Lipschitz 映射，其系数至多 $C\sqrt{DT}\,e^{\beta T}$，由共同度量和 Gronwall 得到。高斯对数 Sobolev 作用于 $f(X_T)$ 得
$$
 P_T(f^2\log f^2)-(P_T f^2)\log(P_T f^2)
 \le C DT e^{2\beta T} P_T\|\partial_X f\|^2.
$$
也可用转移鞅熵恒等式和逐路径梯度粗界证明。积分后左边为 $\operatorname{Ent}_\mu(f^2)-\operatorname{Ent}_\mu(P_T f^2)$，至少为 $\operatorname{Ent}_\mu(f^2)/3$，故得 (1)。截断及闭包延拓到形式域。

## 4. 静态全向量

由 (1) 的常数扰动得 Poincaré 常数 $C D/\gamma$。固定位置 $y$，在真实稳态轨道上用 [末窗热噪声](../response/TRUE_ADAPTIVE_ZH.md) 第 1 节。由平移不变性以及稳态四阶矩上界，固定小 $h>0$ 可使稳态平均下的 $Q_h\le10^{-3}$。该处梯度鞅、Cauchy 和有号重叠的证明直接对稳态起点取联合期望，得到 $E X_T(y)G_h\ge\sqrt{h/2}$，其中 $G_h$ 为标准正态。也可按起点对原重叠误差取平均，使用平方根凹性。令 $u=u(X_T,y)$，则
$$
 \sqrt{h/2}|Eu|\le \sqrt{E X_T(y)^2|u|^2}
     +(3 E X_T(y)^4)^{1/4}\sqrt{\operatorname{Var}_\mu u}.
$$
加回方差、用 Poincaré 并在空间积分即得 (2)。所有推导为解析估计，无新增物理积分、抽样或确认集访问。
