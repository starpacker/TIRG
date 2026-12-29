# 连续采样的方向信息率、最优错误率与跨段检验

**结论。** 固定原三维 M1、物理驱动、连续主动稳态和原相机。在 volume.md 的参数包络内，正帧距 $h\ge a/R^2$ 时，长片每帧 KL 率 $\kappa$ 与最优方向错误指数 $c$ 都存在。前 $n$ 帧给出含体积误差的双侧界。两指数不预设相等。用一组长度翻倍的相邻电影可以检验是否存在比五帧信息更快的检测途径，检验数只需按盒大小的对数增长，最长影片仍可能很长。

## 1　两种连续长片极限

所有量逐台相机计算。$p_n$ 是固定正驱动下连续 $n$ 帧正片密度，$q_n$ 是其倒片，$e_n$ 是正倒等先验最优错误率。记
$$
 I_n=D(p_n\|q_n),\qquad A_n=\int\sqrt{p_n q_n},\quad L_n=-\log A_n .
$$
$A_n$ 代表亲和度，不是相机名。$I_n,L_n$ 不减，$e_n$ 不增，因为平稳性使两臂均前缀相容。令 $B=B_R=C_aR^3$，可取 volume.md 式 (8) 的任何共同上界。则
$$
 \boxed{
 \kappa=\lim_{n\to\infty}I_n/n,\quad c=\lim_{n\to\infty}L_n/n
       =\lim_{n\to\infty}-\log(e_n)/n,\qquad
 |I_n-n\kappa|\le2B,\quad |L_n-nc|\le B .}                     \tag{1}
$$
并有 $2c\le\kappa,\ \kappa\le2B,\ c\le B$。更细的有限长度结果是
$$
 nc-B\ \le\ -\log(2e_n)
 \le nc+4B+\log(1+nc+2B)+C_{\rm abs}.                           \tag{2}
$$
工程时间的率为每帧率除以 $h$，物理时间还要另做时钟校准。

**证明。** 记相邻 $m,n$ 帧拼接密度比为
$r=p_{m+n}/(p_m p_n),\ \bar r=q_{m+n}/(q_m q_n)$。两者都在 $[e^{-B},e^B]$ 内。故
$$
 I_{m+n}=I_m+I_n+E_{p_{m+n}}\log(r/\bar r),\qquad
 e^{-B}A_mA_n\le A_{m+n}\le e^B A_mA_n.                        \tag{3}
$$
所有量有限，单帧 $p_1=q_1$。若 $|a_{m+n}-a_m-a_n|\le b$，将任意长度切成长度 $m$ 的段和余段，极限上、下端都在 $[(a_m-b)/m,(a_m+b)/m]$ 内。令 $m$ 增大即证极限存在与 (1) 中前两项的误差。$2L_n\le I_n$ 是 Jensen 不等式。

错误率由 $\int\min(p_n,q_n)=2e_n\le A_n$ 得到一侧。另一侧不能仅用 $2e_n\ge A_n^2/2$，那会损失两倍指数。按概率 $\lambda_n=\sqrt{p_nq_n}/A_n$ 取 $Z=\log(p_n/q_n)$。由反序，$Z$ 对称，$E e^{|Z|/2}\le2/A_n$。因此 $|Z|\le2(L_n+\log4)$ 的概率至少 $1/2$。把这一区间剖成至多 $C(1+L_n)$ 个长度不超过 1 的小区间。两个独立样本 $Z_1,-Z_2$ 落同一区间的概率由 Cauchy 至少为 $c_0/(1+L_n)$。两段**独立**同向电影的最优两倍错误率等于 $A_n^2 E e^{-|Z_1+Z_2|/2}$，所以真实连续 $2n$ 帧由 volume.md 式 (8) 有
$$
 2e_{2n}\ge e^{-B} A_n^2 c_1/(1+L_n).
$$
对任意 $n$ 向上取最近的偶数，使用 $c\le B$ 及 $L_m\le mc+B$，即得 (2)。误差只付体积和一个对数，故 $c$ 确为连续记录最优错误率指数。没有使用独立块假设。

**正性。** 在任一固定盒，若某个有限片 $p_m\ne q_m$，则 $c>0$。可取均值 $d>0$ 且 $|\psi|\le1$ 的有限片反序奇函数。将长片只保留等间隔的这些片段，片段间留出 $k$ 步。由 (1) 的核下端（见 volume.md），隐藏核作用于两个相对稳态绝对连续的分布后，总变差至多乘上 $1-e^{-B}<1$。给定有限段读数的端点后验均相对稳态绝对连续。故可以选有限 $k$，使每段评分在正放下给定已选过去的条件均值至少 $d/2$。倒放同理相反，因伴随核有同一下端。条件有界鞅差的指数界或逐段 Hoeffding 给两类错误均随保留段数指数下降。这个证明只为判别严格正性，$k$ 可能随盒剧烈增长，不将其用于 (1)–(2) 或下文跨盒估计。反之所有有限片相等则两率都为零。

## 2　长度翻倍时，哪一项可能给连续记录额外信息

取相邻两个 $m$ 帧块并记为 $x,y$。$r_m,\bar r_m$ 就是式 (3) 的 $m,m$ 拼接比。写
$$
 \begin{aligned}
 t_m(x)&=\sqrt{q_m(x)/p_m(x)},\qquad \ell_m(x)=\sqrt{p_m(x)q_m(x)},\\
 \Gamma_m&=\operatorname{Cov}_{p_{2m}}(t_m(x),t_m(y)),\\
 \Delta_m&=\iint \ell_m(x)\ell_m(y)
                    \big(\sqrt{r_m(x,y)}-\sqrt{\bar r_m(x,y)}\big)^2\,dx\,dy .
 \end{aligned}
$$
$\ell_m$ 未归一化。$E_{p_m}t_m=A_m$，$E_{p_m}t_m^2=1$，故 $|\Gamma_m|\le 1-A_m^2$，无需似然比高阶矩。$\Delta_m$ 单独检验跨段依赖在反序后有没有改变，可逆的强相关不会自动变成正费用。恒有
$$
 \boxed{\quad A_{2m}=A_m^2+\Gamma_m-\tfrac12\Delta_m,\qquad
 d_m=L_{2m}-2L_m=-\log\left(1-\frac{\Delta_m/2-\Gamma_m}{A_m^2}\right).\quad} \tag{4}
$$
确实，$\int\ell_m\ell_m r_m=E_{p_{2m}}t_m(x)t_m(y)=A_m^2+\Gamma_m$。倒片对应积分相同，因为变换 $(x,y)\mapsto(\operatorname{rev}y,\operatorname{rev}x)$ 保持权重。交叉项恰为 $A_{2m}$。故 $0\le\Delta_m\le2$。正的端点相关会抵消跨段方向差，负的相关则可能加强它。

**接入原隐藏传播。** 令 $\alpha_x$ 为给定正片 $x$ 的末帧全态后验，$\beta_y$ 为给定正片 $y$ 的首帧全态后验。由真实平稳 Markov 性，
$$
 r_m(x,y)=\iint \frac{p_h(u,v)}{\rho(v)}\alpha_x(du)\beta_y(dv),\qquad
 \bar r_m(x,y)=r_m(\operatorname{rev}y,\operatorname{rev}x).
$$
上式只用正向动力学。若 $f(u)=E[t_m(x)-A_m\mid u]$，$g(v)=E[t_m(y)-A_m\mid v]$，则
$\Gamma_m=\langle f,P_h g\rangle_\rho$。可以只控制这两种端点预测的有号配对，不用所有隐藏方向的混合时间。各读数和无噪隐藏态均保持原采样协议。

## 3　无全场小集逆常数的判据

令 $m_i=5\cdot2^i$。有两条精确的有限式
$$
 \frac{L_{m_k}}{m_k}
 =\frac{L_5}{5}+\sum_{i=0}^{k-1}\frac{d_{m_i}}{2m_i},\qquad
 \frac{I_{m_k}}{m_k}
 =\frac{I_5}{5}+\sum_{i=0}^{k-1}
    \frac{E_{p_{2m_i}}\log(r_{m_i}/\bar r_{m_i})}{2m_i}.          \tag{5}
$$
两列到无穷的误差分别不超过 $B/m_k,2B/m_k$。这是同一长片的不同块长检验。每项的符号和测度都保留。即使五帧 $I_5\asymp H_5$ 也不能替代两列余项的独立估计。

令 $H=E_{(p_5+q_5)/2}\{[(p_5-q_5)/(p_5+q_5)]^2\}$，$H/2\le1-A_5\le H$。若 $H\to0$，则 $L_5\asymp H$。定义
$$
 V=\sup_{k\ge0} L_{5\cdot2^k}/(5\cdot 2^k),\qquad
 M_*=\max\left\{\frac{L_5}{5},\ \sup_{i\ge0}\frac{(d_{m_i})_+}{2m_i}\right\}.
$$
于是
$$
 M_*\le V\le C M_*\big[1+\log_+(B/M_*)\big],\qquad
 V\le\sup_{n\ge1}L_n/n\le5V.                                     \tag{6}
$$
若 $M_*=0$ 按零理解。第一下端来自 $L_m\ge0$。上端由 (5) 把各正项按 $\min(M_*, B/(2m_i))$ 截取再求和。任意 $n$ 向上取最近的 $m_i$ 即得第二组不等式。

取可独立指定的标度 $S\to\infty$，$B\le S^{O(1)}$，并有一个预定信息标尺 $S^{-O(1)}\le b\le1$。令 $k_*$ 最小满足 $m_{k_*}\ge B/b$。仅需 $O(1+\log S)$ 个长度，最长 $O(5+B/b)$ 帧。由 (5)–(6)，
$$
 \boxed{
 \sup_{n\ge1} L_n/n\le b S^{o(1)}
 \quad\Longleftrightarrow\quad
 L_5\le b S^{o(1)},\quad
 \max_{0\le i<k_*}\frac{(d_{m_i})_+}{2m_i}\le b S^{o(1)} .}      \tag{7}
$$
空最大值取零。较长的所有项由体积余量自动支付。用 KL 替换 $L$ 并将 $B$ 换成 $2B$ 有相同结论。这里检验的是任意长度的每帧上端，强于只验一次目标错误率的必要成本。即便 $I_n/n$ 的极限已经很小，也不能直接推出 (7)。

## 4　检测成本与可提前停止的有限判定

固定 $0<\eta<1/2$。由全变差与亲和度的双侧比较，
$$
 e_n\le\eta\ \Longrightarrow\ L_n\ge l_-:=-\log(2\sqrt{\eta(1-\eta)}),
 \qquad L_n\ge l_+:=\log(1/(2\eta))\ \Longrightarrow\ e_n\le\eta .
$$
因此 (7) 立即给出所需连续块数 $N_\eta\ge b^{-1} S^{-o(1)}$，检测单位为原有连续五帧。要直接判断是否已到某个错误门槛，只须累计 (5) 第一列直至 $L_{m_k}$ 跨过相应的门槛。若 $L_{m_k}<l_-$，则 $N_\eta>2^k$；若 $L_{m_k}\ge l_+$，则 $N_\eta\le2^k$。

更局部地，定义 $G_m=\Delta_m/2-\Gamma_m$，$D_m=1-A_m$。在每次翻倍时
$$
 D_{2m}=2D_m-D_m^2+G_m .
$$
给出任意上包络 $g_m\ge(G_m)_+$，则
$$
 D_{m_k}\le m_k\left[D_5/5+\sum_{i<k}g_{m_i}/(2m_i)\right].      \tag{8}
$$
若右端低于 $1-e^{-l_-}$，该块数一定不够。式 (8) 在低信息阶段免除 $A_m^{-2}$ 和所有高阶密度比。若能在目标区间内证明 $G_m\ge0$，则 $A_{m_k}\le A_5^{2^k}$，故在 $H>0$ 时只需 $O_\eta(H^{-1})$ 块。允许负项时，一个充分条件是 (5) 第一列的有号部分和不低于 $l_+/m_k$。

**边界。** (1)–(8) 已适用于指定包络内的真实固定驱动。未得到实际跨盒的 $H$ 幂下端、$G_m$ 的所需符号或幂上端。尤其在 $n$ 只有 $H^{-1}$ 的量级时，(1) 中的 $B$ 仍能淹没常数误差阈值，不能靠大时间极限把连续和独立成本直接画等号。若用 $R$ 作标度，结论仅属截断族。若换成 $\xi$，须先独立验证所需的 $R$ 与 $\xi$ 的关系及物理时钟。这里没有改变原五帧开发盒的数值区间或重开确认集。
