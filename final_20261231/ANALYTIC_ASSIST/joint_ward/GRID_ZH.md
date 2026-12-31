# 离散时滞上的预测误差矩阵，保留整条条件电流与跨模贡献

原 M1、实际固定驱动、零外场、三维尖球。与[复折扣矩阵](MEMORY_MATRIX_ZH.md)相配套，这里只取任意有限个真实时间点，**不需要积分到无穷远，也不要求整条缩放弛豫曲线收敛**。第一项不等式在固定盒精确成立。后两项有号判据用于 $\chi\to\infty$ 且网格时间与 $\chi$ 同阶的候选。

## 1　固定盒中每个时间格的噪声预算

记 $q=\int X$，$f=q-Eq$，$s^2=E f^2$，$Y=f/s$，$\chi=Vs^2$。给定实际时间间隔 H，取未来向量 $Y_i=Y(X_{iH}),\ i=1,\ldots,n$。用零时刻和以前的记录作任意平方可积预测 $\widehat Y_i$，定义
$$
 \Sigma_{ij}=E[(Y_i-\widehat Y_i)(Y_j-\widehat Y_j)] .
$$
允许使用整个当前初态，或者只用零模的有限个过去时刻。例如 $\widehat Y_i=\rho(iH)Y(X_0)$ 时，
$\Sigma_{ij}=\rho(|i-j|H)-\rho(iH)\rho(jH)$。$\rho$ 是真实归一化自协方差。预测不可使用未来增量。

记 $u_t=\partial P_t f$，$U_i=\int_0^{iH}u_tdt$，$Q_i=U_i/\chi$，$Q_0=0$。相应[穿越公式](CROSSING_ZH.md)的 $k_i,J_i$ 分别指时长 $iH$ 的方向穿越通量和隐流记忆。令
$$
 C_i(q)=\frac{k_i-J_i}{s^2}=E[Q_{i,0}\mid q],\qquad
 W_i=Q_i-C_i(q)e_0.
$$
$Q_{i,0}$ 是空间常量分量。$W_i$ 包含零模的条件波动及其它全部模式。对任意实数列或实 Hilbert 空间向量列 $v=(v_0=0,v_1,\dots,v_n)$，定义
$$
 T(v)_{im}=\begin{cases}
 v_{i-m+1}-v_{i-m},&1\le m\le i,\\
 0,&m>i.
 \end{cases}
$$
写 $[T(v)T(v)^*]_{ij}=\sum_m (T(v)_{im},T(v)_{jm})$，内积包含相应稳态期望。于是
$$
 \boxed{\quad
 \Sigma\succeq\frac{2\chi}{H}T(Q)T(Q)^*
 =\frac{2\chi}{H}\left[T(C)T(C)^*+T(W)T(W)^*\right].
 \quad}                                                       \tag{1}
$$
这里平方项保留了不同时间窗之间的相关符号。尤其对 $n=2$ 不能把两条阶跃响应分开计费。

证明用后向 Itô 公式，
$$
 Y_i= P_{iH}Y(X_0)+\frac{\sqrt{2D}}s
             \int_0^{iH}u_{iH-r}(X_r)\cdot dB_r .
$$
鞅项与零时刻以前的全部平方可积测试正交。故 $\Sigma$ 至少为鞅项的 Gram 矩阵。对任意实系数 $a_i$，其二次型由 Itô 等距及稳态给出
$$
 \frac2\chi\sum_{m=1}^n\int_{(m-1)H}^{mH}
    E\left\|\sum_{i\ge m} a_i u_{iH-r}\right\|^2dr .
$$
每格用时间 Jensen，下界为 $2\chi/H$ 乘 $\sum_m E\|\sum_i a_i T(Q)_{im}\|^2$。代入正交分解 $Q_i=C_i e_0+W_i$，所有含一个 C 和一个 W 的内积为零。证毕。

例如若 $\Sigma_{ii}=o(1)$ 且 $H/\chi=O(1)$，则该格及以前的所有 $j\le i$ 均有 $\|C_j\|_2+\|W_j\|_2=o(1)$。因为第 i 行支付了从 1 到 i 的**全部增量**，固定 i 时可累加。此结论即使在某个较早时刻 $\rho(jH)$ 已经很小时仍成立。

## 2　只用真实阶跃值的矩阵检验

取固定 n，$H/\chi\to\Gamma\in(0,\infty)$，$\chi\to\infty$，令 $\Sigma$ 也表示其有限子列极限。取归一化阶跃极限
$$
 r_i=\lim E\int Q_i=\lim [1-\rho(iH)-E J_i/s^2],
 \qquad a_i=\lim E\int |\nabla X|^2 Q_i .
$$
这些量在进一步子列上总能取到。确实取零预测由 (1) 得 $Q_i$ 二范数有界，主动场也有一致二矩。记 $R=T(r),\ A=T(a)$，采用[两次平移](../joint_flow/CENTERED_ZH.md)的 c，必要时沿子列取极限，$c\ge.0105$。取 $B=4.16$（全窗）或 $8.36$（$\beta\le.15625$）。则
$$
 \boxed{
 \begin{aligned}
 \Sigma&\succeq\frac{2\cdot1.0865}{\Gamma} R R^\top,\\
 \Sigma&\succeq\frac{2 B}{\Gamma}
       \left[R R^\top-\frac{A R^\top+R A^\top}{2c}\right].
 \end{aligned}}                                                 \tag{2}
$$
第一式用外场阶跃约束真实隐流。第二式联合扣除主动阶跃的有号信息。第 1 节对预测器没有要求最优，故可以将两式与任意给定的预测方法相配。

证明对任意固定实系数 $b_i$，令 $v=\sum_i b_i Q_i$，$F=E\int v,\ G=E\int |\nabla X|^2 v$。记 $\mathcal A=L+(Db)^*$ 为梯度生成元，其中 b 是实际漂移。由[脉冲上界](CROSSING_ZH.md)，
$$
 \mathcal A v=\chi^{-1}\sum_i b_i(u_{iH}-e_0),
 \qquad \|\mathcal A v\|_{L^2}=O(\chi^{-1/2}),\quad \|v\|_{L^2}=O(1).
$$
因此和[复折扣矩阵](MEMORY_MATRIX_ZH.md)第 2 节完全相同，真实涨落间隙与两次平移对任意这样的 v 给
$$
 E\|v\|^2\ge1.0865 F^2-o(1),\qquad
 E\|v\|^2\ge B F^2-(B/c)F G-o(1).
$$
在 (1) 的每个 m 上取 $v=\sum_i t_i T(Q)_{im}$，其中 t 是二次型的任意固定实测试向量。先对这一个线性组合取界，再将 m 相加，即得 (2)。

## 3　两个时滞已严格强于两个对角项

以下仅展示检验力度。取 $n=2$，$\rho(H)\to0$，$\rho(2H)\to1/2$。这种两点相关与正定性相容，例如归一化相关曲线 $2^{-|t|/2}(1+\cos(\pi t))/2$，不声称是实际 M1 的极限。以 $Y(X_0)$ 作最优线性预测，有 $\Sigma=\operatorname{diag}(1,3/4)$。

取 $\Gamma=4$，$g^2=1.0865$。若两窗平均隐流都退到次阶，则 $r=(1,1/2)$，此处略去固定第零项。代入 (2) 第一式，左边减右边为
$$
 \begin{pmatrix}
 1-g^2/2 & g^2/4\\
 g^2/4 & 3/4-5g^2/8
 \end{pmatrix}.
$$
两个对角项都严格为正，但 $t=(-1/2,1)$ 的二次型为 $1-g^2<0$。更定量地，对任意实际 $r_i$，(2) 强制
$$
 1\ge (g^2/2)[(r_2-3r_1/2)^2+r_1^2],\qquad
 (5/2)r_1-r_2\le 2/g .
$$
由真实穿越关系，必须有
$$
 \boxed{\quad
 \liminf_R\frac{(5/2)E J_1-E J_2}{s^2}\ge 2-2/g>.0812 .
 \quad}                                                       \tag{3}
$$

另取 $\Gamma=4B/g^2$，并假设两个窗的平均隐流都退到次阶。现看 (2) 第二式。只检验两个对角项仍允许两个主动响应都消失。但同一个 t 给 $R^\top t=(-1,1)$，$A^\top t=(a_2-3a_1/2,a_1)$，故
$$
 \boxed{\quad (5/2)a_1-a_2\ge c(2-2/g^2)>.00166 .\quad}           \tag{4}
$$
两例均只使用指定的两个相关值，无需把任一有限窗当成静态极限。对于实际问题，还需要检验真实候选的时间尺度和相关信息。[check_grid.py](check_grid.py) 用有理数核对矩阵与有号余量。没有新增物理积分或访问确认集。
