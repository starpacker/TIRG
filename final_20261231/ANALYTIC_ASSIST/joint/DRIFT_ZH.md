# 只靠原过程的两条无外场记录检验联合抵消

沿用[联合有号界](SIGN_ZH.md)的记号。令 $f=q-Eq$，$b_0=Lq=\beta q-\int X^3/18+a\int|\nabla X|^2$。这两条时间记录取自同一原稳态过程，无须再施加校准外场或估计稳态得分。它们包含完整场的漂移信息，冻结相机本身未必能重构。对任意实 $\lambda$ 定义
$$
 \mathcal D_\lambda=\lim_{H\to\infty}\frac V{2H}
     \operatorname{Var}\left(\int_0^H (b_0+\lambda f)(X_t)\,dt\right).
$$
它按实际带符号积分计算。固定盒积分存在，不声称有限窗已逼近极限。

**定理。** 记 $A=c+\omega B_*$，任意 $\lambda>0$，若 $\mathcal D_\lambda<1$，则 $R_F>0$ 且
$$
 \boxed{\quad \lambda(R_a-h)
   \ge 2\left[\sqrt{\omega A(1-\mathcal D_\lambda)}-\omega\right] .\quad} \tag{1}
$$
特别取 $\lambda=1/\chi$，使瞬时的 $b_0+\lambda f$ 与 f 正交。在任意 $\chi\to\infty$ 的候选族，**不预设外场响应的符号或发散性**，有
$$
 \frac{R_a}{\chi}\to0\quad\Longrightarrow\quad
 \liminf\mathcal D_{1/\chi}\ge 1-\frac{1}{B_*+c/\omega_{\max}} .
$$
在 $\beta=.234$ 右端大于 .3169，在 $\beta=.15625$ 大于 .5136。若 $\limsup\mathcal D_{1/\chi}$ 低于相应门槛，则 $\liminf R_a/\chi>0$。原问题中 $VE[gJ_\psi]-E\langle A_{\rm field}-ge_0,w\rangle$ 的上界即由直接正载荷减去 (1) 里面得到的真实响应下界，其中 $A_{\rm field}=P|\nabla X|^2$。

### 证明

由稳态乘积恒等式 $E[b_0 f]=-D$。组合观测的中心化 Poisson 解是 $-f+\lambda\psi$，故
$$
 \mathcal D_\lambda=E\|\lambda u-e_0\|^2
 =1-2\lambda R_F+\lambda^2\chi T_q .
$$
也可将 $dq=b_0dt+\sqrt{2D}\,dW_0$ 直接积分。$q_H-q_0$ 的方差固定盒有界，除以 $\sqrt H$ 后消失。长窗里 $\mathcal D_\lambda$ 等于以 $\lambda\int f/\sqrt{2D}$ 预测原零模噪声增量的每单位时间均方误差。这个表示只需要过往的整体窗口，不要求在线预测未来噪声。

令 $y=\lambda R_F$，则 $\mathcal D_\lambda<1$ 保证 $y>0$。联合有号界给
$$
 \lambda(R_a-h)\ge A y+\omega(1-\mathcal D_\lambda)/y-2\omega .
$$
对正 y 取最小即得 (1)。$\omega$ 在表中每行质量范围都有严格正下界，故严格小于门槛的情形可给出一致正比率。

若想检测 $R_a/R_F$ 而非 $R_a/\chi$，可全实数优化
$$
 \inf_\lambda\mathcal D_\lambda=1-R_F^2/(\chi T_q).
$$
此处 $\chi T_q>0$，由 $(-L)\psi=f\ne0$ 保证。因此当 $|R_F|\to\infty$ 且 $R_a/R_F\to0$，即使优化后的最小误差仍须达到表中同一门槛。这一侧不要求知道 $\kappa$，对照[条件残差时钟](../joint_flux/SCHUR_ZH.md)，两种残差不能混用。

**尚缺。** 瞬时正交不保证 $\mathcal D_{1/\chi}$ 小。真实漂移可以有低频分量，而且不同于用同一边缘分布构造的标量模型。此处给出可证伪检验，没有宣称已测得该长窗方差。

