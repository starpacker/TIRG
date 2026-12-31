# 一项可直接用于 R115 的二择，真实可观测时钟或全局磁性载荷

原 M1，$0\le-\tau\le.234$，零外场，原驱动和尖球，真实稳态。沿用 [R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md)。写 $G=\int|\nabla X|^2$、$\chi=V s^2$、$s^2={\rm Var}(q)$、$\kappa=k(q)/s^2$、$E\kappa=1$。$T_m=\chi E\kappa^2$ 为边缘可逆参照的时钟，$T_q$ 为真实有号 Green–Kubo 时钟，$T_{\rm abs}$ 是对**真实**自协方差先取绝对值再积分并除以 $s^2$。定义真实有限窗量
$$
 T_\triangle(H)=\frac{H}{2s^2}{\rm Var}\Big(H^{-1}\int_0^H q_t\,dt\Big) .
$$

**结论。** 沿任何满足 $\log(1+T_{\rm abs})=o(V)$ 的序列，包括任意幂律的真实绝对积分时钟，都有
$$
 \boxed{\quad\liminf E[G\kappa]\ge .3459,\qquad
              \liminf E[\Lambda\kappa]\ge 6.02447112.\quad}       \tag{1}
$$
第二式的 $\Lambda$ 是 [正交形变](ORTHOGONAL_WARD_ZH.md) 的标量载荷。两式均不需要 $s\to0$、极限密度、典型窗口或标准化矩的一致可积性。相同结论在 $\sup_{H>0}T_\triangle(H)$、$T_{\rm pred}$ 或 $T_m$ 中的**任一个**次指数时成立。这里 $T_{\rm pred}$ 只用 $E[q_t-m\mid q_0]$ 的积分平方，定义见 [真实观测时钟](../fixed_test/OBSERVED_CLOCK_ZH.md)。

反之，如果其中任意一个载荷低于相应阈值一个固定正数，则沿该子列存在 $\delta>0$，所有充分大盒都有
$$
 T_m,\quad T_{\rm pred},\quad \sup_{H>0}T_\triangle(H),\quad T_{\rm abs}
 \quad\ge\quad e^{\delta V}.                                   \tag{2}
$$
这时不仅标量模型慢，原零模的真实有限窗也存在指数级记忆。没有把这些非负量与有号 $T_q$ 混同。

## 证明

由 [单时刻热梯度界](THERMAL_ZH.md) 的有理证书，$E_xG(X_{T_0})>.34591$。保留 $.00001$ 的间隙，在该文末节高斯集中中取阈值 .3459，得到 $P_\mu(G<.3459)\le e^{-2cV}$，某个 $c>0$ 与质量和盒长无关。因 $\kappa\ge0$，
$$
 E[G\kappa]\ge .3459\left(1-e^{-cV}\sqrt{T_m/\chi}\right),\qquad
 E[\Lambda\kappa]\ge17.4168 E[G\kappa].                           \tag{3}
$$
该步直接是 Cauchy 与逐场配方。若仅假设 Stein 加权概率 $\kappa\,d\mu$ 相对于 $\mu$ 的熵为 $o(V)$，以二元事件的熵收缩也足够。单个固定盒中的核二矩有限性由 [真实物理尾](../fixed_test/STEIN_CLOCK_ZH.md) 保证。

由零模得分，$\chi\ge c_0>0$，再用 [可观测时钟估计](../fixed_test/OBSERVED_CLOCK_ZH.md)
$$
 T_m\le C V T_{\rm pred},\qquad
 T_m\le C V(1+\log V)\sup_H T_\triangle(H)
 \le C V(1+\log V)T_{\rm abs} .
$$
代入 (3) 得到 (1)–(2)。特别地，若 $T_q$ 与 [条件切片 Rayleigh 比](../fixed_test/HIDDEN_COST_ZH.md) 都次指数，则由 [反向时钟约束](../fixed_test/STEIN_CLOCK_ZH.md) 式 (7) 得同样结论。只知 $T_q$ 不足以单独执行这一步。

## 约束要抵消的两条真实反馈

取 $g(q)=E[G\mid q]$，$A=P|\nabla X|^2$，$u=\partial\psi$，$w=u-E[u_0\mid q]e_0$。选择第一条直接主动响应分解。若有 (1) 的任一时钟条件，且 $R_a=o(\chi)$，则
$$
 \liminf \left(\frac{V E[g J_\psi]}{\chi}
 -\frac{E\langle A-g e_0,w\rangle}{\chi}\right)\ge .3459 .       \tag{4}
$$
在 [直接主动载荷](../fixed_test/CONDITIONAL_ACTIVE_ZH.md) 的 R112 无权矩窗，第二项绝对值至多 $4.9\|w\|_2/\chi$。即使不使用该无权矩窗，全质量区可取 27。若使用第二条正交形变分解，(4) 的左边改成该文相应的条件电流、零模波动和高分量组合，阈值换为 6.02447112。两条是同一物理量的不同分解，不能相加。

所以一旦寻找通常的幂律临界族，无须先验证所有典型窗的径向传递，便已有必须抵消的定量载荷。但主动响应可由真实电流记忆和模式反馈共同承担，若临界质量中心移动也须计入相应响应。这里未排除这一剩余可能。
