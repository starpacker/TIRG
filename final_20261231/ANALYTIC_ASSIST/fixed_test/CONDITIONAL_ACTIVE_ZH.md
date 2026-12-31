# R113 的直接主动通量在整个质量窗严格为正

沿用主线 [R113](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md) 的原 M1，$D=1/V,\ V=R^3,\ \beta=-\tau\in[0,.234]$，$a=.18\sqrt3$，零外场、原球截断。记 $q=\int X,\ m=E q,\ s^2=\operatorname{Var}(q),\ \chi=Vs^2$。空间平均归一。令
$$
 G=\int|\nabla X|^2,\qquad A=P|\nabla X|^2,\qquad
 g(q)=E[G\mid q],\qquad k(q)=-p(q)^{-1}\int_{-\infty}^q (u-m)p(u)du .
$$
这里 $p$ 是真实 q 边缘密度。以下结论不需要可逆、响应符号或条件 Gibbs 假设。全程只做解析和确定性代数复核。

**定理 1。** 对每个固定 $M>0$ 有常数 $c_M>0$，使充分大 R 时
$$
 \operatorname*{ess\,inf}_{|q|\le M} g(q)\ge c_M,\qquad
 \boxed{\quad \liminf_{R\to\infty}\ \inf_{\beta\in[0,.234]}
 \frac{E[g(q)k(q)]}{s^2}>0.\quad} \tag{1}
$$
第一式涵盖零模边缘密度极低的区域。第二式不需要慢分布、标准化密度收敛或典型窗口转移。这里是原主动场的直接投影 $g$，没有把 R113 的组合系数 $\Omega$ 当作逐 q 正量。

**定理 2。** 固定盒长时 Poisson 解 $\psi=(-L)^{-1}(q-m)$，$u=\partial\psi$，$\bar u(q)=E[u_0\mid q]$，$w=u-\bar u(q)e_0$。注意 $w$ 保留了零模在固定 q 下的随机涨落。记 $j=b-D\partial\log\rho$，$J_\psi(q)=E[j_0\psi\mid q]$。对任意实系数 $\sigma$，
$$
 \begin{aligned}
 R_a+\sigma R_\tau
 &=V E[(g-\sigma q)k] - V E[(g-\sigma q)J_\psi]
       +E\langle A-ge_0-\sigma(X-qe_0),w\rangle . \tag{2}
 \end{aligned}
$$
当 $\sigma=0$，在 R112 引用的无权矩窗内，最后一个反馈的绝对值在大盒中至多 $4.9\|w\|_{L^2(\mu\times dx)}$。因此若 $R_a=o(\chi)$，则
$$
 \liminf\left\{\frac{V E[gJ_\psi]}{\chi}
                 +4.9\frac{\|w\|_{L^2(\mu\times dx)}}{\chi}\right\}>0 . \tag{3}
$$
在 R113 正规窗口条件与标准化二阶矩一致可积时，下极限至少 $.344$。在其余质量区间，(3) 的系数可统一改成 27。这里对消磁使用 $R_a=o(\chi)$，没有将 $R_F$ 和 $\chi$ 等同。第 5 节另给出以 $R_F$ 作分母的结论。

## 1. 任意指数速度的小梯度概率上界

取 $Q=\int X^4$，$W=C_0+9G/2-\beta\|X\|^2/2+Q/72\asymp1+Q$，取 $C_0$ 使 $W\ge1$。由 R108 的逐状态估计，$\|\partial W\|^2\ge c W^{3/2}-C$，$\|b\|^2\le C(\|\partial W\|^2+W)$，$LW\le-\|\partial W\|^2/2+CW$。故对固定足够小的 $\theta>0$，
$$
 \frac{L e^{\theta V W}}{\theta V e^{\theta V W}}
 \le -c_1 W^{3/2}-c_1\|b\|^2+C_1 .
$$
在充分大固定阈值以上右端至多为 $-1$。对指数函数值作导数从 1 降到 0 的凹截断，再稳态积分和取极限，得 $E_\mu e^{\theta V W}\le e^{C V}$。此处与 [Stein 尾部估计](../fixed_bias/STEIN_TAIL_ZH.md) 第 1 节相同。再沿原稳态路径，对
$$
 \exp\!\left[\theta V W(X_t)+\theta V\int_0^t(c_1\|b(X_r)\|^2-C_1)dr\right]
$$
用局部非负超鞅性质，得
$$
 \Pr\left(\int_0^1\|b(X_t)\|^2dt>L_0\right)
 \le e^{(C-cL_0)V}. \tag{4}
$$
这只给时间积分的体积速度指数尾，不需要逐时刻漂移平方有相同尾界。

对任意 $H>0$，下面证明可以选定 $\delta_H>0$ 使
$$
 \Pr_\mu(G\le\delta_H)\le e^{-H V} . \tag{5}
$$
先由 (4) 选 $L_0$ 使超限概率至多 $e^{-(H+1)V}$。令 $\vartheta$ 为漂移平方积分达到 $L_0$ 的首次时刻，在 $[0,1]$ 以适应控制 $b(X_t)\mathbf1_{t\le\vartheta}/\sqrt{2D}$ 做 Girsanov 变换。在新测度下，直到停时为止 $X_t=X_0+\sqrt{2D}\widetilde W_t$，而原测度对新测度的密度二矩至多 $e^{V L_0/2}$，因为控制平方积分至多 $V L_0/2$。故未超限且 $G(X_1)\le\delta$ 的事件在原测度的概率至多为
$$
 e^{VL_0/4}\left[\sup_x\Pr\big(G(x+\sqrt{2D}\widetilde W_1)\le\delta\big)\right]^{1/2}.
$$
取物理频率 $1/2\le |k|\le1$ 的真实实坐标，其数目 $d_R\ge c V$。上式中的事件要求这些坐标的移位标准高斯平方和至多 $2\delta V$。对每一坐标有 $E e^{-t(N+h)^2}\le(1+2t)^{-1/2}$，故方括号至多 $e^{2t\delta V}(1+2t)^{-d_R/2}$。取 $t=1/\delta$，再令固定 $\delta$ 充分小，就得到 (5)。在停时恰为 1 的路径上同样有终点的高斯表示。

## 2. 分母和条件化不能吞掉任意指数速度

对任意固定 M，先证 $p(q)\ge e^{-C_M V}$ 在 $|q|\le M$ 几乎处处成立。这里给出一个路径平移证明。从实际稳态出发，固定实数 $h$，定义
$$
 X_t^h=X_t+th e_0,\qquad
 H_t(h)=[h e_0+b(X_t)-b(X_t+th e_0)]/\sqrt{2D},\qquad
 Z(h)=\exp\left[-\int_0^1 H_t(h)\cdot dW_t-\tfrac12\int_0^1\|H_t(h)\|^2dt\right].
$$
则对有界非负测试 f，有 $E f(q)=E[ Z(h) f(q(X_1)+h)]$。固定 h 时先在有界球截停 Girsanov。新测度下 $X^h$ 在停时前服从原方程，原方程非爆炸使停时前退出概率随半径趋无穷而消失，由此指数为真鞅。初始分布不变。

取固定 $L>M+10$。主动项对常数平移不变，故 $H_t(h)=\sqrt V\sum_{i=1}^3 h^i U_i(X_t,t)$，其中各 $\int_0^1 E\|U_i\|^2dt\le C$，只需实际四阶矩。由 Itô 等距及 Markov，可取一个概率至少 $1/2$ 的事件，使 $|q(X_1)|\le10$，各 $\int\|U_i\|^2$ 与 $|\int U_i\cdot dW|$ 同时以固定常数控制。这里用 $E q^2\le12$。故在该事件上，所有 $|h|\le L$ 均有 $Z(h)\ge e^{-C_L V}$。联合可测版本用同一组随机多项式系数定义。将固定 h 的恒等式对 $[-L,L]$ 积分，并在积分中作普通变量代换得到
$$
 2L p(q)=E[\mathbf1_{\{|q-q(X_1)|\le L\}}Z(q-q(X_1))]
$$
对几乎所有 q 成立。因此获得所需下界。此处没有用依赖未来的随机位移作 Girsanov。

另一方面，令 $p_{\rm bad}(q)=p(q)\Pr(G\le\delta_H\mid q)$。事件 $G\le\delta_H$ 与零模坐标无关，故沿零模分部，得到
$$
 \|p_{\rm bad}\|_\infty\le\int|p_{\rm bad}'|
 \le(E_\mu|S_0|^2)^{1/2}\Pr_\mu(G\le\delta_H)^{1/2}\le C V e^{-HV/2}.
$$
$S_0=\partial_q\log\rho$ 是全场 score 分量。最后一步用全场 Fisher 恒等式 $D E\|S\|^2=N(9\bar k+E\|X\|^2/6-\beta)$。选 $H>2C_M+2$，比较分母，就在整个紧区间得到 $g(q)\ge\delta_H/2$。这证明 (1) 第一式。特别地，不必先假设标准化零模具有光滑极限才能得到正的实际条件主动载荷。

## 3. Stein 正通量的全局下界

固定充分大 M，由 (4) 之前的稳态指数界有 $E[(1+q^2)\mathbf1_{|q|>M}]\le C e^{-c V}$。又 $s^2\ge1/E|S_0|^2\ge c/V^2$，由零模分部即可，无需更强的体积界。取 $F(q)=(q-M)_+-(-q-M)_+$，由 Stein 恒等式，
$$
 E[k(q)\mathbf1_{|q|>M}]=E[(q-m)F(q)]\le C e^{-c V}=o(s^2).
$$
故 $E[gk]\ge c_M (s^2-o(s^2))$，即 (1) 第二式。由于 $g\ge0$，没有大幅值区域的负贡献需要假定消失。同理，$E[|q| k]/s^2$ 一致有界，故对某个统一但未显式化的 $\sigma_0>0$，所有 $|\sigma|\le\sigma_0$ 时第一条标量通量 $E[(g-\sigma q)k]/s^2$ 仍有严格正下界。

若另用 R113 正规窗口的条件 $G_f>.344+o(1)$、$s\to0$、标准化密度局部一致收敛至正连续密度及标准化二阶矩一致可积，则
$$
 \liminf E[g k]/s^2\ge .344,\qquad E[q k]/s^2=m+o(1).
$$
第一式在典型窗口内按 R113 的 $\kappa=k/s^2$ 逼近为正连续函数，使用加权 $G_f$ 下界，再由非负性扩大窗口。第二式用 $q=m+s Z_0$，$\kappa p_{Z_0}$ 的尾质量由 $Z_0^2$ 的一致可积性控制，再用上段的固定物理尾控制 $|q|k$。故对有界 $\sigma$，第一条磁性混合通量至少为 $.344-\sigma m-o(1)$。这两条式子中的 $Z_0$ 表示标准化零模。

## 4. 两项实际反馈的独立估计

[R113 的通量式](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md) 给 $D\bar u+J_\psi=k$，固定盒的 Poisson 解存在性见同目录 RESPONSE_WARD_ZH.md 第 1 节。直接把 $R_a+\sigma R_\tau=E\langle A-\sigma X,u\rangle$ 在 $q$ 上作正交分解，即得 (2)。这条分解绕开了四次漂移与乘性噪声的条件协方差，保留了真实主动扰动的响应。

**空间和场适应项。** 在原球带宽下有确定性不等式
$$
 \int|\nabla X|^4\le5\int X^2|\nabla X|^2 . \tag{6}
$$
对任意单位实空间方向 $\theta$，用撇表示沿该方向的导数。带宽 1 使 $\|g''\|_4\le\|g\|_4$，可用 BOCHNER_UPPER_ZH.md 第 4 节的绝对收敛平移公式两次，方向不必与晶轴重合。因此
$$
 3\int g^2(g')^2=-\int g^3g''\le\int g^4 .
$$
再令 $g=X'$，有
$$
 \int (X')^4=-3\int X(X')^2 X''
 \le3\sqrt{\int X^2(X')^2}\sqrt{\int (X')^2(X'')^2},
$$
从而 $\int(X')^4\le3\int X^2(X')^2$。方向在三维单位球面平均，二、四次方向矩分别为 $1/3,1/5$，得到 (6)。

设 $G_0=E G$，$A_2=E\int X^2|\nabla X|^2$。由 [R112](https://github.com/starpacker/TIRG/blob/research/critical-field-calibration-20261227/final_20261231/ROUND_112_COHERENT_MAGNETIC_SIGN/REPORT_ZH.md) 引用的真实稳态矩界，沿其适用的深负候选序列 $G_0\ge.344-o(1), A_2\le4.81+o(1)$，故
$$
 E\|A-ge_0\|^2\le5A_2-G_0^2\le23.931664+o(1)<4.9^2 .
$$
若在更宽参数区不使用 R112 矩界，则保持 $\sqrt{5A_2-G_0^2}$，由 $4A_2=E\|\nabla X^2\|^2\le4 E\int X^4\le576$ 可统一取 27。对混合质量项，误差系数另加 $|\sigma|\sqrt{E\|X-qe_0\|^2}$ 即可。

**非平衡 current-memory 项。** 另有体积一致的估计
$$
 |E[(g-\sigma q) J_\psi]|
 \le C(1+|\sigma|)\sqrt{s}\,\|\psi-E[\psi\mid q]\|_{L^2(\mu)} . \tag{7}
$$
先用 [Stein 尾部估计](../fixed_bias/STEIN_TAIL_ZH.md) 的条件四阶界和 $G\le\|X\|^2$ 得 $g(q)^2\le C(1+q^4)$。记 $b_0=\langle b,e_0\rangle$。取 $P_0(q)=\int_m^q(1+y^4)dy$，由 $E L(P_0 b_0)=0$ 得
$$
 E[(1+q^4)b_0^2]=-E[P_0 L b_0]-D E[P_0'' b_0+2P_0'\partial_q b_0]\le C(s+D).
$$
确实 $|P_0|\le C|q-m|(1+|q|^4)$，$L b_0=\langle (Db)^T e_0,b\rangle+D\Delta_X b_0$ 的任意固定阶矩一致有界，因为 $(Db)^T e_0=\beta e_0-PX^2/6+2aKX$，$D\Delta_Xb_0$ 仿射，且 R108 控制全局漂移与场矩。其余多项式项同理。

沿零模的终端平移给
$$
 -S_0(X_1)=E\left[(2D)^{-1/2}
 \int_0^1 (e_0-t Db(X_t)e_0)\cdot dW_t\ \middle|\ X_1\right].
$$
这可由第 2 节固定平移在零点分部，或沿用 [终端平移分部](../response/WEIGHTED_SCORE_ZH.md)。因为 $Db\,e_0=\beta e_0-PX^2/6$，四次鞅矩界与 R108 给 $E S_0^4\le C D^{-2}$。因此 $D^2 E[(1+q^4)S_0^2]\le CD$。合并 $j_0=b_0-D S_0$，并由 $D\le C s$ 得 $E[(1+q^4)j_0^2]\le Cs$。原稳态边缘流 $E[j_0\mid q]=0$，所以在 $J_\psi$ 中可先减去 $E[\psi\mid q]$，用 Cauchy 即得 (7)。

于是由 (1)–(3)，在无正规假设时，若 $R_a=o(\chi)$ 且 $\|w\|_{L^2(\mu\times dx)}=o(\chi)$，则
$$
 \liminf \|\psi-E[\psi\mid q]\|_{L^2(\mu)}/s^{3/2}>0.
$$
这里仅用 (3) 中的有限统一系数，取 27 亦可。若该条件振幅为 $o(s^{3/2})$，则需要 $\|w\|/\chi$ 有正下界。没有将这两个反馈视为同一个量。

## 5. 只以真实外场响应作尺度的显式代价

沿任意满足 [真实均方场下界](../fixed_bias/ENERGY_ZH.md) 及 R112 无权矩界的深负候选序列，令 $|R_F|\to\infty$，定义
$$
 r=z-6\beta,\quad z=E\|X\|^2,\qquad
 \Delta=\frac{\|u-R_F e_0\|_{L^2(\mu\times dx)}}{|R_F|}.
$$
这里的中心化是全局常量，区别于第 4 节按 q 条件化的 $w$。有
$$
 \boxed{\quad \liminf\Delta\ge .184,\qquad
 R_a/R_F\to0\ \Longrightarrow\ \liminf\Delta\ge .190.\quad} \tag{8}
$$
不假设 $R_F$ 的正负，也不需要 $\chi$ 与 $R_F$ 同阶。

推导如下。沿子列取所有有界矩的极限，此后本段省略极限记号。均方场定理给 $r\ge.8$。由 BOCHNER_UPPER_ZH.md 式 (2) 的 Fisher 与加权迹不等式，大盒极限有
$$
 G_0\ge g_*(r)=\frac{(3/4)^2(4\pi/3)}{5.4+r/6}.
$$
令 $d=E\int X^4-z^2$。径向平衡和 $E\int X|\nabla X|^2\le\sqrt{dG_0}/2$ 给，对 $\ell=.21$，
$$
 d\le\frac{18(4\pi/3)+72\beta^2+6\beta r-r^2-
 (162-81a^2/(4\ell))g_*(r)}{1-\ell}.
$$
右端在 $\beta=.234$ 最大，对 r 为凹函数。取 $x=r-.8\ge0$，用 $.8$ 处切线有
$$
 d\le18.78+2.24 x,\qquad
 G_0\ge .4258-.013x,\qquad z G_0\ge .8\cdot .4258 .
$$
最后一步由 $z\ge r$ 与 $r g_*(r)$ 递增。由 R111 静态常平移 Ward，$E\langle PX^2,u\rangle=6+6\beta R_F$。因此 $r\le\sqrt d\,\Delta+o(1)$，即得第一项。把该配对与 $A$ 的配对以系数 $1/4$ 相加，记 $F=X^2+|\nabla X|^2/4$，$\bar F=z+G_0/4$。无需对 $X^2$ 作四范数投影。由 (6)
$$
 E\int(F-\bar F)^2
 \le d+\tfrac12(A_2-zG_0)+\tfrac1{16}(5A_2-G_0^2)
 \le 22.52+2.24x.
$$
另一方面
$$
 r+G_0/4-R_a/(4R_F)\le
 \sqrt{22.52+2.24x}\,\Delta+o(1).
$$
消磁时左侧下界为 $.90645+.99675x-o(1)$，和分母平方根之比在 $x\ge0$ 递增，故得到 (8)。等价的有号约束是，在有界畸变子列上
$$
 \liminf R_a/R_F\ge
 \inf_{x\ge0} 4\big(.90645+.99675x-\sqrt{22.52+2.24x}\,\limsup\Delta\big).
$$
特别地，若 $\limsup\Delta\le.19$，真实主动响应与外场响应的比值有严格正下界。尚未证明原模型满足这个畸变上限。式 (8) 使用实际 Poisson 梯度。

**范围与复核。** 定理 1 的常数是存在性结果，不能写成逐 q 的 $.344$。定理 2 中的 $4.9$ 及第 5 节数值使用 R112 引用的无权矩窗，其他区间有无条件系数 27。正规典型窗结果沿用 R113 的窗口与密度条件。尚未排除真实 current-memory 或场适应反馈抵消。脚本 check_active.py 仅检查有理常数与代数。
