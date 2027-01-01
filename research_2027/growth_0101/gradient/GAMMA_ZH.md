# 被删块的瞬时漂移上界

沿用[联合下界](JOINT_ZH.md)的原始参数、实块和 $P_*=P_B^{\rm snap}$。记 $L$ 为长波投影、$H$ 为剩余投影，$b_x=Lb(X)$，$b_Y=Hb(X)$，$v=b-D\partial\log\rho$。把另一帧的长波也补回时，第二次短时方向 KL 增量为 $\Gamma_B=V E\|Lv\|^2$，见[原始双帧式 (5)](../../collective_0101/analysis/RAW_ZH.md)。

**结论。** 令 $x_*=Ex$，$F(Y)=L b(x_*+Y)$。两个深点 $\beta=.15625,.234$ 及整个 $[0,.234]$ 均有
$$
 \boxed{\qquad
 \Gamma_B+V E\|b_x\|^2+V E\|F\|^2
       \le C\big(\chi_B+\sqrt{V P_*}\big)
       \le C'\big(H_B+\sqrt{V P_*}\big) .
 \qquad}                                                            \tag{1}
$$
式 (1) 中的根号项只用剩余场快照能预测的方差。如果换成全方差，会丢掉单帧无法预测的部分与任何剩余场函数正交这一事实。这里的 $\Gamma_B$ 与 $\Delta_B$ 是不同的方向信息增量。

## 1. 交叉稳态等式

用准确定义在原坐标上的生成元 $\mathcal L$。对 $Y$ 的向量函数写 $\mathcal L F=\partial_Y F\,b_Y+D\Delta_Y F$，其中 $\Delta_Y$ 是场坐标 Laplacian。令 $h=x-m$，$m=E[x\mid Y]$。由于两组坐标的热噪声正交，把 $\mathcal L$ 作用于 $\langle x-x_*,F(Y)\rangle$ 没有交叉二阶项。按原稳态取期望并将 $h$ 与 $Y$ 函数分开得
$$
 E\langle b_x,F\rangle
 = - E\langle m-x_*,\mathcal L F\rangle
   - E\langle h,\partial_Y F\,[b_Y-Hb(x_*+Y)]\rangle .                 \tag{2}
$$
后一项来自被删块对剩余漂移的真实反馈。未将 $Y$ 视为自治过程，$\mathcal L F$ 也不必只依赖 $Y$。

## 2. 一致估计

写 $Q=\int X^4dy$，空间积分为概率 Haar 测度。由原场径向矩和固定维实 Fourier 投影，$\|x_*\|\le C$，$\|x\|_\infty+\|\nabla x\|_\infty\le C\|x\|$。以下界逐态成立，
$$
 \begin{aligned}
 \|b(X)-b(x_*+Y)\|&\le C(1+\sqrt Q)\|x-x_*\|,\\
 \|\partial_Y F\|_{\rm op}&\le C(1+\sqrt Q),\qquad
 \|D\Delta_Y F\|\le C(1+Q^{1/4}).
 \end{aligned}                                                       \tag{3}
$$
第一式将三次差提取一个长波差并用空间上确界，主动项用带内一阶导数的二范数收缩。第二式逐输出基 $e$ 配对。导数的三次项为 $-(x_*+Y)^2e/6$ 的投影，主动项和输入导数配对时用 $\|e\|_\infty\le C$。最后一次求迹时，$H$ 内规范实基 $e_i$ 的逐点 $\sum_i e_i^2$ 与 $\sum_i|\nabla e_i|^2$ 都是 $O(V)$，二次场导数只有 $-(x_*+Y)e_i^2/3+2a|\nabla e_i|^2$ 的投影。

由[原势能尾界](../../collective_0101/analysis/RARE_ZH.md)可取固定充分大 $M$ 使 $E[(1+Q)^k\mathbf1_{Q>M}]\le C_k e^{-cV}$，这里仅需有限个固定 $k$。还需 $E[(1+Q)\|b(X)\|^2]\le C$。为完整起见，置
$$
 U=9\|\nabla X\|^2/2+Q/72,\qquad A=\partial_X U=9KX+PX^3/18 .
$$
$K$ 是物理负 Laplacian，$P$ 是原球投影。$\|A\|^2\ge Q^{3/2}/324$ 由与 $X$ 配对得到。带限给 $\|\nabla X\|_4\le C\|X\|_4$，只需对导数符号作光滑紧支外延后周期化卷积。故 $\|b+A\|^2\le C(1+Q)$，$D\Delta_X U\le C(1+\sqrt Q)$，Young 不等式给 $\mathcal L U\le -\|A\|^2/2+C$。对 $(1+U)^2$ 取稳态方程，
$$
 E[(1+U)\|A\|^2]\le 2CE(1+U)+2D E\|A\|^2 ,
$$
充分大盒可吸收末项。这与 $Q$ 的矩界给所需估计，所有有限盒的多项式测试均可先截断。由 (3) 得 $E\|\mathcal L F\|^2\le C$。

再由 (3) 与势能尾，
$$
 E\|b_x-F\|^2 + E\|\partial_Y F\,[b_Y-Hb(x_*+Y)]\|^2
       \le C\chi_B/V+C e^{-cV}.
$$
在 $Q\le M$ 直接用长波方差，在补集用 $\|x-x_*\|^2\le C(1+\sqrt Q)$。由 (2) 和 $H_B\le\chi_B$，
$$
 V|E\langle b_x,F\rangle|\le C\sqrt{V P_*}+C\chi_B+C e^{-cV}.
$$
代入 $\|b_x\|^2+\|F\|^2=2\langle b_x,F\rangle+\|b_x-F\|^2$，再用 $|\Gamma_B-V E\|b_x\|^2|\le C$、$\chi_B\ge c$ 与 $P_*\le CV$，即证 (1)。

[核验脚本](check_gamma.py)在有限维有旋转流的精确平稳 Gaussian 模型中检查 (2)、归一化及第一行平方展开。该检验没有提供真实场的大盒数值。式 (1) 对 $P_*,\Delta_B$ 同时广延的情形仍容许 $\Gamma_B$ 广延，单独使用不能判定临界性。
