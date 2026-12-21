# 保留梯度能量的真实流速矩

固定原有限盒连续主动稳态。在高梯度场上才付最弱的曲率代价，可收紧六个中心零模传播中反向漂移的加权矩。三个壳的 $\mu U^4 |D_i^-|^2$ 上端分别从 31645、14355、7022 降到 16416、6844、2876。结果不决定相机信号的方向。

## 得分方程

记 $S=\nabla\log\mu,\ v=B-S,\ L^-=\Delta+(B-2v)\cdot\nabla$，导数矩阵以输出为行。沿用 [Hodge 场](../hodge/PROOF.md) $U_f$ 与 $C=B+Q(X-.824e_0)-U_f$。令 $T=v-U_f,\ F=C\cdot U_f$。由 $\operatorname{div}_\mu v=0$ 和 $\operatorname{div}_\gamma U_f=0$，
$$
 \operatorname{div}T+(B-2U_f)\cdot T-|T|^2=-F.
$$
因 $T'$ 和 $B'-U_f'$ 对称，求梯度得
$$
 L^-T+(B'-U_f'-U_f'^\top)T=-\nabla F.
$$
若全场以 $\chi T$ 测试，源项可去掉导数，
$$
 \mu\chi\, T\cdot\nabla F=\mu\chi F(F-T\cdot U_f)-\mu F T\cdot\nabla\chi.
$$
这是由 $\operatorname{div}_\mu T=-F+T\cdot U_f$ 得到的。此式会引入 $F^2$，用四次权时总次数可达 18。以下直接合回 v，避免评估该高阶矩。

置 $\Omega=B'-B'^\top=v'-v'^\top$。对原散度方程求梯度，用 $\nabla\operatorname{div}v=\Delta v-\operatorname{div}\Omega$，得到
$$
 L^-v+B'v=\operatorname{div}\Omega+\Omega S.
$$
以 $\chi v$ 测试，对右侧分部并完成平方，
$$
 \mu\chi(\|v'-\Omega/2\|_F^2-v\cdot B'v)
 =\tfrac14\mu\chi\|\Omega\|_F^2+
 \mu v\cdot\Omega\nabla\chi+\tfrac12\mu|v|^2L\chi .
$$
截断与去截断同[带权流守恒](../six_defect/PROOF.md)，四次权只增加有限多项式幂。以下仅使用这个等式，未假定逐壳的非对角漂移交叉项为正。

## 逐场曲率

写 $y=X_0-.824,\ \phi=X_\perp,\ V=\|\phi\|^2,\ A=\langle\phi,K\phi\rangle,\ U=y^2+.115 V$。取 $0\le c_0\le .32$。对任意实场 u，$t=\langle u,Ku\rangle$。由 [122 模带限卷积](../stein_perp/PROOF.md)，
$$
 -u\cdot B'u=\|u\|^2+t+\tfrac12\int X^2u^2-.02\langle\nabla X,\nabla(u^2)\rangle
 \ge c_0|u_0|^2+\sum_{m\ne0}(1+c(A)K_m)|u_m|^2,
$$
$$
 c(A)=1-.03058\sqrt A-.0004 A/(1-c_0).
$$
确实，非零部分的卷积代价为 $.03058\sqrt A\,t$，零模交叉 $.04\sqrt A|u_0|\sqrt t$ 由 $(1-c_0)|u_0|^2$ 及余项支付。取 $A\le475$。用正奇数 $b=1,3,\ldots,21$ 在区间 $[b(b-2),b(b+2)]\cap[0,475]$ 上以 $(b+A/b)/2$ 上包根号，所得下界仍非负。超过 475 时取根号上端 22 和固定 $A=475$ 计算曲率，另减 $.065A\|u\|^2$。这是因为 $\|u\|_\infty\le\sqrt{123}\|u\|$，故交叉项至多为 $.04\sqrt{123A}\|u\|\sqrt t$，完成平方所需系数不超过 $.0492/(.03058\cdot21+.0004\cdot475)<.065$。记所得分段下界为 $\underline c$。

## 旋度与点态证书

取 $H=y^2+dV,\ \chi=H^j,\ j=3,4$。由[旋度作用](../weighted_cv/PROOF.md)，$\|\Omega\nabla H\|^2\le4H(.15+d/2)\|\Omega\|_F^2$。任取 $e>0$，用 $e\chi\|v\|^2$ 吸收一次速度项。给定目标壳 K 和槽标记 $t=1_{K_m=K}$，用非目标下界 $c_0$、目标下界 $1+K\underline c(A)$，有
$$
 \mu\sum_m\left(\big[(1-t)c_0+t(1+K\underline c(A))-e\big]\chi-\tfrac12 L\chi\right)|v_m|^2
 \le D(j,d,e),
$$
$$
 D=\tfrac14 C_{j,d}+\frac{j^2(.15+d/2)}e C_{j-1,d}
 +.065\max(1,d/.115)^j b_{j,475},\qquad C_{j,d}=\mu H^j\|\Omega\|_F^2.
$$
尾项 $b$ 沿用 [原完整尾积分](../six_defect/PROOF.md)，四次权仍有效，因为 $R^{(8+2j)/4} e^{-.012R}/[\sqrt R(.453R-1476)]$ 在 $R\ge10000$ 递减。

[prices.py](prices.py) 对 $C_{j,d}$ 用同一 [Stein 耦合](../stein/PROOF.md)，将 $\Omega$ 作为场的线性函数分为高斯项与位移项。高斯零模与非零模独立，非零高斯长度与旋度用 Hölder。位移记为 W，$s=\|W\|,\ w=\|W_\perp\|,\ T_K=\langle W,KW\rangle$。由逐模系数 $\|\Omega(W)\|_F^2\le6.8832T_K$ 和 $T_K\le81w^2$，m 个旋度腿中可支付任意 $f\in[0,m]$ 条梯度，代价为 $6.8832^{m/2}T_K^{f/2}(9w)^{m-f}$。若另有 a 个零模和 b 个非零模位移，取 $\theta=(a+b+m)/r,\ h=\min(b+m,2\theta),\ f=\min(h,m)$。再用 $w^2\le T_K/9$ 支付 $h-f$ 条。其余按[混合矩方向估计](../collapse_review/TRANSFER.md)的 $E s^{r-2-2i}w^{2i}T_K$ 与 $E s^r$ 分配，非负幂条件为 $b+m-h(1+i)\ge0$。

对每个目标幂 p，[check.py](check.py) 验证 [params.json](params.json) 的非负组合。将各测试的左侧系数乘相应权重后求和，再加 $a_0+t a_1-tU^p$，证明逐点非负。真实 $L\chi$ 的上端取 [tail_cv](../tail_cv/REVIEW.md) 的谱端点凸组合。固定 y 与 V，所得多项式在每个曲率段内对 A 仿射，域为 $9V\le A\le81V$ 与该段的交。故只需验两条斜边和段界上的常 A 边。有限区间 $l\le V\le h$ 用 $V=(l+h x)/(1+x),\ y=\pm3s$ 清分母，两变量非负。无界段斜边先平移 V 下端，再按原四张锥图覆盖。常 A 边的 $A/V$ 由两谱端点之差中的 V 因子消去。对非目标槽，曲率与 A 无关，直接验证两个谱端点。所有覆盖用整数系数二分，边界由连续性保留。

除以壳大小 $n_K=6,12,24$，单个复模式满足
$$
 \mu U^p|v_i|^2\le (a_0\mu|v|^2+\sum x_jD_j)/n_K+a_1\mu|v_i|^2 .
$$
全场和单模零阶沿用 [原上端](../six_defect/weighted.json)。用 $D_i^-=D_i-2v_i$、[正向漂移矩](../force_review/rms.json) 与三角不等式后和 [原反向漂移上端](../collapse/estimate.json) 取小。一阶保持原反向上端，二至四阶均改善。上游假设未增添经验事件，未生成样本或引入初态、时间步替代。

从仓库根运行以下命令核对 [checked.json](checked.json)。参数提案由 offer.py 与 pick.py 产生，核验不需浮点优化。pilot.py 保留早期带壳投影的试算，未用于认证。

~~~text
python -B -X utf8 goal03_dynamic/score_pde/check.py
~~~
