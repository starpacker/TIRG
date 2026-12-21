# 用得分方程消去带权速度矩

在原三维连续稳态上，反向漂移的带权二矩可完全改写为得分测试、真实多项式和正向漂移二矩的上界。固定正向价格逐项付费时，本方法不能将旧上端再降低十倍。此结论仅针对定价方法。

## 两个得分恒等式

沿用[原实坐标](../score_pde/PROOF.md)。令 $\mu$ 是真实不变密度，$S=\nabla\log\mu$，$v=B-S$，$L^-=\Delta+(2S-B)\cdot\nabla$。任取光滑参考密度 $\nu\propto e^\psi$，定义 $U_f=B-\nabla\psi,\ T=v-U_f,\ \ell=\log(\mu/\nu)$。假设 $\psi$ 及其所用导数至多多项式增长。记 $F=\operatorname{div} U_f+U_f\cdot\nabla\psi$。由 $T=-\nabla\ell$，
$$
 \mu\chi |T|^2=\mu \ell L\chi-\mu\chi F .
$$
证明为 $\mu\chi v\cdot T=\mu\ell v\cdot\nabla\chi$，$\mu\chi U_f\cdot T=\mu\chi F+\mu U_f\cdot\nabla\chi$，以及 $\mu\ell L\chi=\mu T\cdot\nabla\chi+\mu\ell v\cdot\nabla\chi$。非恒定权时不能删掉相对密度对数项。此式说明无权速度投影不能直接乘权延用。

为绕开未知的 $\ell$，取实方向 i 和任意非负多项式 w。真实伴随方程给
$$
 L^- S_i=\partial_i\operatorname{div}B+(\partial_iB)\cdot S.
$$
用 $L^-(S_i^2)/2$ 和对 S 的分部，得
$$
 \tfrac12\mu S_i^2 Lw
 =\mu w\big(|\nabla S_i|^2-\nabla S_i\cdot\partial_i B\big)
  -\mu S_i \,\nabla w\cdot\partial_i B .
$$
任取常数 $\lambda$，令 $M_i=\lambda e_i-\partial_i B$。展开非负的 $2\mu w|\nabla S_i+M_i/2|^2$，对 $\mu w\partial_i S_i$ 再分部，得到
$$
 \boxed{\ \mu[(2\lambda-L)w] S_i^2\le
 \mu\big(\tfrac12 w|M_i|^2+2\partial_i(M_i\cdot\nabla w)\big).\ }\tag{1}
$$
以上只需[真实得分正则性](../../research159/proof.md)。可同[带权分部](../six_defect/PROOF.md)先乘紧支撑截止平方，右端余项由得分的多项式增长控制。非负的平方项可用 Fatou 去掉截止。式 (1) 对各测试相加后，仅需总系数覆盖目标权。

## 正反向漂移和同一时刻的消去

设 $K=9,18,45,\ q=K+2.974,\ D_i=B_i+qX_i,\ D_i^-=2S_i-B_i+qX_i$。恢复单个复模，两实方向各付一半。写 $u=|X_i|^2,\ d=\operatorname{Re}(\bar X_iD_i)$，$y=X_0-.824,\ z=X_0,\ V=\|X_\perp\|^2,\ U=y^2+.115V,\ b=U^p$。记 $m=1+K+(z^2+V)/2$。展开反向平方并分部线性 S 项，
$$
 \mu b|D_i^-|^2=\mu\big[
 4b|S_i|^2+b|D_i|^2+4q^2 b u-4q b d-4b(q+m)+8b_V(d-2qu)\big].
$$
这里两实分量的平均 $\tfrac12\operatorname{div}_iD=q-m$，见 [score_direct](../score_direct/PROOF.md)。加上 $\mu L(2qbu)=0$ 恰好消掉 $4q^2 b u,\ -4q b d,\ -16q b_Vu$ 和 $-4qb$。取 $\varepsilon>0$ 得
$$
 \mu b|D_i^-|^2\le(1+\varepsilon)\mu b |D_i|^2
 +\mu\left[4 b|S_i|^2-4mb+
 u\left(2qLb+\frac{16(p\cdot.115)^2}{\varepsilon}U^{p-2}\right)\right].\tag{2}
$$
另一个一致性检验是取 $w=1,\lambda=q$。不对 $8b_Vd$ 作估计，先令 $b=1$，由 (1) 中的 $M_i=2q e_i-\partial_iD$ 与 $q-m$ 的抵消，得到
$$
 \mu |D_i^-|^2\le\mu |D_i|^2+\frac1q\mu\overline{|\partial_iD|^2},
$$
横线上标记一对实方向的算术平均。未将共轭腿当作独立样本。

## 全域核验

取 $H=(y-s)^2+d_0 V,\ w=H^j,\ 0<d_0\le1$。取实正交三角基，两方向上 $e_i^2$ 的平均为 1，$e_i\nabla e_i$ 的平均为 0，$|\nabla e_i|^2$ 的平均为 K。以下空间积分用归一测度，$k=\|\nabla X\|^2/V\in[9,81]$。由
$$
 M_i=(\lambda+1+K)e_i+\Pi[X^2e_i/2-.04\nabla X\cdot\nabla e_i],
$$
两方向平均后去掉最后一项的投影，置 $a=\lambda+1+K$，
$$
 \overline{|M_i|^2}\le
 a^2+a(z^2+V)+(z^4+10z^2V+243V^2)/4+.0016K kV=R.
$$
这里 $\int X^4=(z^2+V)^2+\|2z\phi+\phi^2-V\|^2$，$\phi=X_\perp$，$\|\phi\|_\infty\le\sqrt{122V}$。在 $8\overline{\partial_i(M_i\cdot\nabla w)}$ 中，导数作用于 M 的项和 Hessian 对角项共为
$$
 16jH^{j-1}[(z-.04K)(y-s)+d_0 V+d_0(\lambda+m)] .
$$
余项由 $32j(j-1)d_0 H^{j-2}\sqrt{uHR}$ 上包。当 $j\ge2$ 时以 $\eta=1/4$ 完成平方，得到
$\eta wR+(16j(j-1)d_0)^2uH^{j-3}/\eta$。对 $j=2$ 利用壳平均后的 $u/H\le1/(n_K d_0)$，$n_K=6,12,24$。其余因子均为立方群不变量。

[model.py](model.py) 中的 fish 行以非负权相加，逐点验证 $\sum x (2\lambda-L)w\ge b$。用 (1) 替换 (2) 中的 $4b|S_i|^2$，按上述公式得到多项式。加若干个正系数乘 $L H^l$，积分不变。非负系数的 mass、slot 行分别用 $y^{2i}(.115V)^r$ 及该项乘 u 覆盖这个多项式，按[已核对的标量及单模展开](../score_direct/common.py)付费。L 的上包用[谱端点凸组合](../tail_cv/REVIEW.md)。k 和壳平均 u 分别仿射，验证 $k=9,81$ 及 $u=0,V/n_K$ 即足够。所有象限按整数系数二分覆盖。候选搜索在 [offer.py](offer.py)，核验仅读取两个有理参数表。

## 结果和方法下限

从仓库根运行下式，对照 [checked.json](checked.json)。

~~~text
python -B -X utf8 goal03_dynamic/fisher/check.py
~~~

固定 $\varepsilon=.1$，K 为 9，p 为 3、4，(2) 分别给 1760.981、12593.201。共核验 518 和 374 个区域。原有上端分别为 849.950 和 8253.402，应继续保留原值。以上推导未调用加权速度矩的数值，旧表只用于比较。

若把 [正向 RMS 表](../force_review/rms.json) 中的数字 $c_{K,p}$ 单独作为 (2) 的第一项支付，且其余项依然以非负系数的 mass、slot 价格结算，则最终上端必至少为 $c_{K,p}^2$。把它除以旧上端的十分之一，K 为 9、18、45 时两阶的比值下端分别为 $(2.5148,3.6493)$、$(2.5388,3.4825)$、$(3.5009,3.4283)$。因此在这一类证书内只调整 Fisher 测试或提高多项式细分精度无法达到十倍压缩。十分之一只是本次比较目标。这不是实际二矩的下界，未排除正向力和其余多项式合并估计、改进正向力界或其他方法。没有新增抽样、物理轨迹、时间离散或初态替换。
