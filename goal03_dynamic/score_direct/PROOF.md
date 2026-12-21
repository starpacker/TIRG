# 反向漂移的分部与逐壳约束

固定三维连续稳态，保留反向漂移平方中的有符号交叉项，可在原 [score_apply](../score_apply/static.py) 的基础上进一步降低两个壳的带权二矩。三个新上端如下。除表中三项外沿用上游较小值。

| $K_i$ | $p$ | 前一上端 | 新上端 |
|---:|---:|---:|---:|
|9|3|910.8094|849.9500|
|9|4|9010.9299|8253.4018|
|18|4|6140.0967|5384.6099|

## 实坐标分部

沿用 [得分方程](../score_pde/PROOF.md) 的 $y,V,U$。写 $z=y+.824,\ \delta=.115,\ U=y^2+\delta V,\ \chi=U^p$，$D_i=B_i+q_iX_i,\ D_i^-=D_i-2v_i$。固定单个非零复模，$X_i=(x_1+\mathrm i x_2)/\sqrt 2$，相应实向量以同样归一化投影。令 $u=|X_i|^2,\ d=\operatorname{Re}(\bar X_i D_i)$，$q=q_i$。一对实坐标中的 $\operatorname{div}_i D=2(1.974-\|X\|^2/2)$，因为两个正交三角基底平方和为 2，主动项取迹时二者梯度贡献相消。以 $S=\nabla\log\mu$ 表示得分，逐实坐标分部给
$$
 \mu\chi\operatorname{Re}(\bar S_iD_i)
 =-\tfrac12\mu\chi\,\operatorname{div}_iD-2\mu\chi_V d .
$$
因 $\sum_{s=1}^2 x_sD_s=2d$，导数项系数 2 不可省。用 $v=B-S$ 代入交叉项即得
$$
 \mu\chi |D_i^-|^2=4\mu\chi |v_i|^2+
 \mu\left[2\chi(z^2+V-3.948)-3\chi|D_i|^2+4(q\chi-2\chi_V)d\right].\tag{1}
$$
最后两个项配方后上包为 $\tfrac43 U^{p-2}(qU-2p\delta)^2u$。上游程序舍掉平方中的负交叉项与 $-7.896\chi$，在 $p=1$ 用 $u/U\le1/(2\delta)$。因此原回执的系数正确。[verify.py](verify.py) 对原十二项重组后逐条对照，同时用 [同刻矩](../collapse_review/TRANSFER.md) 展开的不同零模次数重新求和核对单模二矩。

## 合并标量与定向测试

可在 (1) 中加 $\mu L(fu)=0$，其中 $f=\beta\chi,\ \beta\ge0$。新增的被积量为
$$
 2f+u(Lf-2qf+8 f_V)+2f d .
$$
这里 $Lu=2-2qu+2d$，$2\nabla f\cdot\nabla u=8u f_V$。带入配方，除速度外代价至多为 $\mu(S+uR)$，其中
$$
 S=2\chi(z^2+V-3.948)+2f,\quad
 R=\frac{U^{p-2}}3[(2q+\beta)U-4p\delta]^2+Lf-2qf+8f_V .
$$
只为 $p\ge2$ 使用后续测试。取
$A=\sum a_{lm} y^{2l}(\delta V)^m,\ C=\sum c_{lm}y^{2l}(\delta V)^m$，
另取 $H_j=((y-s_j)^2+d_jV)^{m_j}$，所有 $a_{lm},c_{lm},d_j$ 及下式的 $b_j$ 非负。检验
$$
 A+uC-S-uR-\sum_j b_j LH_j\ge0.\tag{2}
$$
在积分前，利用壳对称将 u 换成壳总平方除以实维数 $n_i$，故只需考虑 $0\le u\le V/n_i$。这一步仅在其余因子均为立方群不变量后使用。按 [二维生成元上包](../tail_cv/REVIEW.md) 替换 L 项，在同一场上对应同一个谱端点混合。式 (2) 对 u 和谱端点的权重分别仿射，四个顶点逐一验证即足够。对 y 的正负与 V 的两类锥图，仍使用整系数细分证明。积分后只需支付 $\mu(A+uC)$，用上游的 Stein 矩按独立非负项计价。

最终三组 [有理参数](refined.json) 的 $\beta$ 都是零。因而实际收益仅用到了保留平方交叉、立方群平均以及不带 u 的真实标量测试。额外的带 u 测试未取得可归因的收益。早期参数搜索低估了导数项系数，当前证明和复算已用正确的 $2p\delta$ 重新验证全部方向。核对所给参数无需任何浮点优化。[refine.py](refine.py) 是修正后的备选参数搜索，使用多项式细分中的违反点补足约束，搜索输出可以不同。

从仓库根运行以下命令，与 [verified.json](verified.json) 对照。原路径、时间步和初始律均未变化。本页给出有限盒连续稳态的一组二矩上界，未证明时间核的符号或观测 KL 的标度。

~~~text
python -B -X utf8 goal03_dynamic/score_direct/verify.py
~~~
