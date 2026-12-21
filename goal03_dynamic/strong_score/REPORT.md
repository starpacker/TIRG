# 非零模耗散如何限制十阶历史

**在原三维连续稳态盒中，强制保留真实梯度耗散和方向兼容性后，A 的全部六零模分量绝对上端降至 $3.497233\,10^{-5}$。其余十阶历史与五帧均值的符号仍未确定。**

2026-12-21 · [联合积分](combine.json) · [每项价格](units.json) · [前一版有符号恒等式](../balance/REPORT.md)

## 去掉典型场限制

对十二个有符号面对角方向，把方向导数的频率约束与乘积场每个输出频率能分配到的平方能量结合。[四阶加权三角多项式](../burn_stein/PROOF.md)的 183 组 Fourier 系数和 2475 个实系数均独立核验。结果是原生成元在任意场 X、实切向量 u 上都服从
$$
  -u\cdot DB(X)u\ge \|u\|^2+\alpha\langle u,Ku\rangle,\qquad\alpha=.66871 .
$$
这比只在三个坐标轴上使用[单变量最佳常数](../burn_plus/PROOF.md)的 .51275 更强。全局不等式有两个用途。一是沿同一 [Stein 耦合](../stein/PROOF.md) 直接限制位移的联合矩。二是给真实概率流的带权方程提供一致的梯度耗散，免去高场尾切分。

## 旋度项的两类输出

记 $Y=X_0-.824,\ V=\|X_\perp\|^2,\ U=Y^2+.115V$。对 $H=(Y-s)^2+dV,\ \chi=H^j$，由[速度方程](../score_pde/PROOF.md)，
$$
 E\sum_l [(1+\alpha K_l)\chi-L\chi/2]|v_l|^2
 \le E[\chi\|\Omega\|_F^2/4+v\cdot\Omega\nabla\chi],
\quad \Omega=DB-DB^\top,\quad v=B-\nabla\log\mu .
$$
此处 $L$ 为生成元，$\nabla\chi$ 是 123 维场导数。置 $J=I+\alpha K$。旋度反对称，逐真频率枚举给
$$
 \|\Omega e_0\|^2\le a\|\Omega\|_F^2,\quad
 \|J^{-1/2}\Omega e_0\|^2\le a_1\|\Omega\|_F^2,\quad
 \|J^{-1/2}\Pi_\perp\Omega\|_{\rm op}^2\le a_2\|\Omega\|_F^2,
$$
其中 $a=.15,\ a_1=15000/5516551,\ a_2=50000/701839$。前两项来自每个非零频率 $K_l^2/625$ 除以该频率对旋度平方的系数，第二项另除以 $1+\alpha K_l$。第三项用非零频率至少 9 和反对称矩阵成对的奇异值。对零输出单独使用 $\Omega_{00}=0$，非零输出对 $Y-s,\sqrt{dV}$ 作 Cauchy。对 $e_0',e_+>0$ 的 Young 配方，右端交叉项至多为
$$
 \chi(e_0' |v_0|^2+e_+\|\Pi_\perp v\|_J^2)
 +j^2 H^{j-1}\|\Omega\|_F^2
 \left[\frac{a_1+d a_2}{e_+}+\frac{d a}{e_0'}\right] .
$$
非目标模保留 $\min(1-e_0',(1+9\alpha)(1-e_+))$，目标壳 K 保留 $(1+\alpha K)(1-e_+)$，用到 $e_+\le1$。每份[有理计划](plan.json)把若干上述不等式与既有总速度、单壳速度平方上端按非负权求和，左端系数逐点覆盖目标壳的 $U^p$，其余模覆盖零。按[谱两端的生成元多项式](../tail_cv/REVIEW.md)和正负径向锥验证，再除以实壳大小。[source.py](source.py)将结果代回得分分部、正向力和[标记静态对偶](../score_direct/PROOF.md)。[独立程序](../strong_static/score_audit.py)从两变量生成元重建约束。浮点搜索只用于选择待核验的有理数。

## 同一耦合与不同传播时刻

* [force.py](force.py) 将 $S_p=E\|W\|^p$ 和各阶 $E\|W\|^{p-2j}\|W_\perp\|^{2j}$、$E\|W\|^{p-2j}\|W_\perp\|^{2j-2}\langle W,KW\rangle$ 更新到同一耦合上端。重算[单腿](../force_review/REVIEW.md)、[双腿和三腿](../pair_force/PROOF.md)的分组 Wick 估价。第一壳 $\sqrt{\mu U^4 |D_i|^2}$ 从 54.881 降至 26.150。对正反漂移再用 $\|D_i^-\|_{L^2(\mu U^j)}\le\|D_i\|_{L^2(\mu U^j)}+2\|v_i\|_{L^2(\mu U^j)}$，与前述对偶取小。
* [mark.py](mark.py) 对带六个 Y 的等时展开重新分配共同角度，逐个有理切点按[原切线证书](../mark_drift/PROOF.md)验证。只更新含横向位移的组，第一壳该部分由 .324959 降至 .070661。[early.py](early.py) 保留[无横向位移的中心和半径](../early_gauss/PROOF.md)，其余幂与梯度使用新矩。
* [条件方向估计](../pair_orbit/PROOF.md)先固定一部分空间轴，再对兼容的方向作 Cauchy，最后在真实路径上作 Hölder。它保留同一个群操作和真实时距。仅加这一项并重做 [45 面转移](../pair_balance/combined.json)，整组价格从 100.911 降至 88.754，单位 $10^{-6}$。[units.py](units.py)再用新带权矩，逐行单独与原四腿 Hölder 方案取小。
* [combine.py](combine.py)使用[早端公共导数](../balance/REPORT.md)的同一等式，所有控制按[有理参数](params.json)重新计算。静态系数、公共 M 和原早端 G 合计小于 $6.1\,10^{-15}$，相关本身没有被证明为零。主要剩余价格为早端分部 4.226、晚端 10.118、双漂移 20.335、梯度 .295，单位 $10^{-6}$。中心约 $-1.45\,10^{-10}$。新分配不包含其他次数的零模或下阶项。

总上端约为[乐观余量](../../GOAL03_SIGMA_REPORT.md)的 5.63 倍。这既非真实大小下界，也非验收阈值。抽样沿用[上游风险](../joint/REPORT.md)，含对照 .01540271827514。没有新观测。截断覆盖这里的传播核、空间和矩不等式。初态与时间步分别沿用三律账本。确认集未解封，Phase 03 未重开，Gate D 未通过。

仓库根目录运行 python -B -X utf8 goal03_dynamic/strong_score/verify.py --full。省略 --full 时复用已存的正向漂移与早端矩表。候选搜索用同目录的 search.py、mark.py --propose、combine.py --propose。
