# 132 个静态投影的联合估价

**原三维连续稳态的 132 个同刻投影合计后，359 行的既有正余量仍有 $1.07152397\times10^{-6}$，72 行仍有 $3.58313518\times10^{-6}$。** 余下静态与动态项仍可改变总符号。

这里对同一连续稳态 $\mu$ 合并两组 $T_h$ 的系数。第一组是 [旧 80 项](../density_select/PROOF.md) 的七个命名项及 73 个高零模项。第二组是 [所有三次词](../density_static/PROOF.md) 中剔除纯零模与已计 $T_0$ 后的 52 个轨道，其中 40 个非零，12 个精确零。两组没有共同目标轨道。辅助列的支撑则大幅重叠，因此本页重新计价整个 132 项之和，不再加上先前 80 项的单独费用。

**两种计数恰好同为 132。** 本证书输入 $80+52=132$ 个轨道，含 12 个零项，实际非零为 120 个。总账中另有前期已单独计入的 12 个非常数项，即 $Y$、十个 pair 与 $T_0$。故截至本次总计已覆盖 $12+80+40=132$ 个非零的非常数投影，另有高斯常数一项。原 12 项及常数已在下表的既有下端内。

## 1　有符号合并

令 $U_H$ 为按立方对称平均的 Wick 词，$\lambda_H=\sum_{i\in H}q_i$，$w_H=\prod_i m_i(H)!/(|[H]|\prod_{i\in H}q_i)$，$q_i=2.974+9|i|^2$。仍用 $10^{-6}$ 单位，记
$$
 P=10^6\sum_{H\in\mathcal I} c_H U_H,\qquad
 R=P+\sum_{H\in\mathcal C} x_H L U_H=\sum_H z_H U_H .
$$
物理生成元为 $L=\Delta+B\cdot\nabla$。稳态多项式分部给 $\mu P=\mu R$。在比较高斯 $\gamma$ 下 Wick 轨道正交，常数行是 $z_\emptyset$。以 $r=d\mu/d\gamma$ 得
$$
 |\mu P-z_\emptyset|\le\min\left(
  \sqrt{\mathcal E}\sqrt{\sum_{H\ne\emptyset}\frac{z_H^2w_H}{\lambda_H}},
  \sigma\sqrt{\sum_{H\ne\emptyset}z_H^2 w_H}\right),\qquad
 \mathcal E=\gamma|\nabla r|^2,\quad \sigma^2=\gamma(r-1)^2 .
$$
第一项由 $H_0=-\Delta+QY\cdot\nabla$ 的逆配对与高斯分部，第二项由二范 Cauchy。仅使用 [density_resolve 的有理上端](../density_resolve/split.json)，$\mathcal E\le542.245455981484402$ 且 $\sigma\le2.024113016513699$。上游给出的物理密度可积性与谱假设均沿用。

## 2　提议和完整验证

[setup_cols.py](setup_cols.py) 保留原 782 个控制方向，加入 40 个非零三次轨道，其中五个已有，共 817 个方向。为选择额外方向，先对新增目标做一次对角消元试探 $x_H=10^6c_H^-/\lambda_H$，按新产生的 $z_H^2w_H/\lambda_H$ 从未选轨道中取最大的 270 项，见 [added.json](added.json)。[fit_joint.py](fit_joint.py) 对全部 1087 列及全目标按 [原提议公式](../density_select/PROOF.md) 重配，依据 72 行已知余量选取试探系数。系数见 [trial.json](trial.json)。两个账本共用同一个真实积分区间。

[verify.py](verify.py) 以 [分桶整数核验](../density_select/extend.py) 从头重建所有列，不依赖浮点提议的精度，也不要求这组系数最优。实际控制取所存整数除以 $10^{25}$。每列内按全动量、全部收缩次数及每条求导腿精确求和，后按规范轨道合并，最后向下舍入一次。输入左端乘 $10^{31}$ 为整数，宽度乘该因子至多为 20。故常数行误差至多为 $1087\cdot10^{-25}$，其余每行采用 $(1087+20)\cdot10^{-25}$ 的双侧保护。所有实际生成的非常数项都计入两种范数，每项平方费用向上舍到 $10^{-46}$ 后累加，平方根向上舍到 $10^{-23}$。输出高于目标次数的轨道也全部保留。

## 3　实际账本

[完整回执](checked.json) 含 2,485,403 个非常数轨道，最高十三次。依次得到
$$
 -2.03731534809187057759126\le z_\emptyset\le-2.03731534809187057759114,\quad
 N\le.14899032618061200341094,\qquad M\le2.11850860935593626583276,
$$
其中 N 和 M 是第 1 节两项内的负一阶范数与中心化二范数。由此 $\sqrt{\mathcal E}N\le3.469413241$，$\sigma M\le4.288100852$。用未截短端点代入得
$$
 -5.50672858879662200924593\le\mu P\le1.43209789261288085406353.
$$

|[原账本](../signed_caps/checked.json)|既有下端|保持正值的充分条件|扣除本组后的下端|
|---|---:|---:|---:|
|ordinary，359|6.5782525600|$\mathcal E<928.91259597$|1.0715239712|
|additional，72|9.0898637708|$\mathcal E<2240.66025932$|3.5831351820|

这里保留 [谱能量复算](../density_resolve/PROOF.md) 及原账本各自的假设和风险。两行不可相加。此次未新增样本、轨迹、物理启动律或步长替代，未删去任何控制产生的高阶方向。控制输出中的高阶方向与未加入 P 的原始静态项需要区分。后者及其他未计传播项仍需处理。当前两行不证明完整相机均值、KL 或 Gate D。

根目录运行以下命令复算 [checked.json](checked.json)。无需重选参数。选点过程可另运行 setup_cols.py 270 及 fit_joint.py。

~~~powershell
python -B -X utf8 goal03_dynamic/density_three/verify.py
~~~
