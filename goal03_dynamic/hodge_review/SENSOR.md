# 五帧相机的反馈复核

[原程序](../hodge/sensor.py)的隐藏、可见费用和平方配方通过独立复核。连续主动稳态下，复算上端分别为 A 的 $.0149763586686602023231$ 和 B 的 $.0148547936623889720834$ nat，均在[原报告](../hodge/sensor.json)界内。仅限原三维盒，沿用[无散度代表审查](REVIEW.md)的共同耦合与上游误差条件。这里复核 KL 上端，不从上端差异推断两台相机 KL 的排序。

## 速度与隐变量

$v=B-\nabla\log\mu$ 是真实稳态速度，$\mu\langle v,U\rangle=V=\mu|v|^2\le1.260486$。沿 [159](../../research159/proof.md) 和[非零壳改进](../edge2/PROOF.md)，实反对称矩阵最大奇异值至少成对出现。保留速度梯度的反对称部分后，旋度系数为 $p/8$。对 $s=|v|$，实场 $(\Re,\Im)$ 按正交归一，不把共轭对当成两次独立读出。以 $j=455,505$ 及 $c=.165,.110$ 复算，$\mu s^4<4250,\ \mu s^6<31600000$，相应非零壳 $\sum_{i\ne0}(1+c k_i)\mu(|v_i|^2s^{p-2})$ 分别小于 $2010,11110000$。六阶的前一矩使用全径向 $4250$。两种费用没有混用。

按 [157](../../research157/proof.md)、[160](../../research160/proof.md) 从倒序的 X 出发，令末段 $T=.012$ 中的辅助路径 $Y=X+D$，其余 $D=0$。以 $O,H$ 表示可见、隐藏投影，$A=\|\nabla X\|^2$，$\mathcal U=\int X^4$。把漂移写成 $-(1+K)X+C_3(X)+gF(X)$。沿给定路径取
$$
 D'=-(1+K)D+H(\Delta C_3+g\,1_{A\le375}\Delta F)+2\alpha Hv(X),
 \quad \Delta F=F(X+D)-F(X),
$$
其中 $\alpha(x)=.1+.51x+.39x^3$，x 为段内归一时间。故 $OD=0$，五帧含噪读出不变。沿 160 的耗散，
$\|D\|_p\le2h\|Hv\|_p$，
$h=T\exp[(.008\cdot375/.9514-1)T]\int_0^x\alpha$。
KL 受半漂移控制平方的时间积分约束，初段贡献 $.004V$。

半控制的速度主项为 $-Ov-(1-\alpha)Hv$。低区线性修正只在可见槽上，二范至多 $Bh\sqrt{V_H}$，$V_H=\mu|Hv|^2,\ V_O=\mu|Ov|^2$。沿 [201](../../research201/proof.md) 和[实场几何](../../goal03r4/THEORY.md)，$\|uD\|^2\le\kappa\|D\|^2$ 对单位可见实场 u 成立，导数仍保持隐藏支撑。$B=\sqrt{\kappa}(\sqrt{5400}/2+.36\sqrt{375})$。在高 A 区要付全场激励，纯二次激励亦需全场，原程序二处均保留 $\sqrt{11}$。立方展开的可见二次项用 $\|uD\|_2\|XD\|_2$，其中 $\|XD\|_2\le\mathcal U^{1/4}123^{1/4}\|D\|_2$。可见三次项用 $\|uD\|_2\|D^2\|_2$。高 $\mathcal U$ 的二阶和 $3/2$ 阶尾来自 157 的指数带权估计，分别在阈值多乘 $5400,\sqrt{5400}$，相应指数比值在阈值以上递减。故剩余二范至多代码的 $z=Eh+2Wh^2+4Jh^3$。

## 平方与逐壳投影

唯一线性交叉项至多 $2Bh\sqrt{V_HV_O}\le Bh(\sqrt r V_H+V_O/\sqrt r)$，$r=.184$。令
$$
 m=(1-\alpha)^2+(Bh)^2+Bh\sqrt r,\quad
 l=1+Bh/\sqrt r,\quad X_*=mV_H+lV_O .
$$
则对任意 $t>0$，
$(\sqrt{X_*}+z)^2\le(1+z/t)X_*+z(t+z)$。
这里程序的 $1.26$ 只用于选择 t，**没有要求 $V\le1.26$**。按 1024 格逐格取 h 右端、$\alpha$ 左端是一致上包，因为 $0\le\alpha\le1$，每格取一个正 t 即可。积分给 $p V_H+q V_O+c$。

由稳态轴群不变性，壳内可见比例 $f_i$ 对 $k_i=9,18,45$ 分别是 $1/3,1/6,1/12$，其余取零。所以 $pV_H+qV_O=\sum_i a_i\mu|v_i|^2$，$a_i=p+(q-p)f_i$。选 $\lambda=2.36p>\max_i a_i$，用总和恒等式后再逐项完成平方，
$$
 \sum_i a_i\mu |v_i|^2
 =\sum_i\mu[\lambda\Re(\bar v_iU_i)-(\lambda-a_i)|v_i|^2]
 \le\sum_i \frac{\lambda^2}{4(\lambda-a_i)}\mu |U_i|^2 .
$$
无需假设每个壳上都满足速度投影恒等式。独立程序在两个 Wick 二次式作乘法之前引入相应输出权，按 [REVIEW.md](REVIEW.md) 重算高斯均值、完整一阶混合项及全部高阶费用。

运行 [sensor_review.py](sensor_review.py) 可得到 [sensor_checked.json](sensor_checked.json)。核算正指数使用正项和加几何尾，负指数使用对应正和的倒数，根号由整数幂比较。独立选择每格的有理 t，先验证所得 p、q、c 不大于原报告，再使用原三项的向上舍入值做静态迁移。常数 $\kappa_A\le4.152,\ \kappa_B\le3.898$ 沿用 03R.4 的几何证书。本次未读取轨迹或重做抽样。

~~~text
python -B -X utf8 goal03_dynamic/hodge_review/sensor_review.py
~~~
