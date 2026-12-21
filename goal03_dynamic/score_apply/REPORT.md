# 用稳态概率流约束十阶历史

**真实逆向漂移与相机模的力共享同一稳态得分，这个联系将六个中心零模所在完整扇区的上端再压低 28.8%，时间箭头的方向仍未定。** 取[前次两次传播](../collapse/PROOF.md)的符号、时间核和原三维连续稳态。单位为 $E O_\Sigma/h^2$，$h=.004$。

## 逆向力的交叉项

记 $D_i=B_i+q_iX_i$，$D_i^-=D_i-2v_i$，$v=B-\nabla\log\mu$，$q_i=K_i+2.974$，$i$ 为非零观测模。取 $U=(X_0-.824)^2+\delta\|X_\perp\|^2,\ \delta=.115,\ \chi=U^j$。对复 Fourier 系数的恒等式由实正交正弦、余弦坐标合并。稳态分部给出
$$
 \mu\chi\Re\overline D_i v_i
 =\mu\chi\Re\overline D_i B_i+\mu\Re\partial_{-i}(\chi\overline D_i).
$$
由于主动项的对角导数含零波矢，$\partial_{-i}\overline D_i=1.974-\|X\|^2/2$，而 $\partial_{-i}\chi=2j\delta U^{j-1}X_i$。所以
$$
 \mu\chi |D_i^-|^2=4\mu\chi|v_i|^2-3\mu\chi|D_i|^2+
 4\mu\left[\chi(\|X\|^2/2-1.974)+(q_i\chi-2j\delta U^{j-1})\Re\overline X_iD_i\right].
$$
保留负二次项至对 D 完成平方。记 $V_{ij}=\mu\chi|v_i|^2,\ M_j=\mu\chi\|X\|^2,\ Z_{ij}=\mu\chi |X_i|^2$。略掉两个非正项后，$1\le j\le4$ 有
$$
 \mu\chi|D_i^-|^2\le 4V_{ij}+2M_j+
 \tfrac43(q_i^2 Z_{ij}+4j^2\delta^2 Z_{i,j-2}).
$$
$j=1$ 时由共轭配对 $Z_{i,-1}\le1/(2\delta)$。分部的去截断沿用[稳态流方程与曲率证书](../score_pde/PROOF.md)，多项式矩有限。没有把逆向漂移替换为正向漂移。

[static.py](static.py) 使用上述流方程的 $V_{ij}$。用[同耦合的新位移矩](../u_project/PROOF.md)和[角度分配](../collapse/PRICING.md)计 $Z_{ij}$ 与标记三腿。$M_j$ 用 $\|X\|^2\le(|X_0-.824|+.824)^2+\|X_\perp\|^2$，二项式展开后同法取位移和高斯矩。最终与直接加权估计逐项取小。例如 $K_i=9,j=4$，原上端 31645，经曲率证书为 16416，再经分部为 9011。新的[零模灵敏度](../grad_y_ext/PROOF.md)保留热核对角及去对角行的两次时间积分。

## 全额复算

[account.py](account.py) 固定 45 个重分配参数及有符号核，逐行对 12 个端点组合与 344 个插入重算，定价规则同[前次](../collapse/PRICING.md)。保留旧有效上端与新上端的最小值。[回执](account.json)如下，表项以 $10^{-6}$ 为单位分别向上舍入。

|贡献|先前|本次|
|---|---:|---:|
|静态|2.449|2.449|
|共同端点|71.696|59.956|
|双漂移|92.725|56.689|
|梯度|1.259|.610|
|总上端|168.129|119.703|

仍约为[乐观余量](../../GOAL03_SIGMA_REPORT.md)的 19.28 倍。该量级对照没有验收含义。其他扇区未闭合，完整均值与 KL 下端不能据此判正。抽样沿用上游辅助输入的条件和风险上端 .01540271827514，无新增样本。截断包括已付的核、梯度尾和静态矩，尚缺完整相机边缘。初态、步长两差分别沿用[已有区间](../channel/account.json)。未解封确认集，未重开，Gate D 未通过。

在仓库根运行 python -B -X utf8 goal03_dynamic/score_apply/verify.py --full。省去 --full 复核文件摘要和全部插入及端点。
