# 得分四矩的源项诊断

原连续主动稳态的真实得分和速度已有[多项式增长与各阶矩存在性](../../research159/proof.md)。目标是得到足够小的四矩。以下诊断显示，直接把高阶源梯度换成全局正范会丢失频率衰减。没有得到小的真实余速四矩，也没有据此否定所有 Bochner 方法。

记 \(v=B-\nabla\log\mu,\ U=\delta_\gamma H,\ D=B+Q(X-.824e_0),\ C=D-U,\ T=v-U\)。令 \(F=C\cdot U\)。由[梯度得分方程](../score_pde/PROOF.md)
\[
 L^-T+(B'-U'-U'^\top)T=-\nabla F .
\]
用 \(|T|^2T\) 测试，导数矩阵输出在行，得
\[
 \mu\left[|T|^2\|\nabla T\|_F^2+2|(\nabla T)T|^2+
 |T|^2 T^\top(-B'+2U')T\right]
 =\mu |T|^2 T\cdot\nabla F.
\]
实部对称化已内含，因 T 是梯度。分部沿用 159 的大球截断。即使假定额外的单位强制性，若只保留左边 \(\mu|T|^4\)，并对右边直接 Hölder，会要求真实律下 \(\|\nabla F\|_4\) 的上包。单独对 B 的切向耗散也没有计入 \(2U'\)，不能直接充当此强制性。

比较高斯下可精确计算被这种处理舍去的频率结构。由 \(dC=0\)，
\[
 \gamma g F=\gamma\langle d(gC),H\rangle
 =-\gamma\nabla g\cdot\iota_C H ,
 \qquad F=-\delta_\gamma\xi,\quad \xi=\iota_C H .
\]
令 \(A=-L_0\)。在[第二次 Hodge 分解](../density_hodge_second/PROOF.md)的记号下，n 次总动量零的有序词 W，F 的系数为 \(-\Lambda p/n\)。按 Hermite 正交和每词的 OU 频率，[source.py](source.py) 对 \(E_j=\gamma F A^j F\) 精确求和，输出向上显示。[回执](checked.json) 给
\[
 E_0\le .090251993,\quad E_1\le13.766056,\quad
 E_{-1}\le.001561398,\quad E_{-2}\le.000118916 .
\]
其中 \(E_1=\gamma|\nabla F|^2\)；\(E_{-1}=\gamma|P|^2\) 并与直接的 P 词质量核对。数值均为比较律量，未将其当作真实四阶界。后者的显式梯度 P 已能在真实律下独立控制四阶矩。对其余部分，第二次 Hodge 正交给出带新中心的二矩球，保留真实 T 的未定高阶尾。这个替代估计不要求把得分与显式中心间的相关设为零。

从仓库根运行如下复算。

~~~powershell
python -B goal03_dynamic/density_score_four/source.py
~~~
