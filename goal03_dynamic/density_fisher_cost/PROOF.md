# 稳态下两侧的历史预测增量相等

**同一稳态段倒放后，观察完整连续可见记录的历史增量在两个方向严格相等。** 因而反向未知余速可以只放在被预测的一端。下面结果用于真实连续主动稳态的辅助上界。五帧取样和读出噪声只在最后的数据处理处加入。

设 \(H_s=Y_{[0,s]}\)，\(Y=OX\)，在两种方向的可见漂移中扣掉 \(-QY\) 后记作 \(F_\pm\)。令 \(\mathcal E_\pm\) 是在该方向历史下对末态 \(F_\pm\) 的预测相较于仅知末帧的二范平方增量。按[初值创新等距](../density_hist_cov/PROOF.md)和倒放，
\[
 2\mathcal E_-(t)=\int_0^t E_+\|\operatorname{Cov}_+(F_-(X_0),F_+(X_s)\mid H_s)\|_{\rm HS}^2ds .
\]
对每个 s，把整个条件实验作时间反演，端点连同方向一起换位。记录倒放是双射。条件互协方差变为另一实验相应矩阵的转置。因此上式也是 \(2\mathcal E_+(t)\)。条件协方差按真实漂移形成。如果先换成两个不同的近似模型，等式就没有这样的保证。同时有[隐藏初始 Fisher 恒等式与独立 OU 校准](../density_fisher_id/PROOF.md)。

在[原创新预算](../density_history_shell/REPORT.md)中两项现在都可用负向的价格。由条件二范收缩，未知余速作为目标只需二矩，无需把正向运动项截帽。令 \(z=\|\pi OZ\|_2\)，沿用该文余速球与分量范数。保留 \(A_+,A_-\) 的条件协方差扣减，在[可见项与正交补](../density_hist_static/PROOF.md)中分子去掉两处截帽损失。取 \(a\in[0,1]\)，写
\[
 x=\sqrt{TM/2}\,(\sqrt N+2p+aV),\qquad
 d=\sqrt{Z_m^2-z^2}+(1-a)L .
\]
这里 M,N 分别为正反条件漂移多项式协方差的 HS 均方根上端，正序和逆序的可见项可分别删去。代入等距及矩阵 Cauchy，得
\[
 T^{-1}\int_0^T\mathcal E_-(t)\,dt
 \le\int_0^1(x\sqrt u+d)^2du=x^2/2+4xd/3+d^2.
\]
[有理回代](balanced.py)沿用同刻的静态流价。每个 a 在 1024 格 \(z^2/Z_m^2\) 上取最坏格。再择最便宜的 a 并加入非线性后验尾。[结果](balanced.json)在 A、B 的 KL 上端分别为 .000099917688、.000180132682 nat，宽度费用上端 13.026803。只使用原分频率四矩。[进一步的分量估价](../density_fisher_p/PROOF.md)将历史项中的 p 和 V 换成去可见项、保留定向动量后的上端，静态流沿用原价。

原 .001 MH 启动仍单独定价。其离散门和制备历史没有连续稳态的互换对称性。对于原门下 A 的[偶号展开](../density_mh_even/PROOF.md)和 B 的[对数均值投影](../density_mh_observed/PROOF.md)及[八个固定翻号像](../density_mh_orbit/PROOF.md)，最终都需要定价相同电影的剩余条件投影。相关充分条件尚未核实，没有更新离散 KL 端点或新增风险。

仓库根目录运行以下两行。后者以高精度重算静态扣减、积分和各格价格，并检查启动、步长、联合对数区间。没有新增物理轨迹、确认集访问或三维指数结论。

~~~powershell
python -B -X utf8 goal03_dynamic/density_fisher_cost/balanced.py
python -B -X utf8 goal03_dynamic/density_fisher_p/audit.py
~~~
