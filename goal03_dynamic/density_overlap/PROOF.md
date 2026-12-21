# 同刻层和传播末端使用同一个真实生成元

原稳态中，最早反向标记经过一次真实的向前传播展开后会再产生同刻项。它与原始相机静态项在同一时刻服从相同的稳态方程。这里把[已核算的 912 个目标](../density_four/JOINT.md)、[五次层扣旧的 10743 个目标](../density_fifth/PROOF.md)与[四类传播的 361 个末端输入](../density_peak/REPORT.md)合并。均以 \(10^6 E O_\Sigma/h^2\) 为单位。

[源项](source.py)先将末端输入依 [collapse.py](../density_five/collapse.py) 转为真实力乘 Wick 词的线性组合。只取曝光内系数。每个输出的带符号值 a 和绝对半径 e 共用上游分母，分别将 \(a-e,a+e\) 向两端取到 \(P=10^{31}\) 格。原同刻源乘 \(10^6\) 后在同一格外包。逐词带符号相加，共 647626 个输出含常数和精确零，最大宽度 14846314057743 格。单独保留的 12 个低阶与常数在旧账中，未再计入。

对上述源 S 形成
\[
 W=S+\sum_{i=1}^{9010} x_i L U_i,
 \qquad \mu W=\mu S .
\]
方向为原 4671 个与 4714 个新非零五次目标取并，重叠 375 个。每列使用完整的原有限球真实生成元，枚举所有次数，未将高阶输出视为截尾。每个非恒定 Wick 轨道的权
\(w_H=\prod_j m_j!/(|\mathcal O_H|\prod_{i\in H}q_i)\)，频率 \(\lambda_H=\sum_{i\in H}q_i\)。比较高斯能量为 H 的约定下，此处下标 H 仅表示词。

[提议](propose.py)以 \(w_H/\lambda_H\) 对非恒定项形成 Gram，常数列含原末端常数，另加 14 作为求解参数。诊断打印的中心只含校正列，完整中心由下述整数重算确定。提议过程对验证无约束力。[冻结的整数系数](trial.json)以 \(U=10^{25}\) 给出 \(u_i=Ux_i\)。

[核验](exact.py)以 \(v_{Hi}=\lfloor P[LU_i]_H\rfloor\)，源项下格记 \(s_H\)，对同一完整词先算
\[
 z_H=\lfloor Us_H/P\rfloor
  +\sum_i\left\lfloor u_i(v_{Hi}+1_{u_i<0})/P\right\rfloor .
\]
输入列为每个 H 合并过的精确力列，故每列至多一项。未出现的零不写。记源最宽格为 d，有
\[
 z_H\le U[W]_H\le z_H+\varepsilon,\qquad
 \varepsilon=9011+\left\lceil(\sum_i|u_i|+Ud)/P\right\rceil=14855327.
\]
格内乘、加均用整数。按完整词分桶，128 位文件列值在写入时检查范围。平方和根式沿用[原有向核验](../density_four/JOINT.md)。全部 8417833 个非常数输出贡献均已计入。

[回执](checked.json)给中心 \([-8.801471948758117,-8.801471948758116]\)，中心化二范 ≤5.030980，负一阶范 ≤.368246。用 144 证书的总梯度上端，费用为 4.584088 以内。第七阶在负一阶范平方中的未入列部分就有约 .08708。与上一版非同时费 1.917987 合账后，359 行下端 −.354532，72 行 2.157079。两项费用后续使用[带符号谱投影](../density_negative/REPORT.md)和[联合流极化](../density_current_check/PROOF.md)一起替换。

默认执行 python -B -X utf8 goal03_dynamic/density_overlap/exact.py 时在临时目录重建所有列，结束后释放。完整合并复算入口见[联合验证器](../density_negative/verify.py)。未增加样本或估计离散误差。
