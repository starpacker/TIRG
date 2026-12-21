# 用真实生成元的低频约束控制历史

三维原主动稳态下，历史漂移四矩的平方误差主要集中在少数低频。七阶 A 正向质量中低于 144 的部分约占 87.1%。保留它与稳态方程的符号关系，将真实含噪五帧 KL 的条件上端降到 **A .000139811、B .000219609 nat**。两者区间仍重叠。

## 1　低频有符号源

[六阶合并](../density_hist_join/REPORT.md)对 \(F={\cal R}|A_\pm|^4\) 选定 \(\psi\)，令 \(U=F+L\psi\)。这里的 \(A_\pm\) 是历史漂移的多项式部分。真实反向余速另付。记 \(g\) 为四阶有符号密度中心，\(e=r-g\)。采用同一上界 \(m\ge\gamma gU\)，不重选 \(\psi\)。因 \(\mu L\psi=0,\gamma e=0\)，只需控制 \(\langle e,\Pi_{\ne0}U\rangle\)。

在正交归一的轨道坐标记 \(N=\{0<\nu<144\}\)，\(\nu\) 为 OU 频率，\(\delta=144-\nu\) 在 N 上为正。令 \(f=\Pi_N U,\ H_+\ge\|\Pi_{\nu>144}U\|^2\)。数值上没有频率恰等于 144 的物理行。[前六阶](source.py)使用原有理生成元逐行回代。[七阶程序](../density_hist_seven/PROOF.md)遍历 112,032,328 个定向词。其[低频独立逆算](../density_hist_eight/PROOF.md)同时覆盖七到十二阶的全部 4551 个低频代表，分别对比七阶的 28 个非空分箱。对七阶直接取正算高频之和。八阶以上用绝对值图的高频上端，按原非负核下端扣除已明确给出的低频部分。没有把整个高阶上端当成某个具体有符号系数。

## 2　平稳约束的联合配方

沿用[稳态中心证明](../density_hist_radius/REPORT.md)的 \(k=.357,\ d=144k-b>0,\ D',S,c,M\)，以及已有固定 \(v,l,t,s\)。该处将 \(\ell H\Pi_N,Q\) 配方后有
\[
 d\|e\|^2\le \langle e,S\rangle-k\langle e,D'e\rangle+C .
\]
C 为相应两个常数费用的和。记
\(D_0=\langle S,(D')^{-1}S\rangle+4kC,\quad
 A=\delta^{-1/2}B_N,\quad z=\delta^{-1/2}S_N\)。
B 的列为真实 \(\mu L\) 约束，\(c=B^*(D')^{-1}S+2kB^*g\)。
对任意 \(\tau>0\) 与低频 y，选择
\(W_N=-\sqrt{\delta}\,y/\tau\)，其余为零。对 \(S+\tau W\) 应用原逆修补，再用 \(d\|e\|^2\) 对剩余 \(U-W\) 一次配方，得到
\[
 \boxed{\quad
 \mu F\le m+
 \frac{D_0+2y^\top z-\|y\|^2+
      (c+A^\top y)^\top M^{-1}(c+A^\top y)}{4k\tau}
 +\frac{\|\tau f+\sqrt\delta\,y\|^2+\tau^2 H_+}{4d\tau}.
 \quad}
\]
低频直接项中二次项为负，修补向量中 \(A^\top y\) 为正。这两个符号同时来自 \(D'_N=-\delta\)。没有独立使用第二份密度半径。

[试探方案](cone.py)只在 6051 个有源坐标选 y。其余 1908 个分量置零，但修补保留全部 7959 条约束。令
\(J=A M^{-1}A^\top-I+(k/d)\delta\) 限制到有源行。由于 \(0\prec M\preceq A_{\rm full}^\top A_{\rm full}\)，且完整低频块是方阵，J 正定。固定 \(\tau\) 时最优方向满足
\[
 Jy=-z-AM^{-1}c-(k/d)\tau\sqrt\delta f .
\]
所以只需解两个右端。代入后目标为正反一次幂加常数。算法用浮点选择 \(\tau,y\)，以及 \(M^{-1}(c+A^\top y)\) 的试探 x。上界对任意试探成立。

## 3　独立复核

[频带表](rows.py)按 128 个分桶读取负行，使用 \(L^\dagger g=(L^\dagger1)g-2Hg-Lg\) 的标记分割重算七、八阶和六阶共享腿。逐箱比对原伴随直方图，再独立验证 7959 个 \(B^*(D')^{-1}\Pi_N R\) 坐标均落在原保护区间内。z 的每项向零取到 \(10^{-20}\)。[核验](verify.py)用 \(10^{-12}\) 的 y、\(\tau\) 和 \(10^{-18}\) 的 x 原样作为精确试探。每个 \(A_{ij}\) 在 \(2^{-40}\) 格的误差至多一格，逐列累计 \(\sum_i |y_i|2^{-40}\) 时只计非零输入。线性修补按
\[
 \left(\sqrt{x^\top Mx}+\sqrt{8192}\,\|c+A^\top y-Mx\|\right)^2
\]
外包。基线与交叉项的舍入向上。f 的白化根和 \(\sqrt\delta\) 逐项保留 \(10^{-30}\) 的误差，后者乘以 \(|y|/\tau\) 一同计入剩余。全部上包见[回执](checked.json)。[另一实现](recheck.py)使用 15 位整数分肢与 80 位十进制重算原点积、残差及有符号低频直接项。四个未加半宽的线性残差均小于 \(2.46\,10^{-11}\)，正式上包另含输入误差。

|通道|同一批系数直接 Cauchy 上端约值|联合四矩上端|条件矩阵参数上端|
|---|---:|---:|---:|
|A 正|1.01786|.799604|.894206|
|A 反|1.61169|1.399977|1.183207|
|B 正|.98767|.774870|.880267|
|B 反|1.55761|1.351582|1.162576|

[原协议合并](movie.json)沿用[联合历史创新](../density_history_shell/REPORT.md)与[非线性方向尾](../density_tail_transport/PROOF.md)，按 \(\mu|A_\pm|^4\) 的上根进入条件矩阵不等式。连续稳态下
\[
 I_A\in[1.11717655\,10^{-10},.000139811],\qquad
 I_B\in[4.37913422\,10^{-5},.000219609],\qquad
 \log I_A-2\log I_B\in[-6.067722,11.196930].
\]
宽上包 17.264651。20% 等先验错误要求独立重启至少 5950、3788 次。此处没有得到连续相关记录的匹配代价。抽样风险沿用前项，未新增轨迹，物理坐标完整，高阶尾和逆矩阵算术单付。原 MH 步长与初态差分账均保留，启动对比宽上包 22.185287435338 不变。确认集封存。原重开标准与 Gate D 仍未满足。

## 复算

先按七阶和低频逆算目录的独立方法重建输入。设 $band 为[频带 144](../density_high/REPORT.md)的输出目录，分别执行

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_hist_band/source.py
python -B -X utf8 goal03_dynamic/density_hist_band/rows.py $band
python -B -X utf8 goal03_dynamic/density_hist_band/verify.py $band
python -B -X utf8 goal03_dynamic/density_hist_band/recheck.py $band
python -B -X utf8 goal03_dynamic/density_hist_band/physical.py
~~~

默认回放不写回。可另用 cone.py $band --try 浮点探索，正式证书仅使用存下的试探。
