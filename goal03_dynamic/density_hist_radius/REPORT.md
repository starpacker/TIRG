# 原驱动历史矩与四阶稳态中心的距离

原三维固定盒中，A 的可见历史在比较过程的首项呈现同刻看不见的四腿反序响应。真实驱动下，仍然只能对这个响应的余项给出远宽于首项的费用。实际五帧的连续稳态 KL 条件上界降至 A 为 **.0001982100**、B 为 **.0002756449** nat。两台相机区间重叠，重开条件未满足。

## 1　把真实动力学留在误差内

[已知方向与未知方向的滤波差](../density_filter_pair/PROOF.md)给出真实过程的精确恒等式。写 \(H_s\) 为可见连续路径，\(K_\pm\) 为给定方向和 \(H_s\) 后、初端反向漂移与末端正向漂移的条件互协方差，K 为不知道方向时的对应互协方差，\(p_\pm\) 为方向后验。则
\[
 4{\rm JS}/T=\mu|\pi Ov|^2+\frac1{2T}\int_0^T(T-s)
 E\{\textstyle\sum p_\pm\|K_\pm\|_{\rm HS}^2-\|K\|_{\rm HS}^2\}\,ds .
\]
同一可见记录在两个条件下均能预测的部分应抵消。对 \(-QY+\lambda D\) 在比较 OU 端的右展开，A 的连续可见率首项为 \(1.199575\,10^{-6}\lambda^4\)，B 为 \(.0049177673\lambda^2\)。A 的历史首项中只剩已知方向费用的约 .317%，且有 \(a+c+2d=0\) 的非共轭词。此处 \(\lambda\) 同时乘整个非 OU 漂移，物理驱动固定于原 D 内。没有从小参数比例给 \(\lambda=1\) 扣费。本节之后全部结算用真实生成元和正的历史上包。

### 真实稳态距离

记 \(r=d\mu/d\gamma,\ g\) 为[四阶试探](../density_adjoint4/PROOF.md)，\(e=r-g,\ R=L^\dagger_\gamma g,\ H\) 为正 OU 算子，\(2V=\delta_\gamma D\)。直接以 e 测试真实方程给
\[
 \langle e,(H-V)e\rangle=\langle e,R\rangle,\quad
 Q=b+\eta H-V\succeq0,\quad b=43.27802432937124,\quad\eta=.632310375 .
\]
沿用[原 7959 个约束](../density_mark_center/PROOF.md) \(B^*r=0\)。选择 \(k=.357,\ d=144k-b,\ \ell=1-\eta-k>0,\ \alpha=\ell/k\)。非恒定 Hermite 行用
\(D'_\nu=\nu-144+\alpha\nu 1_{\nu>144}\)，常数行 2.88，\(N=\{0<\nu<144\}\)。
由 \(\gamma e=0\) 有精确分摊
\[
 d\|e\|^2+k\langle e,D'e\rangle+
 \ell\langle e,H\Pi_N e\rangle +\langle e,Qe\rangle
 =\langle e,R\rangle .
\]
对低频和 Q 项分别以 \(l\Pi_N R\) 配方和 \(f=tg+s\) 极化。利用 \(B^*e=-B^*g\) 及 \(D'\) 在约束核上非负，得
\[
\begin{split}
 S&=R+v\,1+l\Pi_N R+t\{R+[2(1-\eta)H-2b](g-1)\}+sL^\dagger1,\\
 c&=B^*(D')^{-1}S+2k B^*g,\\
 4kd\|e\|^2&\le\langle S,(D')^{-1}S\rangle+c^*M^{-1}c+
 (l^2/\alpha)\sum_{I\in N}R_I^2/\nu_I+
 4k[\langle f,Qf\rangle-t\langle g,R\rangle].
\end{split}
\]
这里 \(M\preceq-B^*(D')^{-1}B\) 为原下阵。推导与[高阶梯度式](../density_extra_freq/REPORT.md)的唯一预算差异是正频率的 \(\ell H\) 在全部阶上进入 \(D'\)，腾出的质量系数 d 作用于全部非恒定行。上式直接控制到 g 的距离，不能把到 1 的方差与 \(\gamma(g-1)^2\) 简单相减。

[整数回代](mass.py)复用原四阶 R 的六至八阶直方图，在新分母下重新合并 31,855,744 个矩阵条目。对小源重新计算低频有符号列。 \(10^{12}(v,l,t,s)=(-579665285944,-9327447380,-119126632879,102269187843)\)。[回执](357.json)给直接项合计 \(-11.152281998724342667\)，修补上端 \(12.538333938976235343\)，故
\[
 \boxed{\|r-g\|_{2,\gamma}\le .345526233362120686 .}
\]
所有根号、逆修补残差和负分母符号沿用上述两项原证书的约定。候选线性解本身不作证明。

## 2　给真实历史定价

取 \(F={\cal R}|A_\pm|^4\) 及[逐词有符号卷积](../density_hist_control/PROOF.md)，\({\cal R}\) 为立方群平均，\(A_\pm\) 为前述历史创新中的两个可见漂移多项式。对任一至多三次的试探 \(\psi\)，
\[
 \mu F \le \langle g,F+L\psi\rangle_\gamma+
 .345526233362120686\,\|\Pi_{\ne0}(F+L\psi)\|_\gamma .
\]
实算选择低阶最小二乘解，只有 \(10^{-15}\) 的有理试探进入验证。非恒定一至五阶逐词付有符号核及半宽，六至十二阶沿用原四顶点分阶质量。若 \(x_I\) 为白化轨道平均的系数，\(G_I\) 为原定向除幂约定，则中心贡献恰为 \(x_I G_I/\sqrt{\prod q_i}\)。乘积区间按符号加半径。[异路检查](check.py)先只取原 F 的中心，再独立用 \(\langle R,\psi\rangle\) 的三阶以内二范误差检查四个中心。

|多项式|中心约值|余量约值|真实四矩上端|条件矩阵参数上端|
|---|---:|---:|---:|---:|
|A 正|.233622|1.097837|1.331460|1.153889|
|A 反|.515818|1.543261|2.059081|1.434950|
|B 正|.224157|1.072504|1.296663|1.138711|
|B 反|.498530|1.494093|1.992625|1.411604|

[逐项回执](price357.json)的 matrix_rms 用条件 Jensen，包含截帽尾，与[联合历史预算](../density_history_shell/REPORT.md)的 M,N 接口一致。真实反向漂移的余速另计。原三壳多项式和 Z 的联合支出在两相机均选择 \(\alpha_{\rm history}=1\)，最坏格 \(k_1=12\)。[五帧结果](joint357.json)给
\[
 \begin{split}
 1.11717655\,10^{-10}&\le I_A\le .0001982100,\\
 4.37913422\,10^{-5}&\le I_B\le .0002756449,\\
 -6.522252&\le \log I_A-2\log I_B\le11.545966,\qquad W_R\le18.068218 .
 \end{split}
\]
达到 20% 等先验误差的独立重启必要数分别至少 4197、3018，相关连续记录另计。未增加抽样或读取确认数据。积分、尾项及算术条件继承上游，原步长 .001 MH 启动对比宽上包仍为 22.185287435338。初态和时间步仅继承差分区间，不能合并不同律的有利端点。没有三维指数结论。

## 3　复算

从仓库根使用不同 Python 进程。[五阶卷积](../density_hist_control/PROOF.md)和[双时协方差](../density_filter_pair/PROOF.md)各自包括独立检查命令。下面前三行使用已存回执。最后一行需要由[频带程序](../density_high/REPORT.md)生成的目录。去掉 --full 只重核稠密矩阵作用。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_hist_radius/check.py
python -B -X utf8 goal03_dynamic/density_hist_radius/center.py 357
python -B -X utf8 goal03_dynamic/density_hist_radius/joint.py 357
python -B -X utf8 goal03_dynamic/density_hist_radius/mass.py $band 357 --full
~~~
