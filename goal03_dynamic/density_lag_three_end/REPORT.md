# 三条早读数的切点与轨道占数

原三维稳态的单个末读数组中，抑制投入原相机方向的重复腿，比将整个传播切点再移动一次更有效。以下仍为浮点筛查，没有判定真实符号。

## 1　时间切点

沿用 [高阶余项](../density_lag_three_high/REPORT.md)，各标签的早槽集合 \(E\) 有三条，反向标记和剩余读数与第四次力的相对时刻相同才作有符号合并。\(h=.004\)。第四次力高支由六、七阶到至少四阶，以及最多五阶到至少六阶组成。用 [逐词六阶和 ddc 七阶](../density_lag_three_pair/REPORT.md) 的带动量平方权替换此前对第三次力的未对称估价。其余七阶继续使用原角向价。[end3.py](end3.py) 得到高支 16.42986 微。将切点移动至反向标记得到同刻 1.86928，之后仍需第五次力的两段真实余项 11.46103 和 6.32696。[共同球总价](endpoint.json) 19.56907。

[stop.py](stop.py) 改为只移动到最近一次未乘入的读数。对齐标记形状后，用 \(d\ge0\) 表示从该读数到第四次力的时长，\(F(d)\) 已包含原时间权。对任意对角算子 C，
\[
 \int_0^T P_dF(d)\,dd=V(0)+h\int_0^T P_u(D+C)V(u)\,du,\qquad
 V(u)=\int_u^T e^{-h(H+C)(d-u)}F(d)\,dd .
\]
乘入该次读数及其之前的真实历史保持不变。取 \(C_n=.85 n(n-1)-n b_1\)，其中 \(b_1\) 是相对漂移的一阶系数。白化有序两槽中 \(D_{22}\) 的动量 p 块为 \(-uv^\ast\)，
\(u_{ij}=1/\sqrt{q_iq_j},\ v_{ij}=(q_i+q_j)u_{ij}/4,\ i+j=p\)。
每一块加入 \(.85 I\) 再按最大奇异值付费，正好给出总补偿 \(.85 n(n-1)\)。非平凡两个奇异值平方之和为 \(2\kappa^2-2\kappa v^\ast u+\|u\|^2\|v\|^2\)，积为 \(\kappa^2(\kappa-v^\ast u)^2\)，其中 \(\kappa=.85\)。其余方向按 \(\kappa\)。按时序形状选择直付或该办法，得到 [15.57478](stop.json)，改善有限。

## 2　对称乘子下的占数

对一个 Wick 词 J 与长度至多二的有序读取索引 S，令 \(w_S(J)=\prod_g(n_g(J))_{n_g(S)}\) 为相应下降阶乘积。\(w_\varnothing=1\)。若 \(J=R+Q\)，则
\[
 w_S(J)=\sum_{A\subset S} w_A(R)w_{S-A}(Q).
\]
S 的相同波矢仍按位置区分。对输入场 V，记
\(M_S(V)^2=\sum_J w_S(J)|V^{\rm norm}_J|^2\)，系数为方向基下的白化归一系数。固定末腿 k 的稳定子对 V 不变，故 \(w_S\) 亦可改成在这一群上的平均。相同权按腿的排列不变，故张量对称化为压缩。

第三次力高阶纯产生时 J 为旧词 I 减去槽 j 加上 r 条新腿 Q。按 [角向公式](../density_lag_three_high/REPORT.md) 的未对称化平方价，插入 \(w_S\) 并对群平均。[counted.py](counted.py) 先将 j 转到其稳定子轨道代表，再同时转动旧词。将读数位置分配到旧腿或 Q，预积 Q 的分动能质量、一阶占数和二阶下降阶乘。两组各取一条读数时，要按同一群元求和，避免把两个平均相乘。无占数时重现原来三个支路的时间 Gram，最大相对矩阵差 \(8.0\times10^{-16}\)。

对于第四次力消去 a 条、产生 b 条，输入 n、输出 \(m=n-a+b\)，白化有序核的动量块平方 HS 范为 \(\theta_\varnothing(p)\)。将产生腿 Q 的平方系数加权 \(w_B(Q)\) 得 \(\theta_B(p)\)。[occ.py](occ.py) 对每个输入词 J 和旧槽子集 \(P\subset J\) 先按剩余词固定传递动量。输出权按上式分配后，单个 \(A\subset S\) 的平方贡献不超过
\[
 a!(m)_b\sum_J |V^{\rm norm}_J|^2
 \sum_{\substack{P\subset J\\|P|=a}} w_A(J-P)\theta_{S-A}(\sum P).
\]
\(A\ne\varnothing\) 时，将 \(\theta\) 提到最大值并计数不碰到指定读数的旧槽选择，得到
\[
 a!(m)_b\binom{n-|A|}a \sup_p\theta_{S-A}(p)\,M_A(V)^2 .
\]
若 \(A=\varnothing\)，先对 \(\theta_S\) 做稳定子平均，可在最大值给出的价格与
\(\sup_p(\overline\theta_S/\theta_\varnothing)\) 乘原角向平方价之间择优。分母为零的块无贡献。不同来源到同一 m 用三角，跨 m 正交。

最后一个 \(X_g\) 乘子有产生 g 或消灭 \(-g\) 两种选择。固定选择后终词唯一确定原词，其平方因子分别为 \((n_g+1)/q_g\)、\(n_{-g}/q_g\)。两个同向产生因子为 \(((n_g)_2+4n_g+2)/q_g^2\)，两个消灭因子为 \((n_{-g})_2/q_g^2\)。其余情形写成不同占数的积。于是 \(M_S,\ |S|\le2\) 足够。每一分支可再用原有群平均最大占数上包，两法择小后按终阶合并。将此范用于 [二范移动权](../density_mark_delta/REPORT.md)，[高阶价格](occ.json) 为 11.96542 微。加回 [已显式处理的低阶回流](../density_lag_three_high/response.json) 后，[完整三早槽价格](joint.json) 为 12.75745 微，三项分别为 7.28663、4.04085、1.42997。

## 3　复算

[audit.py](audit.py) 用原有序 Q 分裂与完整旧词、新腿的直接占数核验全部三类升阶，最大相对差 \(1.15\times10^{-15}\)。将真实半群改为恒等映射、补项改为 \(H+C\) 检查直接时序质量与右侧的相对误差，10 点格最大约 \(7.67\times10^{-11}\)，每格平分再积分后小于 \(1.26\times10^{-15}\)。这项对照只检验移切点代数，不当作积分误差包络。

在仓库根目录执行。--algebra 读取已存源占数重算高阶价。--full 在独立目录从单末腿卷积起重建本目录各表，上游 [逐词表](../density_lag_three_pair/REPORT.md) 与 [角向表](../density_lag_three_high/REPORT.md) 使用其各自复算入口。未新增抽样、轨迹或访问确认集。插值、求积、舍入尚无区间证书，初态和时间步差未更新。

~~~powershell
python -B -X utf8 goal03_dynamic/density_lag_three_end/verify.py
python -B -X utf8 goal03_dynamic/density_lag_three_end/verify.py --algebra
python -B -X utf8 goal03_dynamic/density_lag_three_end/verify.py --full
~~~
