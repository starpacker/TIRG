# 三条早读数的第四次力高阶支路

单独传播最后一条读数时，三维真实生成元的高阶反馈增强了二、三阶标记核的高斯二范。保留不同时间词之间的符号，并按实际可传递动量限制高阶费用，仍不能判定原稳态读出的符号。

## 1　范围与分解

沿用 [单末腿定义](../density_lag_three_early/REPORT.md)，早腿 \(E=A\) 为 ddc 或 dac，末读数分别为 a 或 d。\(h=.004\)，每一项以 \(10^6/h^2\) 乘原始读数，本文称为微单位。\(P_z=\exp(zhL)\) 为真实半群，\(S_z=\exp(-zhH)\) 为比较 OU 半群，\(L=-H+D\)。以帧数为时长，令
\[
 U_0(z)=S_z X_k,\qquad U_j(z)=h\int_0^z S_s D U_{j-1}(z-s)\,ds.
\]
\(U_2,U_3\) 分别至多五、七次。按 Wick 次数记 \(\Pi=\Pi_{1:5}\)，\(Q=1-\Pi\)。总动量始终是末腿 k，因而没有常数。第四次力的完整输入分为
\[
 D U_3=
 \underbrace{\Pi D\Pi U_3+\Pi_{2:3}D Q U_3}_{F_{\rm explicit}}
 +\underbrace{\Pi_{4:9}D Q U_3+ Q D\Pi U_3}_{F_{\rm tail}} .
\]
一次 D 消去的净腿数不超过四。两部分都在同一反向标记、剩余未读数及相对时间内先加曝光词，再作估价。所有反向标记都针对原稳态律，未假定真实传播就是 OU。

[shift.py](shift.py) 检查一种消去高输入的分部。在最后一段允许的持续时间 z 内对 \(P_s Q U_3(z-s)\) 求导，得到
\[
 h\int_0^z P_s (D U_3-\Pi D\Pi U_3)(z-s)\,ds
 = h\int_0^zP_s QD(U_2+\Pi U_3)(z-s)\,ds - Q U_3(z).
\]
若拆开右侧，仅积分项对 ddc、dac 的浮点范数费用已分别为 61.61、56.97。该诊断不含边界抵消，未参与总价。

## 2　显式回流的符号

用无序词 \(I\)，\(m_I=\prod_j n_j(I)!\)，固定末腿的立方群稳定子所给轨道长度为 \(o_I\)。在轨道平均基中系数为 \(u_I\) 时，给每个方向的系数乘重数阶乘后为 \(\widehat u_I=m_Iu_I/o_I\)。[pull.c](pull.c) 和 [pull.py](pull.py) 在此坐标内从输出词 T 反推中间词 \(J=T+P\)。未截断的高输入只可能有三类回流
\[
 (|J|,|T|)=(6,2),(6,3),(7,3).
\]
第四次 D 必须完全消灭一个总动量为零、大小 \(a=|P|\) 的子词 P。设 \(g_2(i,j)=-.412-.18\,i\cdot j,\ g_3=-1/6,\ q_i=2.974+9|i|^2\)。在带阶乘的坐标内，第四次 D 对这个子词的系数为
\[
 b(P)=\frac1{m_P}\sum_{j\in P}(a-1)!\, g_{a-1}(-(P-j))
 \prod_{\ell\in P-j}q_\ell^{-1}.
\]
这里 j 按槽求和。选一槽求导，再把力的其余腿逐一与旧槽配对。原词与目标词的阶乘比抵消选取旧槽的因子，剩下 \(1/m_P\)。第三次 D 从至多五次到 J 只能纯产生。固定 J 后枚举带标签的子集 \(B\subset J\)，其中 \(r=|B|=2,3\) 且 \(I=J-B+\{\sum B\}\) 至多五腿，合成动量在原球内。每项为
\[
 r!g_r(B)\widehat u_{2,I}.
\]
对等动量重复出现的腿也枚举，因而该式包含相同腿的导数重数。对每个 J 插入 \(h e^{-h(\sum_J q_j)s}\) 并在 \(0\le s\le z\) 积分，才得到对应的第三次力传播。代码按 \(\sum_J |j|^2\) 分箱，未生成整张六、七次表。将 \(b(P)\) 与第三次力相乘，转回轨道基后与已有低输入合并。

[signed.json](signed.json) 以各形状积分平方和的平方根作同尺度对照。ddc 的二、三阶分别从 2.50413、4.23349 到 2.90052、5.19659，dac 从 1.90475、3.44842 到 2.21211、4.23925。该范没有为真实标记付费。[audit.py](audit.py) 在固定有限字母表上直接对有序力及 Wick 配对做两次作用，分频率核对六种回流，最大绝对差 \(9.95\times10^{-14}\)。

[price.py](price.py) 将 \(F_{\rm explicit}\) 交回已有同时项和两段真实第五次力公式。再次传播 OU 项、第五次力在次晚帧以后的余项、在次晚帧以前的余项，分别单独计 .076658、.475106、.250201。合并同一 [三壳标记约束](../density_mark_center/camera_checked.json) 后 [合价](response.json) .796458。

## 3　高阶的动量传递

[norms.py](norms.py) 以第三次 D 纯升阶时末词中每条腿的真实动量与 OU 频率分箱。\(K=81\) 的轴向与 \((2,2,1)\) 两轨道分开，共十个轨道。以一个时间系数向量 W 作用于全部曝光列，\(\|V(W)\|_\gamma^2\le W^*GW\) 表示一条张量支路的时间 Gram 上包。所有传播切点在同一形状内先合并 W。高阶 \(F_{\rm tail}\) 若用第四次 D 的最大动量块，得到 40.184 微。

[angular.py](angular.py) 给更细上包。对第四次 D 的消去 a、产生 b 槽通道 \(n\to m=n-a+b\)，用归一化产生消灭算子，无序多项式顶点为 \(M(P,R)\)。定义
\[
 \theta_{ab}(p)=\sum_{\sum P=\sum R=p}
 \frac{|M(P,R)|^2}{\operatorname{perm}(P)\operatorname{perm}(R)}.
\]
这里 perm 为不同排列数。在有序对称张量中先选 a 槽消灭，固定剩余张量后，每个 p 独立，以对应矩阵的 HS 范作上界，最终对称投影不增范。将 \((n)_a\) 与均匀选择 a 槽的分母约去，输入词 J 的平方权重可取
\[
 \alpha_{ab}(J)=(m)_b\,a!\sum_{P\subset J,\ |P|=a}\theta_{ab}(\sum P).
\]
指标按槽。用 \(\max_p\theta_{ab}(p)\) 即回到旧价。此权重在 J 的所有排列下不变，故可在第三次 D 输出对称化之前支付。

具体地，第二次力后的词 I 在槽 j 处产生 r 条腿 B，\(J=(I-j)+B\)，满足 \(\sum B=j\)。未对称化的第三次力平方范贡献为
\[
 {n\choose r} \frac{\nu(I)}{o_I}
 |\langle u_{2,I},W\rangle|^2\,
 q_j\!\!\!\sum_{B\ {\rm ordered},\,\sum B=j}
 \frac{r!|g_r(B)|^2}{\prod_{\ell\in B}q_\ell}\,\alpha_{ab}(J),
 \qquad \nu(I)=m_I\prod_{\ell\in I}q_\ell^{-1}.
\]
式中 W 还要乘上按 \(\sum_Jq_\ell\) 选取的第三次力 OU 卷积矩阵。该式按 I 及 j 槽相加，先前互异的升阶支路最终用三角。枚举所有 J 代价大，但 \(\alpha\) 中 \(P\cap B\) 若全取或全不取则动量已知，否则它的和为单腿 \(u\) 或 \(j-u\)，因为 \(r\le3\)。只需按 \(j,\sum_B|i|^2\) 预积单腿边缘，再和 \(\theta\) 做一次卷积。[cross.py](cross.py) 用原有序分裂和全部 a 槽选择对十个轨道及额外旋转独立复核 325 组，最大相对差 \(1.23\times10^{-14}\)。

[角向价](angular.json) 为 20.63538 微。[mobility.py](mobility.py) 还对 2 范一列尝试 [移动权](../density_mark_delta/REPORT.md)。固定读数产生消灭掩码后，终词唯一确定原词。逐个槽的平方因子分别为已有同动量占数加一或反动量占数，再除以 \(q\)。原状态在固定末腿的稳定子下不变，故先对因子乘积作群平均，再对可能占数取最大。为放宽可行域，可允许全部 m 腿都分到被计的动量上，因所有非负因子随占数单调不减。将移动权与原价逐形状择优后 [余价](mobility.json) 为 18.01718 微。

## 4　额外传播与结论

[ellipse.py](ellipse.py) 独立测试最大动量块版本再移动一次真实 D。若时间矩阵 F 满足 \(F^*F\preceq G\)，而末端 OU 频率 \(\lambda\) 所需的时间向量为 \(W_\lambda\)，写 \(F=AR^\ast,\ RR^\ast=G,\ A^\ast A\preceq I\)。设 \(v_\lambda=R^\ast W_\lambda\)。对任意 \(Q\succeq v_\lambda v_\lambda^\ast\)，有
\[
 \sum_\lambda\|\Pi_\lambda F W_\lambda\|^2\le
 \sum_\lambda {\rm tr}(\Pi_\lambda AQA^\ast) \le {\rm tr}(Q).
\]
令 B 为 \(\sum p_\lambda v_\lambda v_\lambda^*\) 的正定化平方根，可取 \(Q=B\max_\lambda v_\lambda^\ast B^{-1}v_\lambda\)。这保留全部允许频率和相同标记、相同时间的符号，不需要额外高阶张量。得到 39.42909 微，与同一最大块的 40.18395 相近。此对照未与分动量支路叠加。

[分组对照](isolate.json) 在 20.63538 微的估价下单独考察第四次力的输出阶 4 至 9，分别为 2.48、4.77、8.87、10.59、3.91、4.00。只看低输入升高的费用为 4.46，只看高输入到四阶以上则为 16.50。各项共用同一球，不能相加。即使多算四、五阶回流，六、七阶之间的真实耦合仍需要新的控制。

将显式部分与移动权后余项的同一约束合并，得到 [全部 A=3 的第四次力筛查](joint.json) 18.80804 微。该值反映本实现的上包宽度，不能作为真实损失、任何方法的必要下限或正式阈值。本结果没有 A 少于三条的第四次力费用，也没有替代其他传播和初态支路。未新增抽样和轨迹，未访问确认集。真实半群的 Duhamel 分解明确保留未截断余项，18 点时间插值、10 点求积和双精度计算仍无区间证书。连续稳态估价没有缩小原始开发数据的初态和步长误差。

## 5　复算

从仓库根目录运行。默认检查各形状、合价及椭球对照。--algebra 增加小字母表、分裂边缘与移动权检验。--full 使用私有临时目录，从 [单末腿](../density_lag_three_early/single.py) 开始重建，需已有 Python 依赖和 CC 或 Zig。默认不会覆盖回执。

~~~powershell
python -B -X utf8 goal03_dynamic/density_lag_three_high/verify.py
python -B -X utf8 goal03_dynamic/density_lag_three_high/verify.py --algebra
python -B -X utf8 goal03_dynamic/density_lag_three_high/verify.py --full
~~~
