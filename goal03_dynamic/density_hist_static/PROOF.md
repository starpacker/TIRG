# 整段可见历史下的隐藏方向与条件协方差

原三维连续稳态中，即使从可见历史自适应地选择漂移波动最大的单一方向，其正交补仍有可定量验证的方差。这个损失和漂移条件均值能同时从四矩费用中扣除。在原完整无噪可见路径上就成立，适用于[原五帧上界](../density_history_shell/REPORT.md)的两侧预测。只加强历史协方差上端，不是 KL 或临界指数的下界。

## 1　去均值和正交补

取[原多项式](../density_history_center/PROOF.md) \(A=A_\pm\)。\(Y=OX\) 仅指可见的三个共轭对，\(y=X-.824e_0,\ q_i=9|i|^2+2.974\)。对 k 表示半径时，\(A_k\) 为正向漂移投影到半径 \(k\ge8\) 的球，\(e=14.827k^2|A-A_k|^2\)。也允许两侧不截帽，此时 \(A_k=A,e=0\)。反向真实漂移的额外项仍由上游另付。H 是以当前时刻 0 为端点的任一原方向或倒放方向可见记录，含当前 Y。记
\[
 u=E[A_k\mid H],\quad C=\operatorname{Cov}(A_k\mid H),\quad
 v=|u|^2,\quad c=\operatorname{tr}C,\quad w=c-\lambda_{\max}(C).
\]
用实六维矩阵，复 Fourier 参数含正负两个方向。由原截帽不等式及条件 Jensen，
\[
 \mu|A|^4-\mu e-E\|C\|_{\rm HS}^2
 \ge E[(v+c)^2-\|C\|_{\rm HS}^2]
 \ge E[v^2+2vc+cw]\ge(Ev+\sqrt{6/5}\, Ew)^2.       \tag{1}
\]
第二步因 \(\operatorname{tr}C^2\le\lambda_{\max}(C)c\)，第三步因 \(c\ge6w/5\)。故两端条件协方差的 HS 乘积价可以用 \(E\|C\|^2+\mu e\) 的根，原[创新不等式](../density_hist_hs/PROOF.md)用的算子恰为中心化的两随机向量。不将这个折扣用于含非零条件均值的二矩矩阵或无条件四矩。

[visible.py](visible.py) 以
\[
 \sqrt{Ev}\ge\frac{\mu(A\cdot Y)-4(\mu|A|^4)^{3/4}(\mu|Y|^4)^{1/4}/(27k^2)}
 {\sqrt{\mu|Y|^2}}
\]
给出第一项。分子修正由 \((r-k)_+\le4r^3/(27k^2)\)，不截帽时为零。对 \(x=\mu|A|^4\) 初取[六阶有符号上包](../density_hist_join/checked.json)。\(\mu|Y|^4\) 由下述密度 Cauchy 和独立复模的高斯四、八矩给出。对 \(\mu|Y|^2,\mu(A\cdot Y)\) 及后面的 \(\mu\operatorname{tr}G\)，均先立方平均再加真实生成元约束。见第 4 节。

## 2　可见历史不变的路径平移

取真实双边平稳场 \(dX=B(X)dt+\sqrt2\,dW,\ B=-Qy+D\)。仅在证明中延拓原路径。给每个选用的真正隐藏实方向 i 取 \(\eta_i(t)=\exp(-\rho q_i|t|)\)，\(\rho=7/5\)。记
\[
 d_i(t)=\dot\eta_i(t)e_i-\eta_i(t)\partial_iB(X_t),\qquad
 S_i=\frac1{\sqrt2}\int_{\mathbb R}d_i\cdot dW .
\]
平移 \(X_t\mapsto X_t+a\eta_i(t)e_i\) 的导数记为 \(\mathcal D_i\)。它在时刻 0 对端点函数就是 \(\partial_i\)，对可见记录为零。以下两个式子在实坐标下成立，随后作复线性延拓。
\[
 E[F S_i]=E\mathcal D_iF,\qquad
 E[F S_i S_j]=E\mathcal D_i\mathcal D_j F+
 E\bigg[F\bigg(\frac12\int d_i\cdot d_j dt
 -\frac1{\sqrt2}\int\eta_i\eta_j\partial_{ij} B\cdot dW\bigg)\bigg].          \tag{2}
\]
先用时间紧支的平移并在支集左端之前启动，初值项为零。一次分部按[隐藏平移证明](../density_hist_shift/PROOF.md)的停止、路径截断与去截断，对多项式柱函数成立，可乘任意有界可见柱函数。二次式只需将一次分部用于 \(F S_i\) 的左端 Riemann 和，增量 \(dW=(dX-Bdt)/\sqrt2\) 的平移导数是 \(d_jdt/\sqrt2\)，而 \(\mathcal D_jd_i=-\eta_i\eta_j\partial_{ji}B\)。有限时间内多项式矩、Itô 等距及 Hölder 给出和式及其导数期望的收敛。先处理 0 两侧的分段光滑时间函数，再以尾部平滑截断逼近整实线，指数衰减和同一平稳矩控制二、四范极限。所用场矩在有限维耗散原盒均存在。这个推导无需假设全程未停止的指数鞅可积，也无需对路径最大值作二次微分。所有条件正交结论由有界柱测试的单调类延拓。

现在 k、l、i 作为波矢。令 \(\partial_i y_j=1_{i=j}\)，\(S_i\) 是沿复方向 \(e_i\) 的实平移分数的复延拓，\(S_{-i}=\overline{S_i}\)。令
\[
 Z_k=\sum_i m_{ki}y_{k-i} S_{-i},\qquad
 G_{kl}=\sum_i \partial_i A_k\, m_{l,-i} y_{l+i}.
\]
这里只保留 i 和 k−i 均为非零隐藏模的项。写 \(a_{ki}\) 为 \(A_k\) 二次核中该无序对的系数，取 \(m_{ki}=w_k a_{ki}/(q_i+q_{k-i})\)。本相机 k 均有奇坐标，故 \(2i=k\) 不会发生。按壳 9、18、45，正向权 \(w_k=(1,1.33,1.62)\)，反向 \((1,1.54,3.24)\)。由 \(\partial_{-i} y_{k-i}=0\)，有 \(E[Z\mid H]=0\)。G 使用两下标不共轭的表示，迹为 \(\sum_kG_{k,-k}\)，HS 平方为所有有向格的绝对平方和。

取可测秩一实正交投影 P 指向 C 的最大特征值，重根时以固定顺序投影坐标基并取首个非零者。第一式 (2) 给
\[
 E[(I-P)A\cdot Z]=E[(I-P):G]
 \ge \frac56\mu\operatorname{tr}G
 -\sqrt{\frac56(1+\sigma^2)\gamma\|\operatorname{Sym}G-I\operatorname{tr}G/6\|^2}
 =:s .
\]
用到 \(\|P-I/6\|^2=5/6,\ \sigma=.4251917227372341\ge\|d\mu/d\gamma-1\|_2\)。原物理双向漂移都用同一正向 B 构造 S，无需反向得分的四矩。因 \(E|(I-P)(A_k-u)|^2=Ew\)，任意 \(V\ge E|Z|^2\) 给
\[
 \sqrt{Ew}\ge s/\sqrt V-\sqrt{x}/(4k),                                      \tag{3}
\]
其中 \(x\ge\mu|A|^4\)，用到 \((r-k)_+\le r^2/(4k)\)。此处采用[低频联合证书](../density_hist_band/checked.json)的上端。对反向多项式没有截帽损失。

## 3　分数能量的代价

对 \(E|Z_k|^2\) 在 (2) 取 \(F=y_{k-i}y_{j-k}\)，方向 \((-i,j)\)。混合导数贡献
\(D_2=\sum_{ki}m_{ki}m_{k,k-i}\)，两个因子的另一个配法因 \(k\ne0\) 为零。末项在正时间是条件均值零的 Itô 积分，负时间作 Cauchy 及等距，费用上包
\[
 H_2=\sum_{k,i,j}|m_{ki}m_{kj}|
 \sqrt{\frac{\mu\|\partial_{-i}\partial_j B\|^2}{4\rho(q_i+q_j)}}
 \sqrt{\mu |y_{k-i}y_{k-j}|^2}.
\]
\(B''_{-i,j}=\Pi[(.36\,i\cdot j-X)e_{j-i}]\)。设
\(d=1_{j-i\text{ 在球内}}(.36\,i\cdot j-.824)^2\)，则其二矩至多
\[
 d+\sum q_l^{-1}+
 \sigma\sqrt{4d/q_0+2\sum q_l^{-2}} .
\]
这是保留常数项投影、容许全部随机 Fourier 模的平方上包再按高斯均值和方差转移。后因子的根内，对 a=k−i、b=k−j，取 \((2+\sigma\sqrt{20})/(q_aq_b)\) 若 \(a=\pm b\)，其余取 \((1+\sigma\sqrt3)/(q_aq_b)\)。

(2) 的普通积分部分等于 \(\tfrac12 E\sum_k\int\|\sum_i m_{ki}y_{k-i}d_{-i}\|^2dt\)。按 \(B'=-Q+D'\) 作 Minkowski。线性项平方为
\[
 J_0=\tfrac12(\rho+\rho^{-1})\sum_{ki}q_i m_{ki}^2 \mu|y_{k-i}|^2 .
\]
先合并轨道平均的二次多项式，再按 \(\sigma\) 一次转移。对剩下的
\[
 D'a=\Pi[(1.974-X^2/2)a+.04\nabla X\cdot\nabla a]
\]
定义
\[
 J_1=\sum_{ki}m_{ki}^2/(2\rho q_i q_{k-i}),\qquad
 J_2=\sum_{ki}9|i|^2 m_{ki}^2/(2\rho q_i q_{k-i}).
\]
固定空间点和时间，\(a=\sum_i m_{ki} y_{k-i}(0)\eta_i e_{-i}\) 在比较高斯下为线性场，\(\gamma|a|^2=\sum_i m_{ki}^2\eta_i^2/q_{k-i}\)。复值和向量都视为实向量，平方范是加权独立卡方和，故四、八矩不超过标量同方差的 3、105 倍幂值。由高斯转移，
\(\|a\|_{4,\mu}^2\le W\gamma|a|^2,\ W=\sqrt{3+\sigma\sqrt{96}}\)，因为 \(z+\sigma\sqrt{105-z^2}\) 在 \(0\le z\le3\) 递增。梯度同理。以 \(V_0,U_0\) 表示真实 \(1.974-X^2/2,\ |\nabla X|\) 的四范平方上包，得到
\[
 J_D=W(\sqrt{J_1 V_0}+.04\sqrt{J_2 U_0})^2,\qquad
 V=(\sqrt{J_0}+\sqrt{J_D})^2+D_2+H_2 .
\]
这里只对时刻 0 和 t 作 Hölder，不要求二者独立。\(V_0\) 用单点正态均值 .824、方差 \(\sum q_l^{-1}\) 求四八矩后按 \(\sigma\) 转移。\(U_0\) 用三维实高斯梯度，分量方差 \(\sum_l9|l|^2/(3q_l)\)，四八矩系数 15、945。[score.py](score.py) 用有理数及整数根实现这些公式。

## 4　计算、检查与结果

[shadow.py](shadow.py) 用原有向展开逐词微分后乘以一个场，保留新腿的一切 Wick 缩并。所得 G 最高三阶。对 \(\operatorname{tr}G,A\cdot Y,|Y|^2\)，令 R 是 48 元立方平均，取[经核验的 65 列生成元](../density_hist_control/verify_generator.py)三次试探 \(\psi\)。在未白化的轨道平均 Wick 坐标精确计算
\[
 \mu F\in \gamma[g(RF+L\psi)]\ \pm\
 .345526233362120686\,\|\Pi_{\ne0}(RF+L\psi)\|_{2,\gamma},
\]
见[同一个真实密度半径](../density_hist_radius/REPORT.md)。每轨道权为占数阶乘积除以轨道大小和频率积。g 的方向系数采用原 \(10^{-12}\) 格。最小二乘仅提出 \(10^{-14}\) 格试探，复算从 JSON 直接读取。\(F\) 至多四次，\(L\psi\) 至多五次，无余阶截断。

|通道| \(\mu\operatorname{tr}G\) 下端 | \(V\) 上端 | \(Ev\) 下端 | \(Ew\) 下端 | (1) 下端 | 新矩阵根上端 |
|---|---:|---:|---:|---:|---:|---:|
|A 正|.0770098|.151574|.0393107|.0080685|.0023183|.892909|
|A 反|.2707924|.588760|.0870836|.0322884|.0149949|1.176853|
|B 正|.0829893|.168237|.0392349|.0087459|.0023829|.878913|
|B 反|.2937210|.668187|.0866924|.0359379|.0158912|1.155721|

[checked.json](checked.json) 的 debit 是完整扣减下端。若后续获得同一多项式更小的四矩上界 x，可以直接用 \(\sqrt{x-\text{debit}}\)。不能再从同一四矩中重复扣除 [visible.json](visible.json) 的较小费用。所有值仅涉及原连续稳态盒，无新增轨迹或抽样，不包含制备与步长误差的改进。不能据此判定三维指数、完整 KL 排序或 Gate D。

从根目录执行，默认只读回执。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_hist_static/visible.py
python -B -X utf8 goal03_dynamic/density_hist_static/checked.py
python -B -X utf8 goal03_dynamic/density_hist_static/audit.py
~~~

[audit.py](audit.py) 直接从漂移点积和二、三次导数式计算常规复矩阵，按共轭转置取实对称部分。独立枚举第三腿新缩并、复方向重数及互换贡献，四行的高斯迹、无迹对称能量和互换项在显示精度一致。下端用 65 位十进制复算，允许展示取整的差异。

### 未采用的筛查

早期先试静态 \(\delta_{\gamma,H}M\) 原像，把条件二矩拆成 \(M\partial_H A\) 和密度得分修正的条件乘积。单独收取 \(M(D-U)\) 的四范费用过高。在 A 正向的粗略试算中约 1.88，而前一个导数项本身约 .397。去掉均匀模后仍要补回纯均匀模和可见场的混合多项式。[pilot.py](pilot.py)、[charges.c](charges.c)、[evaluate.py](evaluate.py)、[cond.py](cond.py)、[cond.c](cond.c)、[mass_shift.py](mass_shift.py) 是这种失败试算的记录。固定均匀模后的非线性分箱不是高斯求积可精确积分的纯多项式，且部分试算已刻意免付残差，没有参与上包。可用 python -B goal03_dynamic/density_hist_static/pilot.py A 1 重看第一种诊断。直接对 \(AA^\top\) 作单方向路径导数的诊断 [path.py](path.py) A -1 也只给很小的低阶中心量。它最后显示的 unadjusted 用 q 代替分数二矩，不能用作证书。[fit.py](fit.py) 仅为确定性试权。
