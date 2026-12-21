# 双端条件矩阵的两级隐藏消元筛查

本页全部数值为确定性浮点诊断，未进入 KL 合账。沿用[前一轮](../density_fisher_p/PROOF.md)的 \(p,V,Z_m\)，取 \(\alpha=1\)，仅为比较统一按最贵的 \(d=Z_m\)。若 \(a_+,a_-\) 分别上包两端多项式条件协方差的 HS 平方期望，则历史费用 .002 对应
\[
 \sqrt{a_+}\big(a_-^{1/4}+2p+V\big)^2\lesssim .32312 .
\]
这来自解 \(x^2/2+4xd/3+d^2=.002,\ x^2=.008\sqrt{a_+}(a_-^{1/4}+2p+V)^2\)，与原验收阈值无关。

## 整个矩阵一起作隐藏分部

在任一端令 \(A=A_\pm\) 去掉人为加入的可见线性项，\(F=AA^\top\)。端点可见场 Y 已知，删可见函数不改变条件协方差，而且 \(0\preceq\operatorname{Cov}(A\mid H)\preceq E[F\mid H]\)。[先前单向量原像](../density_hist_static/PROOF.md)用 \(\delta_{\gamma,\mathrm{hid}}M=A\) 时，A 正、反的 \(\gamma\|M\|^2\) 分别为 .03231、.02938，其中仅隐藏零模的项为 .02623、.02150，[pilot.py](pilot.py) 可复比。单独放大 \(M(D-U)\) 四矩代价过大。

这里对整个 F 先消非零隐藏模，再用零模势。写 \(u=X_0-.824\)，这里 \(X_0\) 为场的均匀分量而非路径初态。记 \(\mathcal N\) 为非零隐藏坐标，\(R=\pi_{\gamma,(Y,u)}F\)，
\[
 W_\perp=\nabla_{\mathcal N}(-L_{\gamma,\mathcal N})^{-1}(F-R),\qquad
 \gamma\|W_\perp\|^2=\sum_{k,l,h:\lambda_h>0}
  \frac{\prod_j m_j(h)!}{\lambda_h\prod_{j\in h}q_j}|F_{kl}(h)|^2,
 \quad\lambda_h=\sum_{j\in h\cap\mathcal N}q_j .
\]
多重集按位置计。于是 \(\delta_{\gamma,\mathcal N}W_\perp=F-R\)。[原生程序](gram.c)从每对输出词逐腿决定保留或找另一顶点的反号腿缩并，按剩余腿排序作 7 位无冲突打包，合并同词再取平方。仅省略第一输出取相反方向的共轭行。使用有限词的原 OU 基，未取轨迹。[高斯诊断](pilot.json)如下。

|相机与方向|全矩阵平方|只留可见 Y|留 Y 和 u|全部隐藏原像平方|非零隐藏原像平方|
|---|---:|---:|---:|---:|---:|
|A 正|.39969|.03944|.11595|.01963|.006454|
|A 反|.79789|.07271|.15393|.02656|.009363|
|B 正|.37931|.03944|.12097|.01965|.005239|
|B 反|.76057|.07307|.15721|.02591|.008166|

记 \(G=\nabla\log(d\mu/d\gamma)\)，\(\mathcal Z\) 为按该端点给定初态、向记录内部运动的隐藏似然分数。对 A 反使用正向记录，A 正使用反向记录。以
\[
 b(u)=e_0+e_1u-.412 :u^2:-:u^3:/6,\qquad
 D_0 w=(q_0u-b(u))w-w'
\]
作参考，\(e_0,e_1\) 来自[漂移原核](../hodge_force/check.py)，b 是 \(C_0=(D-U)_0\) 在比较律给定 u 的均值。令 \(W_0=w(Y,u)\)。由条件 score 等于真稳态 score 加 \(\mathcal Z\)，
\[
 E[F\mid H]
 =E[R-D_0w + W_\perp G_{\mathcal N}+ w (G_0-b)
          +W_\perp\mathcal Z_{\mathcal N}+w\mathcal Z_0\mid H] .
\]
W 分量为矩阵，收缩相应隐藏腿。分数对给定真端点平均为零，故条件 Jensen 后，前四项与后两项的交叉在总期望消去。该正交性不适用于任意固定 H 下的条件平均积。

## 筛查

[baseline.py](baseline.py) 用可见 Wick 核直接乘法计算 \(\|R\|^2\) 的比较均值和标准差，测试 \(A+\alpha Y\) 的七个线性偏置，\(\sigma=.425192\)。不处理零模时用均值加 \(\sigma\) 倍标准差的[最低试价](baseline.json) A 正、反为 .50356、.49873，对应左边 .66434，而且还未计非零隐藏原像。若把零模也用比较律积分，代价降至 .05556、.09198，但还需补零模与真实测度的差异。

[offset.py](offset.py) 对 R 的每个零模 Hermite 项解参考方程的加权最小二乘，在方差 \(2/q_0\) 的权下惩罚 \(2\gamma_{2/q_0}w^2\)，w 为至多五次。这里只优化纯零模和可见场部分。对 \(R-D_0w\) 和 w 的 HS 平方再按标准比较高斯计算均值和方差，零模 32 点 Gauss-Hermite 的精确次数 63，高于所有试探的最高次数 56。给定零模后的可见分量用 Wick 正交。[这组诊断](offset.json) 的残差试价分别 .05530、.09726，w 矩阵平方试价 .02313、.02365。左边 .11055，前提是免去 \(W_\perp G_{\mathcal N}+w(G_0-b)\) 及 Fisher 费用。非零隐藏原像和 w 均非有界，真得分的已认证小二矩不能直接控制乘积平方。[加权恒等式](PROOF.md)只对特定可见权给出可用数字，尚未覆盖这里的 W。

[pressure.py](pressure.py) 另试[双边路径平移](../density_hist_static/PROOF.md)，沿均匀模取 \(\eta(t)=e^{-\rho|t|}\)，路径分数 S，\(J=\mathcal D S\)。令 w 由 R 各一至四次零模 Hermite 项分别降一阶并乘可调常数。因 \(E[wS-w'\mid H]=0\)，分部给
\[
 E\|R-wS+w'\|^2=
 \mu(\|R\|^2-2R':w+\|w'\|^2)+E\|w\|^2 J .
\]
若 \(b_1=\|\partial_0 B\|^2,\ a_1=\partial_0 B_0,\ c_1=\|\partial_{00} B\|\)，分母中 \(J\) 的均值为 \(\rho/2+\mu b_1/(2\rho)\)，其与 \(\|w\|^2\) 的协方差上包是后者的标准差乘
\(\operatorname{sd}(b_1)/(2\rho)+\operatorname{sd}(a_1)+\sqrt{\mu c_1^2/(8\rho)}\)。随机积分只需负时间侧。程序对前三个局域项及 J 均值项一起作密度转移，波动项仅取假设常数和高斯标准差。即使设 \(\mu b_1=16\) 且免去所有 J 波动，仍得到[筛查费](path.json) .44089、.44326，左边 .59066。此式中的 \(\|R\|^2\) 最高零模八次幂没有被三次 w 消除，直接转移失去前式的优势。

这些试算只限制具体估价，不能据此给真实历史费用下端。没有新样本或确认集访问。可从仓库根运行，默认仅回放。需要上游使用的 Zig 或 CC。一次编译后复核四行投影和 A 两方向试探，另外加回原线性项后对独立的[可见条件矩阵](../density_hist_hs/moments.json)逐行校验。浮点优化只对照最小值的量级。

~~~powershell
$env:OPENBLAS_NUM_THREADS='1'
python -B -X utf8 goal03_dynamic/density_fisher_loss/pilot.py
python -B -X utf8 goal03_dynamic/density_fisher_loss/replay.py
~~~
