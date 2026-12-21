# B 相机三模项的单边定价

在固定三维连续稳态下，原 B 五帧读出的二矩满足
\[
 E_P O^2 \le 0.00000944737288656145058 .
\]
这个上端只需原物理盒的单时矩与相反时间方向各自的鞅性质。它独立于读出均值下端。
[四边时间顺序](PROOF.md)保持不变。下文收紧每条边上每个方向的鞅 RMS $L$，
及每条边的总余项 RMS $R$。复算依次用

~~~powershell
python -B -X utf8 goal03_dynamic/b_noise/causal.py
python -B -X utf8 goal03_dynamic/b_noise/edge.py
python -B -X utf8 goal03_dynamic/b_noise/combine.py
~~~

逐项对照 [causal.json](causal.json)、[edge.json](edge.json)、[combined.json](combined.json)。
第一个程序只核对旧单价下的四边组合。第三个程序也用全部 144 个有序内积重做此项核对。
三个程序只读取已有证明输入或回执，不采样，不读取轨迹。

## 1. 平稳方程对单时双模的约束

以下 $i,j,l$ 指三条非零、不相互共轭的相机腿。约定
$K=(9,18,45)$，$q_i=K_i+2.974$，$h=.004$，
$B$ 为真实漂移，$D_i=B_i+q_i X_i$，$v=B-\nabla\log\mu$。
沿用 [b_floor 第 1 节](../b_floor/PROOF.md) 和 [paired_caps](../paired_caps/NARROW.md)
的单时矩上端
\[
 M_{jl}(a,b)\ge \mu |X_j|^a|X_l|^b,\quad
 B_{ip}\ge\|X_i\|_p,\quad P_i\ge\mu|X_i|^2.
\]
它们在代码中分别为 raw、mode、P。同一 Stein 耦合各幂矩使用
[second.update](../paired_caps/second.py) 的既有输入。用
$D_{i2},D_{i4}\ge\|D_i\|_{2,4}$ 分别表示该力的二范、四范上端。
前者取 [单力表](../free_mean/single.json) 每壳第 0 项，含义见
[力交叉](../diagonal_force/REPORT.md) 的零权行与
[重定价](../free_mean/inputs.py) 中开根号的代码。后者取更新后的四阶矩的四次根。
它们均为真实边缘矩的界。

每个复模的二次变差率为 2，不同腿无混合二次变差。对
$|X_j|^2|X_l|^2$ 取稳态生成元，按因子 2 约去得
\[
 (q_j+q_l)\,\mu |X_jX_l|^2
 =\mu(|X_j|^2+|X_l|^2)
  +\Re\mu\!\left[\bar X_jD_j|X_l|^2+\bar X_lD_l|X_j|^2\right].
\]
所有项有有限矩，等式可由局域 Itô 公式取极限，鞅积分平方可积。由 Cauchy
\[
 \mu|X_jX_l|^2\le
 \frac{P_j+P_l+D_{j2}\sqrt{M_{jl}(2,4)}+D_{l2}\sqrt{M_{jl}(4,2)}}{q_j+q_l}.
\]
按遗漏的腿 i 排序，开根后分别不超过 .035271、.047703、.076117。
这三个数同时更新正反鞅中的 $U_{i,4}$ 及单噪声估计中的同一物理矩。
使用 [narrow.json](../paired_caps/narrow.json) 已向上舍入的三噪声方差，
各处按正系数计费。程序用原函数在进程内替换单个双模矩输入，返回后还原。

## 2. 同向力乘鞅的未来条件化

按 [式 (2)](../b_floor/PROOF.md) 原符号，
$\lambda_i=w_i-\sum_k w_k/2$，$d_i(s)=e^{-q_i(h-s)}$，
$T_i=\lambda_j M_j x_l+\lambda_l M_l x_j$。这里 $x$ 是所选方向的出发端，
$M_k$ 是该方向一整条边上的布朗创新，包含扩散系数。
先只估计两个方向的 $\mathcal D_i T_i/2$，其中
$\mathcal D_i=\int_0^h d_i(s)D_i(X_s)\,ds$。
在反向也先用 $D$，反向漂移中的 $-2v$ 在下一节合并。
写 $u=s/h$ 和
\[
 W=\lambda_j^2|x_l|^2+\lambda_l^2|x_j|^2 .
\]
给定方向滤过 $\mathcal F_s$，未来创新独立、均值为零，故
\[
 E(|T_i|^2\mid\mathcal F_s)
  =|T_i(0,s)|^2+2(h-s)W=:Y_s.
\]
$D_i(X_s)$ 在此滤过内可测。只在计算 $Y_s$ 自身的幂矩时再给定 x。
此时 $T_i(0,s)$ 为圆复高斯，复方差 $2sW$。因此
\[
 \begin{split}
 \|D_i(X_s)T_i\|_2&\le
 \|D_i\|_{2r/(r-1)}(2h)^{1/2}(\mu W^r)^{1/(2r)} C_r(u)^{1/(2r)},\\
 C_r(u)&= E(1-u+uZ)^r
   =\sum_{t=0}^r {r\choose t}t!\,u^t(1-u)^{r-t},
 \end{split}
\]
其中 $Z$ 为均值 1 的指数变量。第一式是对 $E|D_i(X_s)|^2Y_s$ 使用 Hölder，
没有对过去创新与 $D$ 假设独立。取 $r=4$，插值给
$\|D_i\|_{2r/(r-1)}\le D_{i2}^{1-2/r}D_{i4}^{2/r}$。
$W^r$ 展开后按 $M_{jl}(2(r-k),2k)$ 支付，保留两条腿的联合幂矩。

乘 $d_i(s)$ 再按时间积分。将 $[0,1]$ 分为 64 格，每格指数取右端，
$C_r$ 是仿射非负量 r 次幂的期望，故凸。先由端点均值控制它的积分均值，
再用凹幂 $1/(2r)$ 的 Jensen。由两方向三角与系数 $1/2$，只需付一份。
三条腿合付小于 .000317436，上游该项为 .000446972。

## 3. 把末行速度项与反向速度创新合并

现在 $x,y$ 分别是正向起点、终点，$s$ 也取正向时间，
$e_i(s)=e^{-q_i s}$，$\rho_i=e^{-q_i h}$。
注意式 (2) 末行括号恰为 $x_jy_l+y_jx_l$。故两个速度项之和为
\[
 \sum_i\int_0^h v_i(X_s)
 \left[\lambda_i(x_jy_l+y_jx_l)
 +e_i(s)(\lambda_j M_j^- y_l+\lambda_l M_l^-y_j)\right]ds .
\]
反向精确变常数公式给
\[
 x_j=\rho_j y_j+\widehat M_j^-+
 \int_0^h e_j(t)\,[D_j(X_t)-2v_j(X_t)]\,dt .
\]
这个替换保留真实非线性。将括号中无积分部分记为
\[
 G_i(s)=\lambda_i(\rho_j+\rho_l)y_jy_l
       +\eta_{ij}y_l+\eta_{il}y_j,\qquad
 \eta_{ij}=\lambda_i\widehat M_j^-+e_i(s)\lambda_j M_j^-.
\]
设 $b_j,r_j$ 为 $e_j,e_j^2$ 在边上的积分均值。给定 y，两个创新组合相互独立、
圆复高斯，且
\[
 E(|\eta_{ij}|^2\mid y)=2h(\lambda_i^2r_j+2\lambda_i\lambda_j e_i(s)b_j
                                  +\lambda_j^2 e_i(s)^2).
\]
特别是两权异号时的负交叉被保留。令 $u_{ij}$ 为此方差的统一上端。
对固定 $e_i$ 真值表达式是权重的半正定二次型，对固定权重是 $e_i$ 的凸函数。
先覆盖原线性权重盒顶点，再覆盖 $[\rho_i,1]$ 端点，用 $r_j$ 上端、
$b_j$ 两端向外舍入。指数及积分沿用 14、15 阶交错界。

令 $a_i=|\lambda_i|(\rho_j+\rho_l)$，由非中心圆复高斯矩
\[
 \|G_i(s)\|_{2r}^{2r}\le
 \sum_{t=0}^r{r\choose t}^2t!\,a_i^{2(r-t)}
   \sum_{k=0}^t{t\choose k}u_{ij}^ku_{il}^{t-k}
      M_{jl}(2(r-k),2(r-t+k)).
\]
这是给定 y 后同次数的复正、负幂配对，再把条件方差按二项式展开。
用 [三腿联合角向约束](../b_floor/PROOF.md) 的 $c_{ip}$，可付
$h(\sum_i c_{ip}^2\sup_s\|G_i(s)\|_{2r}^2)^{1/2}$，
其中 $1/p+1/(2r)=1/2$。对 $(r,p)=(2,4),(3,3)$ 分别计算，后者
$c_{i3}=c_{i2}^{1/3}c_{i4}^{2/3}$。取小得到 .000589861 以内。
这里没有对 $G_i(s)$ 和 $v_i(X_s)$ 使用条件独立。

## 4. 剩余双积分

单速度单力项为
$\sum_{i\ne j}\iint v_i(X_s)\lambda_i e_j(t)D_j(X_t)y_l\,dt\,ds$。
用同一个六阶速度向量界，$D_j$ 四范、$y_l$ 十二范，按 t 积分得
\[
 h^2\left[\sum_i\left(c_{i6}|\lambda_i|
                 \sum_{j\ne i} b_j D_{j4}B_{l,12}\right)^2\right]^{1/2}.
\]
在内和中 $l$ 总是余下的一腿。双速度项原有因子 $-2$，
同时交换 $i,j$ 与 $s,t$ 并平均后，精确为
\[
 -\sum_{i\ne j}\iint v_i(X_s)v_j(X_t)
          [\lambda_i e_j(t)+\lambda_j e_i(s)] y_l \,dt\,ds.
\]
以 $g_{ij}$ 表示方括号绝对值的顶点上端。取 $p=24/5$，
$c_{ip}=\sqrt{c_{i4}c_{i6}}$。两个速度向量按各自 $c_{ip}$ 归一化，
用系数矩阵的 Frobenius 范数支配算子范数，再用
$2/p+1/12=1/2$ 和平方和三角，得到
\[
 h^2\left[\sum_{i\ne j}(c_{ip}c_{jp}g_{ij} B_{l,12})^2\right]^{1/2}.
\]
此处按有序对求和。两项小于 .000079509、.000033415。

## 5. 四条边的合成

新单向单边 $L\le .002428029$，单边总余项 $R\le .001020219$。
[combine.py](combine.py) 按原单位将五个非负平方加到四边平均的平方上。
五个向量取源码 vectors 中的固定有理数，归一化方式同 [时间顺序证明](PROOF.md)。
144 个有序乘积中有 12 个对角、60 个由时间顺序正交、72 个归入 15 类。
最后一组按类先带符号合并，费用小于 $2.740\times10^{-12}$。
所有显示结果按未缩位的有理上端计算。读出噪声与清洁项正交，
更新的三类总噪声二矩至多 $4.3667864\times10^{-7}$。

相比 NARROW，二矩上端下降约 43.80%。该改进仍只约束原物理盒的连续稳态，
不改变读出或临界参数。无新增抽样及路径离散，64 格积分以凸性全覆盖。
原条件风险继承上游，不能将此项视为对冻结离散启动、有限步或三维标度的验证。
