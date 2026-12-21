# 低阶反馈与未选高阶词的共同稳态费用

原三维连续盒中，五帧 A 相机已定价的同刻量与至少五个普通零模槽的曝光历史合计，在主行条件下的下端提高到 **2.545215** 微单位。未覆盖的分时历史仍可改变完整读出的符号。

|原风险条件|[上次合账](../density_union/ledger.json)|[本次](checked.json)|
|---|---:|---:|
|359|1.579899|2.545215|
|72|4.091510|5.056826|
|135|2.596290|3.561605|
|151|2.196547|3.161862|

单位是 \(10^6 E O_\Sigma/h^2,\ h=.004\)，各行均向下取整。359 是原主行，其余是有另计风险的补充结果。这里只替换[原合账](../density_union/REPORT.md)中相同的物理分量。不能再把旧独立上端作为一笔误差加回，也不能把这些下端当成整个方向 KL。

## 1　把未知余量放在同一二次型中

沿用[四阶稳态伴随与五个方向](../density_extra_freq/REPORT.md)。取 \(H=-L_0\)，\(r=d\mu/d\gamma\)，\(e=r-g\)，\(R=L^\dagger g\)，\(J=L^\dagger 1\)，内积相对比较高斯。\(Q=b+\eta H-J/2\succeq0\)，\(b=43.27802432937124,\eta=.632310375,\ k=b/144,\ \ell=1-\eta-k,\ \alpha=\ell/k\)。
令 \(D=H-144+146.88\Pi_0\)，\(d_I\) 为其本征值。定义
\[
 d'_I=d_I+\alpha\lambda_I{\bf1}_{\lambda_I>144},\qquad
 N=\{I:1\le |I|\le8,\ 0<\lambda_I<144\}.
\]
\(B\) 是 7959 个归一的 \(LU_i\) 列，\(B^*e=-B^*g\)，\(M\preceq-B^*D^{-1}B\) 为原定点正定矩阵。这里只使用原 \(M\)，没有采用任何另加的矩阵增量。

设 \(W=A_0+Z\)，其中 \(A_0\) 是[8417833 个同刻与端点的残差](../density_reprice/REPORT.md)，\(Z\) 是[第 18 档选中源](../density_spectrum/REPORT.md)的九、十阶输出。未知多项式 \(T=\sum_{n=6}^{10}T_n\) 包括[六至八阶回代误差](../density_budget/checked.json)与[九、十阶落选源及输入格误差](../density_signed_check/bound18.json)。只用
\(\|H^{-1/2}T_n\|_\gamma\le N_n\)，不假设它与 W 正交。因 \(\deg g\le4\)，有 \(\langle g,T\rangle=0\)。以下暂不含一至五阶另付的微小误差。

对任意实参数 \(v,l,t,s,\tau\)，其中 \(\tau\ne0\)，写
\[
 f=tg+s,\quad
 S=R+v\,1+l\Pi_N R+t\{R+[2(1-\eta)H-2b]\,(g-1)\}+sJ+\tau W .
\]
由 \(\langle e,R\rangle=Q(e,e)+k\langle e,De\rangle+\ell\langle e,He\rangle\)，先扣 \(Q(e-f,e-f)\ge0\)，用 \(\langle e,Lg\rangle=-\langle g,R\rangle,\ \gamma e=0\)，得
\[
\begin{aligned}
 \tau\langle e,W+T\rangle\le {}&
 \langle e,S-l\Pi_N R+\tau T\rangle
 -k\langle e,De\rangle-\ell\langle e,He\rangle\\
 &+ Q(f,f)-t\langle g,R\rangle .
\end{aligned}
\]
在所有非常数行取
\[
 Y_I^0=
 \begin{cases}
 \alpha\lambda_I S_I/d'_I,&\lambda_I>144,\\
 -l(\Pi_N R)_I,&0<\lambda_I<144,
 \end{cases}
 \qquad Y=Y^0+\tau T .
\]
置常数分量为零。由
\(-\ell\langle e,He\rangle\le-\langle e,Y\rangle+\|H^{-1/2}Y\|^2/(4\ell)\)，线性项剩余源 \(S-l\Pi_N R+\tau T-Y=D(D')^{-1}S\)。**未知 \(T\) 在所有 7959 个逆修补分量中精确消去。** 对剩余源使用[有符号逆不等式 (1)](../density_extra_freq/REPORT.md)，此处在该式中仍取原 \(D\)。高频处直接项的系数满足
\[
 \frac{d_I}{(d'_I)^2}
 +\frac1{\alpha\lambda_I}\left(\frac{\alpha\lambda_I}{d'_I}\right)^2
 =\frac1{d'_I}.
\]
把交叉只在同阶内用 Cauchy，得到
\[
\begin{aligned}
 c&=B^*(D')^{-1}S+2k B^*g,\\
 U_n&=\sum_{|I|=n,\lambda_I>144}
              \lambda_I S_I^2/(d'_I)^2
     +\frac{l^2}{\alpha^2}\sum_{|I|=n,I\in N}R_I^2/\lambda_I,\\
 4k\tau\big(\mu(W+T)-\langle g,W\rangle\big)
 &\le \langle S,(D')^{-1}S\rangle+c^\top M^{-1}c
      +4k\{Q(f,f)-t\langle g,R\rangle\}\\
 &\quad+\frac{l^2}{\alpha}\sum_{I\in N} R_I^2/\lambda_I
      +\sum_{n=6}^{10}\left(2|\tau|N_n\sqrt{U_n}
                  +\frac{\tau^2N_n^2}{\alpha}\right).                 \tag{1}
\end{aligned}
\]
这保留了 \(T\) 与 \(W\) 的未知交叉，并且同一份 \(\ell H\) 只付了一次。\(U_n\) 中的第二项来自低频对偶中心，遗漏它会低估低频带来的费用。

## 2　联合核验

[compact.py](compact.py) 对原残差的全部 847 个一至四阶轨道，按频率核对词数和平方。由旧生成元列的常数行得到 \(J\)。用有符号整数开方截到 \(10^{-24}\) 格，逐项加一格保护，计算 \(\langle g,W\rangle\) 及 \([2(1-\eta)H-2b]\,(g-1),J\) 与 \((D')^{-1}W\) 的直接交叉。前一项约 −.1492128552，另两项分别约 −.0175557734 与 .4494657813。\(R\) 交叉与其低频部分出自同一[频率表](../density_union/join.json)。\(A_0\) 和 \(Z\) 的交叉乘二，沿用[到达核](../density_spectrum/match.json)。高频、低频均按原符号。

[correction.py](correction.py) 依次对 \(R,1,\Pi_N R,t\) 方向、\(s\) 方向、\(A_0,Z_9,Z_{10}\) 共八个试解做精确矩阵乘，逐个检查残差与[逆修补](correction.json)内积矩阵的对称性。只有 \(R\) 列含 \(2k B^*g\)。选择系数 \(a=(1,v,l,t,s,\tau,\tau,\tau)\)，令 \(x=\sum a_i x_i\)，\(\epsilon\) 为各方向残差乘绝对系数之和加 \(A_0,Z\) 的总投影格误差。按[原矩阵](../density_high/exact.json)的正定余量 \(m_*\)，上端为 \((\sqrt{x^\top Mx}+\epsilon/\sqrt{m_*})^2\)。

[charge.py](charge.py) 以频率整数 \(500\lambda=1487n+4500\sum |i|^2\) 还原次数，因 \(1487\) 在模 4500 下可逆且 \(n\le14\)。六至八阶正频上 \(S=(1+t)R+\tau A_0\)，九、十阶为 \(\tau(A_0+Z)\)。频率求和保留上述全部交叉。沿用[逐路径的二进制外包](../density_spectrum/REPORT.md)，若 \(\sum_j|\Delta Z_j^2|/\lambda_j\le E\)，则 \(U_n\) 中该部分的额外误差至多
\(\tau^2 E\max_{\lambda_j>144}\lambda_j^2/(d'_j)^2\)。
该保护与直接平方使用相同原始误差，均按绝对值计费。所有参数为 \(10^{-12}\) 格上的固定有理数，浮点优化只生成候选。下端取 \(\tau<0\)，上端取 \(\tau>0\)。

|阶数|负一阶范上端|下端本阶增量费用|上端本阶增量费用|
|---|---:|---:|---:|
|6|.054267|.059544|.053187|
|7|.038568|.054050|.048710|
|8|.040185|.033721|.034060|
|9|.026452|.037396|.037502|
|10|.033771|.044341|.044467|
|联合| |.229050|.217924|

[audit.py](audit.py) 独立按频率逐项使用标量公式，采用不同的余量证明。对 \(n\) 留出 \(k\delta_nH\)，\(0<\delta_n<\alpha\)。同一 \(Y^0\) 在剩余 \(\alpha-\delta_n\) 下的费用增加 \(\alpha\delta_n U_n/(\alpha-\delta_n)\)，另用保留部分支付 \(\tau^2 N_n^2/\delta_n\)。取 \(\delta_n\) 为
\(\alpha|\tau|N_n/(\alpha\sqrt{U_n}+|\tau|N_n)\) 向下至 \(10^{-15}\) 格，逐次验证范围。将八方向交叉直接相加，计算各阶余量而不依赖已合并的小矩阵。[独立双侧结果](audit.json)与主公式差小于 \(1.4\times10^{-12}\)。数值微差主要来自交叉符号合并后再付保护。

由 (1)，单位仍取微单位，
\[
 -4.309255429\le\mu(W+T)\le3.717082073.
\]
再加[合并常数](../density_cycle/lower.json)约 −6.85990544，另付一次一至五阶剩余 \(4.56\,10^{-13}\)、原谱振幅误差 \(1.81\,10^{-12}\) 和[剩余传播](../density_current_delta/account2.json) 1.234639，得总增量在 \([-12.403800,-1.908185]\)。据[原基线](../density_peak/account.py)先撤回被替换的六零槽动态上端，再加总增量得到页首表。

## 3　边界及复算

没有新抽样或同类物理轨迹，抽样风险沿用原条件。这里的级数截断仅针对所列分量，少于五个普通零模槽的曝光内分时历史未付。初态仍用真实连续不变律，实际准备差未付。观测时距并非离散模拟步长，连续至离散差未付。未访问确认数据，未重开 Phase 03，Gate D 未通过。

根目录执行下列后两条即可核验回执和价格。前两条分别读取 [density_union](../density_union/REPORT.md) 中的原残差目录和 144 带目录。沿用上游整数矩阵、定点源及误差前提，不需要再次生成轨迹。所有脚本默认比对，--write 只写入不存在的目标。

~~~powershell
python -B -X utf8 goal03_dynamic/density_fenchel/compact.py $diagnostic
python -B -X utf8 goal03_dynamic/density_fenchel/correction.py $band
python -B -X utf8 goal03_dynamic/density_fenchel/charge.py
python -B -X utf8 goal03_dynamic/density_fenchel/audit.py
~~~
