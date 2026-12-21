# 两次漂移差中的回溯一形式

这里只处理[旋度分解](../gauge/PROOF.md)中的 **正** $\iota_D H_1$，方向取有限曝光减原点。它与有限传播余项 E 及 $-\iota_D\delta_0J$ 相加后才是新的流速配对。本项未作立方群平均、取实部或剔除恰当微分。结果保留每个梯度槽，供三项先按方向相加。

## 1　最高两层为何只需无收缩部分

用 $y=X-.824e_0$，$q_i=2.974+9|i|^2$，比较高斯的 Wick 基。总腿数包含微分腿；一形式有 n 条腿表示其系数是 $n-1$ 阶 Wick 单项。定义
$$
 A'=\alpha^{[1]}+\iota_D\widetilde H,\qquad
 H_1=\mathrm d R_0^{(1)}A',\qquad
 \widetilde H=-H_{\rm trial}.
$$
原一形式有四腿。漂移差作用一次至多增加两腿，$\mathrm d$ 保持总腿数，$R_0^{(1)}$ 只按 Wick 本征值取逆。再取 $\iota_D$ 至多到八腿。任一 Wick 配对都减少两腿，因此在八、七腿两层：

* 八腿只来自两次三次力替换。
* 七腿只来自一次二次力、一次三次力的两种顺序。
* 任意内部或跨块的 Wick 配对，包括传播中 OU 产生的低阶，都不可能回到这两层。

故可把每一乘法暂写成未缩并的 Wick 多重集拼接。记 $D_i^{[r]}$ 为第 r 阶力，所需两式对零输出也成立：
$$
 D_i^{[2]}=\sum_{p+s=i}(-.18 p\cdot s-.824/2):y_p y_s:,\qquad
 D_i^{[3]}=-\tfrac16\sum_{p+s+t=i}:y_p y_s y_t: .
$$
所有输入和输出均限于原半径三球。求和有序。程序枚举多重集时补回排列重数，三次力系数按三同、两同、互异分别为 $-1/6,-1/2,-1$。指定至少 z 个零时，先放 z 个零，再枚举有序化的其余腿，每个合格多重集唯一产生。排列重数对**整个**多重集计算。

## 2　有限减原点的符号与梯度槽

沿用[完整一次展开](../triangle2/STATIC.md)的六个有序项 $(E_0,G,J,w)$。这里 $E_0,G,J$ 均为 Wick 动量多重集，$M=G+J$，$e=Q(E_0), m=Q(M),j=Q(J)$，$Q(T)=\sum_{i\in T} q_i$。记 $\Delta(L;R)$ 为 [finite.py](../triangle2/finite.py) 的 temporal 对应两臂卷积的有限值减原点，已合并原 $W_{uv}$。对单次有标签替换得到的新多重集 T，替换标量系数为 v。进入 $R_0^{(1)}A'$ 的三个传播项为

| 替换处 | 一形式，省略 Wick 符号 | 所乘系数 |
|---|---|---|
| $E_0$ | $M\,\mathrm dT$ | $wv\,\Delta((e,m,Q(T));(j))/(m+Q(T))$ |
| $M$ | $T\,\mathrm dE_0$ | $wv\,\Delta((e,m,Q(T));(j))/(e+Q(T))$ |
| $J$ | $(G+T)\,\mathrm dE_0$ | $wv\,\Delta((e,Q(G+T));(j,Q(T)))/(e+Q(G+T))$ |

每个分母是替换后包含微分腿的完整速率和。对 [energy/trial.json](../energy/trial.json) 中 $x\,cd\,\mathrm da\wedge\mathrm dd$ 和 $y_{\rm trial}d^2\,\mathrm dc\wedge\mathrm da$ 两项，先反号得到 $\widetilde H$。对一个楔积 $\mathrm dy_i\wedge\mathrm dy_j$，内乘次序为 $D_i\,\mathrm dy_j-D_j\,\mathrm dy_i$。将标量腿拼接，除以含剩余梯度槽的总速率，得到第四项。这里以 a、c、d 代表原三条坐标腿。

对上面四类中任一 $M\,\mathrm dE$ 作外导数，逐个有标签地在 M 与 E 中选 i、j，方向为 $\mathrm dy_i\wedge\mathrm dy_j$。相同指标为零，交换两槽要反号。按全部腿的有序多重集和升序的两个微分指标合并 H₁。最后再次用 $D_i\,\mathrm dy_j-D_j\,\mathrm dy_i$。取出被替换的微分指标后，另外那条微分腿仍参与零腿计数。所有时间端点由旧有理卷积给出，每次乘法和取逆的合成系数按正负方向向外取整到 $10^{-32}$。

## 3　接口和检查

[check.py](check.py) 的 raw_terms(8,2) 及 raw_terms(7,1) 分别返回八腿至少两零、七腿至少一零。键为 (w,slot)，w 是含微分腿、按指标号升序重排的完整元组，slot 是微分腿的动量**指标号**，不是元组位置。值为一对 Fraction 型闭区间端点。编号与 [static_price.ball](../triangle2/static_price.py) 一致，零模为 61。两层各有 50403 个键，其中 7752 个的梯度槽为零模。这些键数包含相加后区间跨零的项。

在仓库根运行 python -B -X utf8 goal03_dynamic/return2/check.py，输出与 [checked.json](checked.json) 比较。每层 SHA-256 按键排序后逐行串联 w、slot、低端、高端，字段之间单空格，按 Python 元组和有理数的字符串形式，行末为 LF。另有以下检查。

1. $H_1$ 的 25344 个楔积键给出 $\mathrm dH_1$ 的 35086 个合并区间，全部包含零。
2. 将两个微分腿以 $(k_i-k_j)/25$ 替换成一条 $i+j$，球外置零。这是 $\langle\mathrm dB,H_1\rangle$ 的无配对部分。仅在此复核做轨道平均，对 [trial_QA](../triangle2/coefficients.json.gz) 的四、五阶全部 130 和 2451 个轨道，区间均相交，无额外非零轨道。这一步也检查有限与原点的相对符号。
3. 再次内乘 D 时，十腿至少五零、九腿至少四零各有 115 个合并区间，全部包含零，与 $\iota_D^2H_1=0$ 一致。一次 n 次力替换至多净增 $n-1$ 个零，因此前一层未选的低零次项不可能进入这些检查。

这些是高层系数的确定性恒等式及舍入复核。未将其当成完整 $\mu$ 二矩、有限相互作用的误差上端或 KL 证书。
