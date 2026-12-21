# 把稳态密度的一次权和平方权联系起来

**曲率、六零模历史、常数及 92 个同刻投影的合计下端，在原 359 检验下升至 \(2.69946567\times10^{-6}\)。** 这次不必增加三个补充检验。单位为原 A 读出均值除以帧距平方。未计的同刻和动态部分仍可能改变符号。

## 从概率流分解得到第一条界

沿用[全场形式界](../density_gauge/PROOF.md)与[截点 133](../density_band/REPORT.md)。记 \(\gamma\) 为固定高斯，\(H\) 为其正 OU 算子，\(r=d\mu/d\gamma,\ Z=\gamma r^2,\ \mathcal E=\gamma|\nabla r|^2\)。相对漂移为 \(D=B+QY\)，高斯势 \(V=\delta_\gamma D/2\)。取
\[
 \eta=1.36522958/2,\quad b=(1-\eta)127.594439232931036,\qquad
 \mathfrak q(f,g)=\langle f,(b+\eta H-V)g\rangle_\gamma.
\]
[同一个辅助场](../density_resolve/PROOF.md)使 \(\mathfrak q\) 在任意多项式及 r 张成的空间上半正定。分部给 \(\gamma V=0\) 以及 \(\gamma V r^2=\mathcal E\)。故
\[
 \mathfrak q(1,1)=b,\quad \mathfrak q(1,r)=b-\mu V,\quad
 \mathfrak q(r,r)=bZ-(1-\eta)\mathcal E.
\]
若已知 \(\mu V\le v_*<b\)，考虑 \(r-t\) 并取 \(t=1-v_*/b>0\)，得到
\[
 \boxed{\quad
  \mathcal E \le \frac{1.02\,b-b(1-v_*/b)^2}{1-\eta-b/133}.\quad}
\]
这里相对密度的一次权只进入交叉项。直接把 \(\mu V\) 上界套在 \(r^2\gamma/Z\) 上不成立。

对真实概率流速度 \(v=B-\nabla\log\mu\)，正交性给 \(2\mu V=\mu|D|^2-\mu|v|^2\)。[全场卷积](../density_score_bound/PROOF.md)先用同一个 Stein 位移，在全部 123 方向上保留高斯力与位移修正的交叉，给 \(\mu|D|^2\le12.258742\)。加入已有速度平方下端 .99457071053353，可得 \(\mu V\le5.632086\)。[直接回执](checked.json)也列出完全不用速度下界和去掉交叉的价格。

## 使用真实生成元更强的方向

以 \(g=1+u\) 替换常数。将 \(2H^{-1}V\) 的各 Wick 次数分开，分别取最多三种 H 的幂。对相同十个方向再取 \(\psi\)，在
\[
 P=(b+\eta H-V)g+L\psi,\quad
 a=\gamma P,\quad p^2=\operatorname{Var}_\gamma P,\quad d=\mathfrak q(g,g)
\]
中保留 \(\mu L\psi=0\) 的完整校正。由 \(\mathfrak q(g,r)=\mu P\) 及 Cauchy，
\[
 b\cdot1.02-(1-\eta-b/133)\mathcal E
 \ \ge\ \frac{(a-p\sqrt{.02+\mathcal E/133})_+^2}{d}.
\]
[有向 Wick 图和根的核验](../density_resolve/PROOF.md)给 \(\mathcal E\le542.245455981484402,\ Z\le5.097033503620184\)。这一行只用原生成元和确定性不等式，免去第一条界的物理力与速度二矩输入。后续曲率与历史仍使用原条件证据。

|输入|能量上端|原 359 下端|补充 72 下端|
|---|---:|---:|---:|
|只用未平移形式|3202.159|−2.148048|.363563|
|力的三角上界|1271.436|.898681|3.410293|
|保留力的交叉|941.190|1.623356|4.134967|
|再扣速度二矩|875.286|1.782546|4.294157|
|十个方向与真实稳态校正|542.246|**2.699465**|**5.211076**|

右两列均为 \(10^{-6}\) 单位。各行在同一目标上比较，不能相加。最后一行[全部四组价格](combined.json)还包括补充 135 的 3.715856 和 151 的 3.316113。补充价格仍按[三项总风险](../signed_caps/REPORT.md)计入。原 359 行与 B 和早期比较合计的条件失准上端 .01603135127514。没有新抽样。截断仍欠均匀槽至多两个的其他同刻项及 \(J_{\rm dyn}-J_6\)。初态、步长各自沿用[旧表](../b_support/latest.json)，未将连续稳态与原始离散启动互换。三维指数、原 A 信号和 Gate D 未定。

仓库根目录运行 python -B -X utf8 goal03_dynamic/density_center/verify.py --full。快速版复算两条界、控制向量与全部预算，完整版重算有向图。前置谱矩阵另按 [density_band](../density_band/REPORT.md) 完整复算。
