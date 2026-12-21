# 沿可见提议方向分开支付反向检验

原三模只响应一小部分提议力。对同一检验的条件鞅差，沿可见实高斯方向的部分可以用更低的平方代价付。在反向奇响应中只需补该方向的实际方差。以下使用 [后窗条件 Gram](../density_mh_prepcheck/PROOF.md) 的 (1)–(5) 及全套条件，保留真实 H(.55) 和原 T4 残差。结论限整部片固定一号、最终混号的受限支撑。

## 1　双权配方

用 [原可见项分解](../density_mh_visible/PROOF.md) 的 $P$ 表示逐时投影。第 $i$ 步在给定过去后，沿标准提议创新 $e_i\cdot\xi_i$ 投影，$e_i=V\theta_i/\|V\theta_i\|$，零时取零投影。这里 $V$ 仍是原相机六实坐标，$q_i=\|V\theta_i\|^2$。在包含拒绝提议的同一被动扩展中，令 $G_i$ 为检验的条件期望，$\Delta G_i=G_{i+1}-G_i$。取常数 $g_v\ge g_b>C$。将后窗 (4) 右端的鞅差预算改为
\[
 \|P\Delta G_i\|^2/g_v+\|(I-P)\Delta G_i\|^2/g_b .
\]
最末一次独立读出若显式揭示，完全属于补空间。对试探后窗项 $Z=Y+C_g+I$（此处用物理单位），试探首项和预制备仍按上一证书。在 (1) 中对 $P$ 与补空间分别配方，试探后窗的总收费由单个 $\beta^2$ 系数改为
\[
 a\|PZ\|^2+b\|(I-P)Z\|^2,\qquad
 a=\frac C{1-C/g_v},\quad b=\frac C{1-C/g_b}.                         \tag{6}
\]
若采用微量单位，(6) 再乘 $10^6$。沿时间求和时鞅差两两正交，因此同一 P 同时应用于总向量和每个条件增量，不需要假设每步均摊。

## 2　反向行 Gram 的改动

只改变 [上一证明](../density_mh_prepcheck/PROOF.md) (3) 中的第二输入权。以单步高斯似然半和为 $L_e$，半差为 $L_o$，
\[
 E_i[(L_e-1)e_i\cdot\xi_i]=0,\qquad E_i[L_o e_i\cdot\xi_i]=\sqrt{q_i}.
\]
所以后窗 (4) 的分母在 e 行不动，在 o 行**只增加** $(g_v-g_b)q_i$。这一步必须使用包括被拒提议的创新，不能把接收支概率另乘在 $q_i$ 上。

取该行固定 $v>0$，记 $s=(D\wedge.55)/32$，$c=k/3200$。若普通分母为 $w(s)=A\cosh s+B\sinh s-\delta$，新分母参考值为 $y=w(c)+(g_v-g_b)v$。在 o 行
\[
 \left(\frac1y-\frac1{w(s)+(g_v-g_b)q_i}\right)_+
 \le\frac{(A\sinh(.55/32)+B\cosh(.55/32))(D-k/100)_+/32
             +(g_v-g_b)(q_i-v)_+}{y^2}.
\]
若实际分母小则左边为零，退化行按零输出处理。程序在全部其他行也用最大分子导数，避免跨越抵消点。乘上一证书的平方响应上端并除 4 再逐时合计，前窗均值扣减不变。于是新增费用只需原 Gibbs 下可见力平方的正部。

### 由四个旧矩给出正部上界

沿 [可见力高斯图](../density_mh_visible/exact.py)，$0\le q_i\le q_i^{\rm raw}$，对精度 $Q+.6$ 的高斯 $\gamma$ 已有 $m_j=E_\gamma x^j,\ x=10^4 q_i^{\rm raw},\ j=1,\ldots,4$ 的精确分数。相机 A、B 分开计算，再取上端较大者。取
\[
 A=\frac{m_3-m_1m_2}{m_2-m_1^2},\quad B=A m_1-m_2,\quad p(x)=x^2-Ax+B.
\]
它与一次、常数正交，因此 $E p(x)^2=m_4-A m_3+B m_2$。令 $t=10^4 v$，逐阈值严格检查 $t>A/2,p(t)>0$，再取满足 $w>t$ 且 $p(w)\ge2p'(w)(w-t)$ 的有理数 $w$。在 $x\ge t$，$p^2$ 凸且在 w 的切线不低于 $2p(w)p'(w)(x-t)$；在 $x<t$ 用非负性。用 $d\pi/d\gamma<2.74$，
\[
 E_\pi(q_i-v)_+\le\frac{2.74(m_4-A m_3+B m_2)}{10^4\,2p(w)p'(w)}.
\]
这里的 2.74 来自 $e^{.54}/.62632568$ 的准确上界，不采用已先放宽的 1.717 作分子。稀有事件的两项超额不要求独立。

## 3　同时支付实际可见项、门和继承速度

按原价格 $L,R,G,T$ 分别包住
$\|PY\|^2,\|(I-P)Y\|^2,\|C_g\|^2,\|PC_g\|^2$，$T\leftarrow\min(T,G)$。继承项须在同一实际使用范围满足 $\|I\|^2+\kappa\|PI\|^2\le B$，其余项另付。权重不改变继承约束本身。对投到 P 的二范平方为 $u$ 的任意单位测试，设 $x=au,y=b(1-u)$。则 (6) 的根号至多为 $0\le u\le1$ 上
\[
 \sqrt{Lx}+\sqrt{Ry}+\sqrt{B(x/(1+\kappa)+y)}
 +\begin{cases}
 \sqrt{G(x+y)}&Gx\le T(x+y),\\
 \sqrt{Tx}+\sqrt{(G-T)y}&Gx>T(x+y)
 \end{cases}
\]
的最大值。证明是对 $(\sqrt a P+\sqrt b(I-P))Z$ 的支撑函数逐项 Cauchy，门项在二维球上另截第一坐标。按 $u=bT/(a(G-T)+bT)$ 分段复用 [line](../density_mh_visible/support.py) 的有理正切上界，浮点只负责选切点。$a,b$ 先上舍后使用，原平方和对两权单调。

默认仿射初值。为了兼容非仿射接口，若选择未平移试探，首项平方用刻意宽松的 $12000$ 微量上包。由 [原静态偶矩](../../goal03r4_next/tangent_source/PROOF.md) 有 $E_\pi w_e^2\le.999746$，而归一化误差 $|E_\pi w_e-1|\le\sqrt{48(.697628544)}/1000<.006$ 由总源预算望远镜得到，故方差小于 .012。该分支不能与仿射历史上端交叉使用。

## 4　接口与复算

~~~python
from fractions import Fraction
import runpy
price = runpy.run_path("goal03_dynamic/density_mh_prepmodes/cost.py")["price"]
bound = price(Fraction(".0001751"), Fraction(4), "B", affine=True)
~~~

返回有理数，以 nat 为单位，已经包含原对偶的 $1/(1-e^{-1.37})$、全部制备源与 (6)。按同一证书仍需加 $K T_*$，包括真实驱动到 H(.55)、试探开关、继承例外等已剥离的零总质量费用。只有合并前提一致时，才可与先前单权上端取小。B 的固定符号恢复、受限支撑到 KL 的方向尾等另付。

[价格](prices.json) 每行的 g 参数以百分之一为单位，projection、complement 为物理平方权，affine_micro 和 plain_micro 为选用首项后的常数微量。以 $B=.0001751,\kappa=4$ 为例，A、B 的上端分别为 .000586201894362558474 和 .000586207379427163509，另加 $K T_*$。此处的 B 输入只作接口示例，不能替代实测上端。

~~~text
python -B -X utf8 goal03_dynamic/density_mh_prepmodes/cost.py
python -B -X utf8 goal03_dynamic/density_mh_prepmodes/design.py --save
~~~

第一条用有理尾界和 48 位区间反向重算所有行。第二条可选，只重建定价参数并检查与存档一致，不参与认证。沿用原上游的辅助抽样事件、数值保护及外部费用，没有新的统计事件。只适用于原 Gibbs 启动的 48+16 步离散核，步长 .001，未给出连续稳态偏差，也不能据此重开或通过 Gate D。
