# 原五帧预算内的混合暂态多时距滤波：精确四阶谱余项

目的：若单一 h=.004 的符号难以认证，并不必另采更短时距。原五帧内已有 h,2h,3h,4h 四种跨时距离。可选同一个 fixed polynomial/characteristic test 的四 lag 有号组合；这是纯数学分析，不改变观测数、物理帧距、噪声或确认集。此页只有结构判据，数值高阶余项仍未付款。

设真实被动 L0=−A0，自伴；J 为弱无散电流生成元的反自伴部分。某两函数的弱 direction skew
 D(t)=2∫₀ᵗ K(P_{t-s} f,P_s h) ds，
K(f,h)=〈f,Jh〉。混合 readout p 的情形用两项 f',h 与 f,h' 加和。正规化 R(t)=D(t)/t。R(0)=2K(f,h) 已有 R5 controlled mixed 的严格非零区间。

## 1. 精确四阶滤波核

在 R(t) 的双谱配对意义下，
 R(t)=2∫₀¹ K(exp[−t(1−s)A0]f,exp[−tsA0]h) ds。
令
  T_h = 4R(h)−6R(2h)+4R(3h)−R(4h)。
因为 1−4e^(−x)+6e^(−2x)−4e^(−3x)+e^(−4x)=(1−e^(−x))⁴，
  R(0)−T_h=2∫₀¹ [K applied to (I−P_{(1−s)h}⊗P_{sh})^4(f⊗h)] ds。
这是 exact signed spectral filter，无需形式 Taylor 的统一交换。若存在可积有号双谱 measure dν，等价余项 = ∫ 2(1−e^(−h[(1−s)λ+sμ]))⁴ dν d s，kernel 非负但 measure 有号，不能只从静态 sign 宣称其小。

若得到 |R(0)−T_h|<|R(0)| 的真实总体界，则四个原时距中至少一个原 A mixed witness 非零，或选 T_h 本身为有号统计量。在同五帧电影上，任何一个 h、2h、3h、4h 的真实非零 direction contrast 已足以给 KL 下界。此时不用严格证明第一个 .004 跨距本身非零。有限帧 witness 的多时距线性系数须规范化并支付方差，不能以此声称得到更多物理观测数。

中心频率 α≥0 可在冻结 Gaussian source geometry 中**预先**给定（不按真实 interacting 结果选择），代以 e^(α t)R(t)。滤波 remainder (1−e^(−h[(1−s)λ+sμ−α]))⁴，对 dominant rates 附近有四阶 suppression；负 shifted frequency 端有 e^(h α) 有界放大。低阶 2/3-point 版本可在算力限制下使用。既有 Gaussian source cross filtered lag 是更低阶的专门形式，这里给 true semigroup 通用多时距恒等式。

## 2. 不要求总双谱变差存在的可认证算子形式

对于 bounded graph bilinear K、固定 s，设 P=P_(1−s)h，Q=P_sh。两项交换：
 I−P⊗Q=(I−P)⊗I + P⊗(I−Q)。
四次展开成 5 项
 Σ_{k=0}^4 C(4,k) (I−P)^k P^(4−k) f ⊗ (I−Q)^(4−k) h。
对每项 K，可通过真实 reversible Markov contraction 和 exact generator powers：
 ||(I−P_t)^k f||_q ≤ t^k ||A0^k f||_q，
或谱定理较低阶 graph norm 权重，结合 B 的实际局部范数和真 gradient transport（HessU≥r）得到可认证 remainder。若使用 α shift，可相应因子化 e^{α(1−s)h}P 和 e^{α s h}Q，按位移后的 generator powers 控制。对 high Fourier Wick 卷积可用正在发展的 charge-block/Hölder，不能把 Gaussian derivative norms 当真实 μ 界。

原 controlled R5 static mixed half R(0)/2≈−2.4e−4，最小严格 margin 1.6276e−4。现有 OU trial first lag 已有 signed interval，剩余真实传播费尚未封闭；因此该多 lag filter 作为另一精确可证伪的数学路径，不是假定高阶余项足够小或宣称已经通过。若高频矩导致四阶 bound 膨胀，停止该路线，不增加物理采样或篡改 protocol。
