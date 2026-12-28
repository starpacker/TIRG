# 严格单边正号证书：冻结 R3 原始离散 MH，B 三模弱响应（非 Gate D）

**结论限于原始 h=.001 的真实 MH 一步反对称配对 B−B* 在冻结、参考衰减的三模探针上的严格正号。** 原始 Gibbs、真实非线性 proposal、真实接受门及观测几何均未改变。不以 Gaussian 参考动力学代替物理；所有模型/状态误差逐项扣除。没有采集额外物理数据，没有开放确认集。

## 真正的一步门分解

沿用已经严格证明的原始等式 J/h=E[αT]+E[αC]+E[α 1_(ell<0) W f·grad_y ell]，各腿冻结 c 与参考 ζ 权重先合并后积分。接受静态项下界 0.0007009045714；交叉项绝对上界 0.0003610415149。剩余门导数恰需下界。设 a=α1_(ell<0)，actual T_t=W_t P_t，线性 Gaussian 参考 T_l=W_l P_l。这里 P_l 含原 local5 与 harmonic，以及 quintic 的 B1=3v_y y；实际 a 保留原物理非线性及门，不按参考重算。逐点
```
a T_t >= (T_l-|T_l|)/2 - |T_t-T_l|.
```
条件 Gaussian noise 相同，用于参考有符号均值；参考绝对值及差异由条件 Cauchy–Schwarz 和**相互独立的两次数学提议噪声**的 Gaussian L2 定价。这两个量不能互换。

ν 为 K+1.8 精度的比较 Gaussian，已证 CV(dμ/dν)≤.673353342。源条件均值 M(x)=E_eta T_l，精确 Wick 得 Eν M≥−3.358e−6；中心化 L2≤4.675e−6。这里 degree8 输出键已独立更正为每个源 Fourier ID 使用7bit（原9bit在8阶可能溢出64bit，不再使用旧结果）；重跑核验 14,733,768 contributions，修正后 degree8 variance 2.10699e−15，其他度数及0阶一致。参考独立噪声 product L2 ≤.000211432；r0度8部分按 charge-block tensor Gram 精确定价。于是
```
Eμ T_l >= Eν M - CV sqrt(Varν M)
Eμ |T_l| <= sqrt(1+CV²) ||W_l(x,η1) P_l(x,η2)||_2
```
给 reference gate contribution 保守下界约−1.30701e−4。

## 真实 T_t−T_l：无重复、无漏项

真实 W_t=W_l+W1+Wq；真实 P_t=P_ref+ΔP_local+Q_B3_ref+ΔQ_full。于是恰好分成 W1P_ref+WqP_ref+W_tΔP_local+W_tQ_B3_ref+W_tΔQ_full。各项 Gaussian L2 价格：
- W1×P_ref 12e−6（第一阶真实均值修正；完整 Fourier/Wick 收缩及 charge Gram，实际守卫上界11.0361e−6，最终向上留足8%以上；十进制三模权逐项精确核对 C++ long double 解析，72/72，raw 高/低 Fourier charge 严格为0）。
- 独立 native_compile 审计包56.52e−6：Wq×P_ref + W_t ΔP_local，唯 W_l×D5 一阶源均值单独列。结合总 Hermite 阶度正交；严谨覆盖 W0高阶、W1/Wq实际所有 local ΔP、W0 first η1/η2、D7。
- W_l×D5 0.683e−6：源均值 harmonic 与 η 收缩 degree5，整数精确配对；与 D7 或 η1/η2 不重复。
- 独立 fn_field 的 reference B3 三个 W 成分分别21.003390e−6、8.839457e−6、4.719187e−6；完整真实 quintic 位移含**全部**W分量20.912430e−6。逐项取上界，不使用代理报告中稍有舍入差异的四项合计。
- B1 系数的10^12分母有理化剩余1e−12（远大于实际可证的1e−14误差）。

这些已支付全部真实偏差，而非仅线性参考。归档包括 exact rational 配对、独立有向/IEEE守卫及原始样本零采购说明。向外 f64显示只在已严格定价的各项取保守十进制上界，最后 mpmath.iv50 汇总。最终数值读取 MH_WEAK_B_GATE_ONE_EDGE_FINAL.json。严格 J/h>0；此为论文可追溯的**局部非平衡选择规则的有限步数证明**，不是绝对或相对跨尺度指数。

## 后续

必须继续将此单边下界推广到真实 K 的四步传播、48步 prepared source 以及实际五帧反向差。当前参考衰减 ζ 不等于真实 K 的传播；此前四步有符号 dual 诊断仍有未严格控制的误差，不能把 J>0 宣称完整 I_B>0 或 Gate D。连续稳态原零外场单盒另有独立证明；离散启动 KL 主区间不变，独立共轭场静态校准不混用。
