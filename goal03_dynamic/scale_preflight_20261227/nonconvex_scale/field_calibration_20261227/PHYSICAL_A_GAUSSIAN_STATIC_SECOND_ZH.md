# 原裸物理 A 在 Gaussian 参考的二阶静态混合项：完整有限候选与符号式

范围：原 A 三复模式，原 calibrated g,H，Gaussian 被动参考（非实际 u>0 Gibbs），工程 K=9|k|²。依据 FROZEN_A_STATIC_MIXED_HODGE_IDENTITY_ZH.md 的 exact K_A^[2]=Eμ χ V·W_s。裸 β+H 的 Gaussian 真加权 Hodge 投影全部非零和零模 triads，χ=linear compensated field + neutral cubic；V 是真 Gaussian solenoidal quadratic。对每个 neutral quartet 2|2 partition，W=f∇h 的 Gaussian weighted gradient projection 在 exact Wick 基中除 Ω，计算 χ 与 V·W_s 的有号 Wick contractions。所有原 A 16 个 unordered neutral pair partitions 均保留，7 个非零。反向交换 f,h 则结果精确反号，全部通过。

最大 raw half-static |ε²| 项为 a+c=2b closure，a=(1,0,0), b=(1,1,0), c=(1,2,0)：
K2(f=X_a X_c,h=X_-b²)=+1.3799890704124617e−6，在 actual Gaussian reference m=2.90781458。
intermode radial b/a 9.9710560e−7；另一个 closure split 8.8833586e−7。全部非零的 H_eff 线性项均严格零；只有三元组势能 mixing 与流的配对。此结果有实际 interacting 证明的可行性指导，但不从 Gaussian 直接推断实际 Gibbs。

对最强 closure 独立用仅需要的局部 Wick contraction 作符号代数（任意 m>0）：
 K2=1296 g² (m⁴+150m³+7632m²+167400m+1329696) /
 [(m+9)(m+12)(m+18)(m+24)(m+36)(m+42)(m+45)(2m+45)]。
因此 Gaussian 裸物理静态二阶系数对任意正质量、非零驱动严格正。这是 ordinary g² nuisance 的明确有限尺度计算，**不是新的 RG 指数证据**。在真实 interacting M1，真正关心的是把该 bare coefficient 分离为不同的 effective Jp 和 J² 流及其实际 path projection；若 p 慢于 J，Jp 才可能控制 A 的独立指数。Source-only bounded characteristic tests 用于区分这两种，而 nonzero static coefficient 本身不足。

证明脚本 physical_A_gaussian_static_second.py，独立闭式 physical_A_gaussian_symbolic_closure.py；均未获取新物理数据或改变冻结相机。
