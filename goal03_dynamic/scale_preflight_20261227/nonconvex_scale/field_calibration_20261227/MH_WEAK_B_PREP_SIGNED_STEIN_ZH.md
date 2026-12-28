# 准备项：真实 Gibbs 零模 Stein 控制

对于冻结前置 h_trial（48/52/56/60 均值）和完整立方对称 F_trial，不能仅靠数学 QMC 的有符号均值声称严格配对，更不能删去真实传播/准备残差。先把两者从 ν_1.7 的标准化 Fourier Wick 多项式转换到任意 ν_c，采用 covariance-difference 内部 disjoint pairings：
旧 Wick = Σ[每个配对 (新方差/旧方差−1)]×新 Wick（未配对腿另乘 sqrt(方差比)）。这没有更换真实 μ。源 h1 仅零模，h3约1178项，F trial≤5阶63162项。

ν1.8 下 h L2=.235463，F L2=.000033510，源零模线性 h1 coefficient .223743。精确 Fourier 共源交叉配对所有项（除 H3×F5 的 no-cross 用 charge-block diagonal 上界），普通有符号均值约2.71348e−7，乘积 SD 上界显示1.16096e−5；由新 CV .350956 给 μ 配对下界−3.80312e−6。仍太大。

## 不估计真实 h，而是利用精确 Gibbs IBP 控制零模波动
真实 Gibbs 的零模导数 G_0=x_0+Π(x³)_0/6。对任意固定参考多项式 F，有 Eμ[∂_{x0}F−G_0 F]=0，故可以添加任意实系数 k 的上述项，不改变真实 μ 配对。设当前 ν_c 方差 s，M=Σs，λ=1+M/2；G_0=λx_0+:x³:_0/6（Wick 相对于当前 ν_c）。h1=a x_0/√s0，选择 k=a/(λ√s0)，得到严格恒等式
```
Eμ h F = Eμ[(h−kG0)F + k ∂_{x0}F].
```
此系数仅消去高方差线性零模，绝非重定义物理见证。h_eff由原 h3 减去精确三次卷积 :x³:_0，导数另计入相同 chaos。相同有符号 Fourier 乘积/charge-block covariance 算法，并在比较源 c=1.8/2.3/2.5 各应用已证 CV。结果（冻结试探系数的 IEEE 守卫重放，仍要完成精确系数 construction 及代理误差闭合）：
- c1.8 h_eff L2 .0602097 vs .235463；高方差消去约4倍；导数 offset norm3.18949e−6；Gaussian mean−6.14932e−8，product SD upper4.14306e−6，实际 μ 下界显示−1.51553e−6。
- c2.3 λ2.720962，h_eff .0578642，μ 下界显示−1.09131e−6。
- c2.5 λ2.692266，h_eff .05706865，μ 下界显示−1.07901e−6，较未控制下界缩小约3.5倍。

取最好的物理期望下界合法（同真实 μ），但其精确系数/舍入 guard 应单独验证；h_trial 与真实 h、F_trial 与真实 F 之间的 δh,F_err 双残差仍分别未付。无需为了此局部结论追加物理数据。

一个备选方法是加入实际可观测 cubic endpoint coboundary，以减小 F 的准备负担；但当前 full orbit F 对冻结 B camera 自身 cubic 的投影很小：参考 norm3.43471e−5→剩余3.41647e−5，且 endpoint 引入额外准备差。暂不采用，保留为负结果。原始五帧 KL 和 Gate D 未更新。
