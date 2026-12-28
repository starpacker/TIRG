# 真实五帧短间隔 KL 系数的相机空间 Hodge 上界（score-free）
2026-12-28 上海。真实原相机读数、噪声不变。此页唯一数值试验使用已有许可静态无序全场样本；无新物理采集、无确定时间顺序、无确认集。它给上一轮 exact short-gap coefficient 的补充上界，而不是 .004 或 Gate D。

## 1. 相机空间 exact solenoidal projection
令 O=CX, D_C=CCᵀ（D=1），Y=O+N，N∼N(0,Γ/5)，q 为其真实 stationary density。设 B(Y)=E[Cb(X)|Y]、c(Y)=E[C v(X)|Y]。通过原 steady current divergence 与 Gaussian convolution，在真实 q 上
 c=B−D_C∇log q, div(q c)=0.
第一个严格来自 projected stationary score integration by parts（N independent），第二个来自测试函数 φ(CX+N) 的链式法则。故 c 在 L²(q,D_C^-1) 是 B 对 q-solenoidal vector fields 的正交投影 Π_q B，任何合格 scalar φ 可替换 B 为 B−D_C∇φ 而不改变 c。对实际正平滑 q，使用 compact approximation 后取 weighted Hilbert closure。真实 projected Fisher 与 drift moments 有限，因此相机 projected score 在梯度闭包内（截断 log q 可先控 energy）。不需要估计未知全场 steady score。

原每帧 detector Γ 与 D_C 并不成比例，不能误将 Π_q 在 Γ^-1 metric 称作 contraction。令 M=D_C^(1/2) Γ^-1 D_C^(1/2)，谱端点 m±，κ=(m++m−)^2/(4 m+m−)。对 Euclidean orthogonal projection P, x=Pz, <x,z>=||x||²，Cauchy in M 得 ||x||²≤||x||_(M^-1)||z||_M；Kantorovich（谱端点）给 ||x||_M² ||x||_(M^-1)²≤κ||x||⁴。因此
 ||Π_q z||_(q,Γ^-1)²≤κ ||z||_(q,Γ^-1)².
实际 frozen detector 各壳噪声给 κ=1.4105033383，不是粗条件数倍数。

由上轮真实 coefficient Ȋ=lim I(h)/h²=20||c||²_(q,Γ^-1)，对任意 fixed scalar φ：
 Ȋ ≤ 20κ E||Γ^-1/2 ( E[Cb|Y]−D_C∇φ(Y) )||²
   ≤ 20κ E||Γ^-1/2 ( Cb(X)−D_C∇φ(Y) )||².
第一条保留真正 hidden cancellation，第二条只是 Jensen。两式都是非微扰实际相机短时总体上包，任意试函数仅影响紧度。不要求 GH reference 为真。与上一轮 score-free vector lower 独立配合得到真实两侧 variational approach。

## 2. 既有静态数据：Jensen 上端仍严重过大
在真实相机 standardized coordinate 上，用 scalar 壳层半径平方、四次径向及相位闭环实虚部（A 四次、B 三次）组成平移不变的 potential，精确解析 Gaussian noise moments。只用另一个独立静态根拟合 residual least squares，freeze 后在另一根 fine/coarse 上评估。真实 drift 为未截断的 continuous generator。在原完整 orbit 下比较，不增加读出预算。

A fine-point 名义上端（不是严格置信上端）如下：
|R| 两个根上端 |去掉 ordinary drift 后的改进|
|---|---:|---:|
|3|55748.84、58563.40|282.28×、266.59×|
|4|93766.27、96231.76|168.61×、162.51×|
|5|170752.74、164793.77|91.45×、96.22×|

对照 B 的已冻结 odd current 名义下端 145.69–245.62。上端仍比 B 的下端高多数量级，不能得 A<B。大部分 ordinary drift 已被扣除；其余是 hidden conditional fluctuations（Jensen 无符号支付）以及 observable potential 的拟合残差，更换更复杂的 scalar basis 不会自动消掉真正隐藏的随机部分。此为明确负结果，说明关键是第一条中保留 signed conditional expectation，而非继续扩大静态拟合。真实非零 A/B 仍是上轮严格定性结论。实际 finite-step 样本不能认证当下总体残差。

复算 static_observer_hodge_upper.py / STATIC_OBSERVER_HODGE_UPPER.json。Gate D NOT PASS。
