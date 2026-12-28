# 真 parity 状态 density log-ratio 的 Fisher 能量：只支付实际梯度 Hodge 分量
原真实有限驱动，ρ_s=(ρ+ +ρ−)/2，d=(ρ+−ρ−)/(ρ+ +ρ−)，a=ρ_s/μ0, c=a d；b1 为 physical odd drift 含实际 g,H。旧观测协议不变、不新采。此页不利用弱展开或任何 Gaussian steady state。

真实偶/奇 flux 的精确定义给
 ∇a=c b1−a V_s, ∇c=a b1−a V_a,
故
 **∇d=(1−d²)b1+d V_s−V_a.**
V_s,V_a 对真实 ρ_s 都无散。将上式与 f(d)∇d 在 ρ_s 下配对，对任意非负 bounded f，两项 V_s,V_a 完全消掉，因为 d f(d)∇d 和 f(d)∇d 都是 scalar gradient。于是
 **Eρs f(d)|∇d|²=Eρs f(d)(1−d²) b1·∇d.**
进一步将右侧 b1 替换为 G=P_grad^(ρ_s)b1（对 ρ_s 真 weighted gradient Hodge），因 f(d)(1−d²)∇d 同样 gradient。真实 b1/flux 和 ∇d 的 L² 有限由已得 finite-R polynomial moments＋Fisher；f bounded 可通过 compact localization/chain rule。

Cauchy–Schwarz gives for any such f
 Eρs f(d)|∇d|² ≤ Eρs f(d)(1−d²)² |G|².
取 f_n=min(n,(1−d²)^−2)，单调收敛得到 nonperturbative, 无需任何 density ratio bounded away from 1：
 **Eρs |∇atanh d|² ≤ ||P_grad^(ρ_s)b1||²_(ρ_s)**.
同样 f_n=min(n,(1−d²)^−1)，
 Eρs |∇d|²/(1−d²) ≤ Eρs (1−d²)|G|²,
 f=1 给 E|∇d|²≤E(1−d²)²|G|².
其中 atanh d=(logρ+−logρ−)/2，是真 stationary parity log likelihood 的 Fisher，非手工 energy proxy。

意义：mixed Hodge identity V_s=δ_ρs(d B_ref)+P_sol^(ρ_s)(d q−B_ref∇d), 当 b1=δ_ρs B_ref+q 时，上式直接给 ∇d energy ≤ E|q|²（gradient projection 不含 δ B_ref）。任何更好的真 solenoidal approximation 都改善 log-ratio 上界。均匀 H 若与实际 q 准确校准抵消可以减少 G，而不能只将 H 的绝对值误作 physical p。需实际 signed calibrated q projection 的 uniform scale，这一步尚未付款。

新 actual radial exp tail 配合 polynomial local score bounds，可进一步将 Z-weighted ∇d² 的 tail 切除到指数小，而不使用 Cauchy 将所需 p 指数减半；低频与 true gradient projection scaling 仍是核心待证。上述定理只支付 parity Fisher 的有限尺度严格能量，不证明临界 p、原 fixed-gap KL 或 Gate D PASS。
