# 真实混合流的无奇异 resolvent：即使全场 parity density 饱和也严格稳定
继 actual stationary weighted projection，继续同一真实相互作用有限驱动，固定原观察，无新增采集。令 P=P_sol^(ρ_s) 是真 even stationary measure 的普通 L² weighted solenoidal projection，h_s=log(ρ_s/μ0)，d∈(−1,1)，Vs,Va 真实偶、奇 flux。先前严格
 Vs=dVa−(1−d²)∇w, w=h_s+½log(1−d²),
 ∇h_s=d b1−Vs.
虽然 weighted identity 可精确关联 p×J，但 1/(1−d²) 的全场 norm 可能因 UV parity saturation 在 R 增大时爆炸。以下消掉这类权重，给新的 exact stable physical projector。

## 1. 无权重奇异的等式与谱界
展开实际梯度
 Vs=dVa−∇h_s+d²∇h_s+d∇d.
最后与第二项都是梯度，P 直接消掉；Vs 本身在 P 的 range。因此
 Vs=P(dVa+d²∇h_s)=P(dVa+d³ b1−d²Vs).
定义 H_sol=P L²(ρ_s) 与 K=P M_(d²) P（M 为乘法）：
 **(I+K) Vs=P(dVa+d³ b1).**
K 是真实 selfadjoint positive contraction，因为任意 solenoidal F 的 〈F,KF〉=Eρs d²|F|²∈[0,||F||²]。故 I+K 的谱在[1,2]，**逆始终存在且 ||(I+K)^−1||≤1**，没有 d→±1 的 singularity，且不需要任何 R-uniform stationary density ratio 界。

对实际 original camera 的任何 detector vector lift W，exact pairing
 **Eρs Vs·W=Eρs (dVa+d³b1)·(I+K)^−1 P W.**
此为真实 full coupling，不是假设 Va 是裸主动源；d³b1 是 exact residual，不得未经物理匹配即删除。固定 R 由真实四次尾、Fisher 界使各项 L² 合格。若 d 的**相关投影**处于小的 coarse parity scaling 而全场 d 仍可接近±1，仍可使用这个无奇异算符；不能以 bare 全场 d³ 为高阶 RG theorem（composite mixing 可反馈）。

## 2. 有显式 uniform 几何截断误差的数学工具
在 H_sol 上令 B=(I−2K)/3，它的谱在[−1/3,1/3]，因此
 (I+K)^−1=(2/3)Σ_(n≥0) B^n .
截断至 n=m，operator norm error ≤3^{−(m+1)}（等号上界由几何级数）。于是 frozen W 的配对截断误差
 ≤3^{−(m+1)} ||dVa+d³b1||_(ρ_s) ||P W||_(ρ_s).
这个 iteration 不等待真实 reverse score，不用 endpoint |d|<constant，也不将未知 physical matching 偷换成全场弱驱动。对实际数值运行仍须求真 ordinary Hodge P、实际 d·/d³· 的 signed moments；其余项可尝试上轮 calibrated moment dual。这里给的是 stable exact algebraic iteration，不声称已完成这些算符求积或可借有限阶逼近宣称 critical scaling。

## 3. 与真实 fixed-lag、独立 Wilson p 的关系
短帧距 A 的 exact coefficient 可在原 detector test space 用上面的 stable pairing，不依赖 weighted Va/a_w 的全场上界。B 的 odd coefficient 仍由原相机的 Eρs Va·W_B。这是两条互补表达：weighted identity 只含真实 d×Va 但 projector measure 可病态；unweighted resolvent 谱 uniformly well-conditioned，却显式出现 cubic d³b1。要证明 θ_A−θ_B=2(Δ_E−Δσ)，须独立定 p_R、控制在真实 A tests 上的 d³项及 K-induced projection mixing，并保留真实传播 remainder。不能把 factor 1/3 误作 physical scale exponent 或将 full field norm 相等误当 camera scaling。Gate D NOT PASS。
