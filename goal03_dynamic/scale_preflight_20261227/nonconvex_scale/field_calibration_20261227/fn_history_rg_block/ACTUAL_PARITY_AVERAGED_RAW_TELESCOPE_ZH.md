# 实际五帧奇偶望远镜：消去 odd diagonal 和真实全阶 J×asymmetry 公式

同一原冻结连续物理、固定 g、A 相机 R 偶、五帧 .004、同 detector。仅数学，零新增物理采样。沿用 ACTUAL_PARITY_CHANNEL_REACHABILITY_ZH.md 的真实 `rho_s,d,s,V_s,V_a`，s=√(1−d²)。以下不是已证 RG 幂律。

## A. 正交双通道：两种合法倒序的平均

设 B0=s b1, A0=∇d/s, W=B0−A0=(V_a−dV_s)/s，L 为真实 joint sign generator 在正交基 (1,ζ) 的 block。D0=L−L*，DJ=L−J L*J。以同一实际正向左右链 U,V 定义累计于四 gap 的 e0=<V_s,U0∇V0−V0∇U0>；e_w=2<w,U1∇V0−V1∇U0>；eopp=<Vopp,U1∇V1−V1∇U1>，内积在真实 ρ_s，均含每 gap dt。因每个 detector scalar multiplier 与 J commute、两端 e0=(1,0) 固定，D0 用 U,DJ 用 JU，两者恰为相同原 A 电影的正倒差 Δ。D0_10=2 W·∇、D0_01=−D0_10*，DJ_10=2 A0·∇、DJ_01=DJ_10*，所以 Δ=e0+e_W+eopp=e0−e_A0−eopp。平均得到
 Δ=e0+(1/2)e_(B0−2A0),   eopp=−(1/2)e_B0.
独立检验：同一个 gap 的 U(s)=P_(h−s)U(h)、V(s)=P_sV(0)（实际向前传播，只是左时间变量倒置），
 ∂_s <U1,V1> = (1/2)e_B0(s)+eopp(s).
标量观测乘子在共同切口可移至另一侧，全部 gap 端点严格 telescope，外端奇分量零。

继而把 odd variables 还原 q=u1/s=(f+−f−)/2，连接 D1=∇+d∇d/s² 的 skew bracket 和普通 ∇相同；直接反代
 s²Vopp=(1+d²)V_s−2d V_a,
故
 eopp=Σ∫ E_ρs[((1+d²)V_s−2d V_a)·(q_U∇q_V−q_V∇q_U)]dt。
无 s→0 人工分母；bounded likelihood chain 的 q 有界。但是平均式中剩余 e_B0 仍看似 J²；不能直接将其设零。

## B. 真 raw sign generator：无需 odd skew 或 singular score

取实际 Lσ=L0+σ B；L0=Δ+b0·∇ 为**真正原被动**生成元，B=b1·∇ 为真正主动局域顶点（含固定 g，不是已匹配 Wilson J）。令
 p=(f++f−)/2, q=(f+−f−)/2, A=[[L0,B],[B,L0]].
这样 f+ = p+q, f−=p−q。在 common L²(ρ_s) 两分量采用普通内积（非原正交基的 unitary 变换；无需 A 在该范数为 contraction）。Jraw=diag(1,−1)。真 stationary pairing 与右端 e0=(1,0) 为左端 e0+d e1。故原 forward product P 与 reverse ordering P^rev：
 Δ=<e0+d e1,P e0>−<e0+d e1,P^rev e0>
   =<e0,(P−P^rev)e0> + <d,q_F−q_R>.
这里 d 是真实 signed stationary posterior，q_F,q_R 分别是两种 ordering 的实际奇分量。

在 unweighted part 直接用 forward-only bilinear derivative：对每个 gap 令 U(τ)=P_(h−τ)U(h),V(τ)=P_τV(0), 两侧均由实际 A传播，乘子 M_i 保留原 Gaussian detector。则
 ∂τ <Jraw U,V> = <Jraw U,(A−Jraw A*Jraw)V>.
积分后逐帧将 scalar multiplier 从一侧移到另一侧，端点 e0=Jraw e0，得到 exact unweighted telescope。这个推导不需 common L²(ρ_s) 的全域 adjoint semigroup boundedness；只用真实 forward chain 与其有限配对。对复 characteristic tests 改为 bilinear pairing（不取 conjugate），或拆实虚部。有限 R 紧支撑正则后按真 stationary moment/Fisher 及可积测试处理，若特定价格未付则相应界记 +∞。

A−Jraw A* Jraw 的 diagonal L0−L0*=2E·∇+div_ρs E，E=b0−∇logρ_s。offdiag B+B*=−div_ρs b1=B*1，是**乘法**。真 even/odd stationary equations：
 L0*1+B*d=0, L0*d+B*1=0.
于是 offdiag exactly −L0*d。因为 V_s=E+d b1 为实际无散，E 是梯度，E=−P_grad^(ρ_s)(d b1)。设
 W=p_U∇p_V−p_V∇p_U−q_U∇q_V+q_V∇q_U,
 Ψ=p_U q_V−q_U p_V.
则每个 gap 〈Jraw U,D_raw V〉=〈E,W〉−〈L0*d,Ψ〉。得到

 **Δ_A = 〈d,q_F−q_R〉 − Σ_gaps∫[〈d b1,P_grad^(ρ_s) W〉 + 〈d,L0 Ψ〉] dτ.** (R)

这是新的 denominator-free true mixed formula。无奇 score、Vopp 或 J² remainder，且每个测试系数显式含 d。当 d≡0 严格可逆，和 pure odd reference 一致。若 b1=0，q从0保持0，W项亦零。全域大 d 并未假定小；符号配对中的实际 d 方向才重要。

为什么每项实际含动态 J-type source：raw q propagation 精确为
 ∂q=L0 q+B p, q(0)=0；各观测乘子同样作用于 p,q。
在每边 q=P0_t q(0)+∫P0_(t−u)B p(u)du，P0 为实际被动半群，没有任何拟定 RG 传播时间。q_F,q_R 均至少一次真实 B 源；L0Ψ 的 Leibniz 展开为
 q_V L0p_U+p_U L0q_V−p_V L0q_U−q_U L0p_V
 +2(∇p_U·∇q_V−∇q_U·∇p_V)，每项含 q 或其导数。因此 (R) 直接隔离真正 physical d×B，所有强相互作用和多次主动作用都在实际 p,q 与 ρ_s 内。被动 P0 在 μ0 的 contraction 不能未经证明转移到 ρ_s；q source 的定价尤其需要这一差别。

## C. 与临界比例的关系：非循环的源条件

给定独立物理归一 J_R (B odd dynamic) 和 p_R (B static spin-energy)，(R) 把对所有原五帧产品测试的目标缩成以下真实 source estimates：
 (i) 真 b1·∇p 在真实 reachable p、经 P0 延拓的 q 及 L0q、∇q 上，各相关时间积分/配对的动态规模 ≤J_R ξ^{o(1)}；
 (ii) 对两类实际函数族 q/J_R（及 L0Ψ/J_R）和矢量族 b1/J_R ·P_grad W，真静态 signed imbalance d 的 overlap ≤p_R ξ^{o(1)}（必须有独立 physical kernel/energy proof，不能用待证 A signal 归一）。
则每个真 characteristic product 的 Δ_A≤J_R p_R ξ^{o(1)}。Gaussian detector characteristic functions M(x)=e^{iω·Cx}e^(−ωΣω/2)（或潜在端 e^{iω·Cx} 后乘独立 noise factor）；在 |ω|≤O(√log ξ) 时可见端梯度次数只带 polylog，物理梯度从 true propagation 到 hidden modes 的增益另付。结合 root smooth-characteristic density interface 可对全部 Y 统一上端；分母/尾仍需相应界。若用协作者 strongest box theorem，则上述收费还需每格乘 √m_C（固定白化 typical core、bounded SNR 与 polylog grid 给 subpower 下端，但 expanding core 不自动给）。(R) 不能拿固定 core 当 full law。

这条路线消除了先前 odd diagonal Vopp 和显式 J² competing source 的独立估计需求；但**不是**排除 Wilson J² competition 的结论：d 的相关投影可能本身含较慢的物理 field 或明显 UV mixing。须证明上述静态 overlaps 的 p_R 归一；真正局域顶点 high-high→low k 允许 q+l=k，不能只靠整数 charge 选择。此前实际高壳 signed weak row 需要 true dual extra rate^-3/8；目前未证明对 p,q propagation 的 uniform control。以及 Λ_h/Jp 方向下端、真实时间规范不在本推导自动获得。

结论：全阶 raw generator (R) 是一个可核查的真实源配对入口，消去 singular score、odd skew、直接 J² 残差。已有 R3 finite signed dominance 和 D3/D5 evidence 不证明统一物理源界。K_*²/(1+B*)=ξ^{o(1)}、Gate D 仍未通过；无物理采样。
