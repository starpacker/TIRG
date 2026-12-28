# 原 R3 离散 MH：完整启动—五帧的共增广方向恒等式与弱驱动选择规则
2026-12-28 上海。回到用户此前明确要求的原零场离散 MH、固定真实 startup 和相机；**不使用独立共轭场连续 active 的 KL 或其数值**。原 R3 Fourier 截断 123 实自由度、h=.001、真实 U,G,f 和原 gate。仅代数推导、固定 Fourier fixture 与独立有限-state toy 枚举；没有新的物理轨迹、观测、确认集。沿用已归档原物理端点 A [0.02031031,1757.345733] μnat、B [30.49960598,4779.030066] μnat，不因下面的理论改动任何原界或 gate。

## 1. 保留真实 MH gate 的共增广路径
在**被动**参考路径 R 中，每步保留 Gaussian proposal y 及真实 accept/reject flag。真实主动候选 q_ε(y|x) 相对被动 q0 的精确 likelihood（接受门保持原被动 MH α 不变）为
    q_ε/q0=exp(ε t−ε² s/2),
    t=½ f(x)·(y−x+h G(x)), s=h||f(x)||²/2.
所有 accept/reject flag 概率在相对比中逐个相同，故条件于固定 x，t 在被动 proposal下 centered Gaussian variance s；无截断、无近似接受门。对于 rejected edge，即使 y 不成为下一状态，也可保留为隐藏数学候选；它在最后投影中积分。单边当前 MALA 详细平衡给被动 accepted path augmented reversal：接受边 x→y 反向 y→x（候选 x），拒绝边在同一源 x 和同一候选 y 反向。两个 augmented path 的被动有向密度恰相同。没有把所有候选 reveal 当成实际相机读数。
原实验 active 64 个步、固定同一个驱动号；观察 indices 48,52,56,60,64。数学附加被动48步（尾段没有新观测、接受准则不变），完整112步 reference R 从原 Gibbs 开始；反转把 observed 五帧倒序、真实 active 区间从最前64移到最后64，**不会把 startup 非平稳误当成 active steady state**。
定义完整 passive augmented path 的前向 score (S_F=sum_{i=0}^{63}t_i), (T_F=sum s_i)，逆向相应 S_R,T_R 为逆向的前64边，等价原编号48..111逆序。用被动路径详细平衡，实际真实 movie 的 forward/reverse density relative to passive projected movie law R_Y：
A 相机对 R=−Tπ（全局反号+半周期平移）不变，两个持续驱动号的实际 movie 相同，所以可精确取 fair mixture：
    p_ε(Y)/r(Y)=E_R[L_F|Y], q_ε(Y)/r(Y)=E_R[L_R|Y],
    L_F=e^(−ε²T_F/2) cosh(εS_F), L_R=e^(−ε²T_R/2) cosh(εS_R).
B 不具 A 的 sign-invisible 对称性，固定正号时对应 e^(εS_F−ε²T_F/2), e^(εS_R−ε²T_R/2)。B 的 volume/likelihood 无权使用 A 的 cosh 消元。
注意这里不是对每一步独立混合 sign；是**整段 persistent 同一个 sign**，所以路径权重是 cosh(total score)，不是 ∏cosh(local score)。这正是过去 same-source 单边 fair KL 不能乘步数的数学原因。

## 2. 原有共同16边：真实接受门、共同拒候选和端点 telescoping
对 accepted central edge x→z，Δ=z−x，原 t_f/t_r:
    t_f−t_r =½(f(x)+f(z))·Δ + h/2 [f(x)·G(x)−f(z)·G(z)]，
    t_f+t_r =½(f(x)−f(z))·Δ + h/2 [f(x)·G(x)+f(z)·G(z)].
共同 hold（原候选 y 未接受）下 t_f=t_r、s_f=s_r；绝不把 reject 误当成接受 y。由此在完整共同16边，包括所有 hold，
    T_center,F−T_center,R=h/2(||f(x_48)||²−||f(x_64)||²);
    S_center,F−S_center,R=½Σ_accepted(f_i+f_{i+1})·Δ_i
                              +h/2[f(x_48)·G(x_48)−f(x_64)·G(x_64)].
**真实 MH gate ratio 在同一 accepted 反向边严格消去，保守 drift 的部分精确端点 telescoping。** 依然须付实际方向差，不能把各边偶项和每个拒绝候选单独非负价简单相加，亦不能把端点准备项丢掉。
若实际中心路径只 reveal 真实接受状态和 flags，则 rejected candidates 在被动基准下有条件分布 q0(y|x)(1−α)/r0(x)，相应 t 的 MGF M_x(λ)=E_rej e^{λt}；在共同16边，reject 的 t 只进入 u=(S_F+S_R)/2，不进入 v=(S_F−S_R)/2。可对共同拒绝的奇 MGF 半 log 比准确整合，而不是在差项中再付一份拒绝 gate variance。即对固定其他候选，若共同 reject 独立条件 MGF 乘积 M±，则 E[cosh(u+t_sum)]=√(M+M−) cosh(u+½log(M+/M−))，sinh 同式；这是实际被动条件 gate 的精确积分恒等式，尚未完成真实保护的 MGFs 数值界。

## 3. 两端准备分布与真正条件 covariance / negative-compensator 消元
给定完整中心16边 augmented path，被动 reference 的前48与后48在各自中心端点条件下独立。定义真实准备后密度比 w±(x)=dμ_48,±/dμ（实际 gate不变）。则前向 sign mixture 条件完整中心路径 likelihood
    e^(−ε²T_f/2) [ w_+(x0)e^(ε S_f)+w_−(x0)e^(−ε S_f) ]/2,
逆向相应 w±(xm) 与真反向中心 S_r,T_r。所有未观察准备历史只通过**两个端点准备权重**进入，不需把全部隐藏64边都当显式观察。
对 weak derivative，h_n=E_pass[S_prep | X_n]，g_n=E_pass[S_prep²−T_prep|X_n]，h0=g0=0。被动 reverse accepted/hold augmented kernel 精确递推：
    h_{n+1}(z)=E_pass[h_n(x)+t(x,y) | X_{n+1}=z],
    g_{n+1}(z)=E_pass[g_n(x)+2h_n(x)t(x,y)+t(x,y)²−s(x) | X_{n+1}=z].
在 ε=0 的中心路径，真实 full path second score difference 条件化后精确：
    E_R[S_F²−T_F−S_R²+T_R | central]
     =g_48(x0)−g_48(xm)+2[h_48(x0)S_f−h_48(xm)S_r]
                           +S_f²−S_r²−(T_f−T_r).
这把 outer startup 的泄露浓缩为可独立求解的一阶/二阶准备算符，以及中央真正 covariance 与负 compensator；不混入实际 steady active。若仅条件在相机 movie，还需将隐藏路径对上述实体精确投影，不能将 conditional h/g 置零。
非弱精确 sign mixture difference ：
    e=−ε²(T_F+T_R)/4, d=ε²(T_R−T_F)/4,
    u=ε(S_F+S_R)/2, v=ε(S_F−S_R)/2,
    L_F−L_R=2e^e [sinh(d)cosh(u)cosh(v)+cosh(d)sinh(u)sinh(v)].
条件相机 A movie，由全场反号+平移，u 与 v 均为 sign-odd，因此即使在 sign-even 权重 ω=e^e cosh d 加权后，它们各自的 sinh 条件均值仍为零。于是后一项是真正的加权条件 covariance，前一项是真正的 signed even compensator（含准备端点）。不能分别正化、不能在条件方差层把 covariance 消掉。近 ε=0 的二阶差为
    ε² [2 E_R(uv/ε²|Y)− ½ E_R(T_F−T_R|Y)].
而用上一段端点递推可把外侧由64实际边引入的 h/g 项从中心明确区分。此即当前用户关注的 conditional covariance / negative contribution 的精确共增广版本。

## 4. 原 MH 全观察分母：不需要 Gaussian detector 的极差 Jensen floor
A 的完整 mixture 权重本身给真正相机条件分母
    q_ε(Y)/r(Y) = E_R[e^(−ε²T_R/2) cosh(εS_R)|Y]
                ≥ exp(−ε² E_R[T_R|Y]/2).
只要实际 passive reference density r>0（Gaussian detector 保证），有明确真条件 upper：
    I_A≤E_{R_Y}[ exp(ε² E_R[T_R|Y]/2) (E_R[L_F−L_R|Y])²].
这是真实原 discrete MH 的条件 numerator/denominator，不用跃迁到独立 H 连续模型。可在 sign-even、time-reversal invariant 的 good event E（例如实际113 state 的同一确定性 force cap；这里原扩展112边、113 states）上分解。由于 E invariant，P(E)=Q(E)，于是
    I_A ≤ p_E D(P_good,Y||Q_good,Y)+(1−p_E) D(P_bad,Y||Q_bad,Y).
若 E 上所有 active edge 源 force norm≤7.5，则 T_F,T_R≤64*h*7.5²/2=1.8，且真正 good q_E≥exp(−.9 ε²) R_Y(E)r。于是 good part ≤ exp(.9 ε²) E_R[1_E (E_R[L_F−L_R|Y,E])²]。若有任何真正 conditionally centered control Z(Y,hidden)，可在此 residual 中相减，目标为带符号协方差，而非把总隐态 path cost W 全价支付。坏域的方向 log ratio 和真实保护尾仍需独立界。本轮没宣称保护 E under original P 已足够或已有 strict upper。

## 5. 原 MH 真实弱驱动选择规则（固定尺度，不是临界指数）
这部分是解析定理结构，不是连续扩散近似。基于被动链严格平稳、Gaussian proposal 真 RN、全路径对称及真正 detector；对足够小 ε：
    I_A(ε)= ε⁴/8 E_{R_Y}[ ( E_R[S_F²−T_F−S_R²+T_R |Y_A] )² ]+O(ε⁶),
    I_B(ε)= ε²/2 E_{R_Y}[ ( E_R[S_F−S_R |Y_B] )² ]+O(ε⁴).
A 因反号+平移严格消去 observed 一阶 score，B 不具该消元；B 的 KL 对正负 ε 仍偶（全场反号只令 B movie 全体观测符号反转，和时间倒序交换），故没有三阶 KL 项。若真实 B 的系数非零且真实 A 的高阶控制有界，可给固定尺度弱驱动不等价。**没有证明真实 B coefficient 非零、实际 ε=1 属于此小邻域或 θ>0；不能宣布原 Gate D。**
严格展开的可积性：passive R 每个源边际为 Gibbs μ，力满足
   ||f||²≤g² ||∇φ||_∞² ||∇φ||² ≤g²(ΣK) Kmax ||φ||⁴ ≤ C ∫φ⁴ .
实际 N=123, Kmax=81, ΣK=6372, g=.02, C=206.4528。由于 T_F 是64个源项 h||f||²/2，其指数矩用 Jensen/Hölder 由单一 Gibbs 得，对 γ<1/(24*64*h*C/2)≈.00630693，E_R e^{γ T_F}<∞ （更强真实 force moment 可提高）。S 为条件 Gaussian proposal score martingale；对于适当 a,b，E exp(a|S|+bT)≤2(E exp[2(b+a²)T])^{1/2}，由 exponential martingale+Cauchy。由此在 ε=0 的充分小邻域内 L_F,L_R l^p Taylor、条件期望和倒数分母矩可控：A 用上面的 Jensen q floor，B 用 E exp≥exp E（score 和 T 的同类矩）。再用 exact KL Bregman identity
    D(p||q)=E_R[(p−q)^2 ∫_0^1 (1−t)/(q+t(p−q)) dt]
（p,q 此处相对 r）得到系数；odd KL 项因对称性确实消失。此结果不依赖弱驱动实验或真实观察路径 Markov。

## 6. 核验
实际原 R3 Fourier deterministic fixture，三组不同振幅的12 accepted、4手工 holds：Gaussian RN 恒等式最大 error 1.18e−16，accepted passive detailed balance 最大2.23e−16，中心 sum/difference telescoping 误差 <1e−12。严格只为代数 fixture，不是统计采样。独立有限状态 reversible Metropolis toy 精确枚举4076条 augmented paths，含 outer pre、central、post；prepared endpoint density 与二阶 score recursion 最大1.999e−15；toy 真 observed KL .000687688，真 χ²上包 .001378195，Jensen denominator χ²上包 .001517357。Toy A weak coefficient .000730700492，B .121568105005；ε=.005时 scaled KL 与解析系数相对比 .99999844/.99999965。Toy 不是原物理 model，不能移作实际 A/B 的值。

## 下一步与 Gate
原 Gate D 仍未完成。需要在真实原 R3 中利用保护的 stationary passive source/candidate moments 和真正 MH bridge 的条件 posterior，将 h/g 准备、共同中心 endpoint、加权 covariance/negative compensator、稀有事件联合计算；或将 exact second coefficient 和实际有限 ε 的余项上包合并。原 actual endpoints 保持旧严格值。独立 field 连续路线保留先前 B nominal、A denominator/远尾，不能与本报告混作同一物理证书。

### 附：真实 passive 源 force 矩给全电影 conditional floor 的总体稀有域接口
对原 Gibbs μ，以 Gaussian ν_a 精度 Q+a 作 domination，真实势 quartic 保留。令 M2=Σ(K+1+a)^−1。由 Jensen normalizer 及 ∫φ⁴≥R² 完成平方，
    dμ/dν_a≤exp(1.5 a²−a M2/2+M2²/8).
在 Gaussian ν_a 上 f_p 二次 Fourier chaos 的 mean 与 variance 精确 Wick 计算。a=.7 的有理网格得到 M2=3.666394、mean f0=2.335343、sum Var f=1.870893，log domination≤1.132068。因此真实 stationary passive T（64个 h||f||²/2）总体均值上界 display .727097（取保守上舍入）。对 A 上述正分母，若 q/r<exp(−b)，必 E[T_R|Y]>2b，故被动相机该区域概率 ≤ E T_R/(2b)。这是无新采样的真实解析上包接口，但 Markov 太松，不能当紧核心覆盖；可结合旧严格高阶保护 force moments、条件同源 latent coupling 与 sign-even event。原实际 primary endpoints 仍不变。
