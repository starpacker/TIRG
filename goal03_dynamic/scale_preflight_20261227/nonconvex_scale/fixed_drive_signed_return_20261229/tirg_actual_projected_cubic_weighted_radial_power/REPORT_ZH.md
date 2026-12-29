# 真实 rare fast-energy 的径向多项式乘子与通用有界路径权控制能量

继续 tirg_actual_projected_cubic_rare_energy。其实投影 cubic 能量不限于无径向乘子；实际 source ledger 中很多 coefficient 是物理场的有界次数多项式，需在同一稀有电影权下控制其与 projected cubic 的乘积。下式保留任意固定径向四次势幂，仍不要求未投影 L6。

记 B=1+Q₄ (physical Q₄=∫ψ⁴)，C₃=Πψ³。已证真实工程 generator L B≤R²(C B−c||C₃||²)，D_X B=4 C₃/√R。对整数 m≥1：
    L B^m=m B^{m−1} LB +m(m−1) B^{m−2}||D_X B||²
       ≤ C m R² B^m − [cm R² B^{m−1}−16m(m−1)B^{m−2}/R] ||C₃||².
因 B≥1，对固定 m、大 R（甚至 m≤c'R³）第二项仍留 cmR²/2 正耗散。对真实 path tilt W/h，extra forward drift 2u·D_X B^m 用 Young 付
    ≤(cm/4)R² B^{m−1}||C₃||²+C_m R^-3 B^{m−1}|u|².

## 任意有界 path 权的控制能量高矩

Q=W P/h 相对实际 P，W∈[0,1] 可为 actual movie/mark 或有界真实 latent functional。其条件密度 martingale M_t=E_P[W/h|ℱ_t]，0≤M_t≤1/h。对 W 先正化（极限），Q 下
    log(M_T/M_0)=√2∫u dB_Q + A_u,   A_u=∫|u|²dt.
则 (M_T/M_0)^(-1/2)e^(A_u/4) 是非负 local exponential martingale，条件于初值期望≤1。M_T≤1/h，且 E_Q M_0^-1/2=E_P M_0^1/2≤1。因此
    E_Q exp(A_u/4)≤ h^-1/2,
    ||A_u||_{L^q(Q)}≤C_q(1+log1/h).
这和 Agent3 conditional path likelihood 粒度相同，但这里 valid for any bounded physical/movie weight, including Doob maxima。若 W 可为零仍在 Q-support 上成立，局部化极限。

原 actual max radial tail 下 E_Q sup B^q ≤ C_q (1+B_h/R³)^q，B_h=1+log((1+R)/h)。从而
    E_Q ∫ B^{m−1}|u|² ≤ C_m (1+B_h/R³)^{m−1}(1+log1/h)
用 Hölder 保留真实相关性（不分解为独立）。将上述 B^m Lyapunov 乘确定性 bounded variation kernel k，时间分部积分并还原 h 得
    **E_P W ∫ k B^{m−1}||C₃||² dt
       ≤ C_m h [ (||k||₁+R^-2(||k||∞+TV(k)))(1+B_h/R³)^m
                  + R^-5||k||∞(1+B_h/R³)^{m−1}(1+log1/h)].**
对 normalized fast k_R（宽 R^-2）且 h finite-power，所有固定 m 的右侧皆 O_m(h)，不引入 R 幂。取真实 movie mark martingale 最大平方 W_*，Doob E W_*≤4p_B²，于是等价 O_m(p_B²)。

这个推导**只给径向权×投影 cubic²的 time integral**，不是 ||C₃|| 的 arbitrary p pointwise moments，更不能推未投影 ||ψ||₆。它可合法覆盖低/高源残差中系数平方由 fixed polynomial of global radial energy 控制的项（须核对实际 projection 和 engineering prefactor）。对随时间变化且不由同一个 bounded path weight 支配的 mark，不能直接套。没有 Gate D PASS、未增加物理数据。
