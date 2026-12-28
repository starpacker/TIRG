# R5 dominant triad 低零模三次泄漏：真实条件 Gibbs 与一维 Stein 付费

**状态：隔离的 Gaussian-generated cubic polynomial 已得到严格真实 μ 配对上界；不是完整真实低条件均值、不是 stationary score 符号。** 不新增物理数据、确认、相机或协议。原 high_flux 包的 Gaussian conditional mismatch 中 degree1 线性可由 weak uniform calibration 消去；degree3 coefficient 正 .000101092253（guard .0000000001011）须支付。这里直接对真实 χ_cal 与 :x³: 配对，不将 Gaussian marginal 代替真实 μ_x。

## 1. 真一维 marginal Stein identity

x=zero mode、y=nonzero high；marginal potential V(x)=−log∫e^(−U(x,y))dy（加常数无关）。令 b=Eμx⁴/Eμx²，f=x³−b x（实际投影；因 Eχ_cal x=0，等同原 :x³: 配对）。A_x=−∂²+V′∂，A_x ψ=f，q=ψ′，q(x)=e^{V(x)}∫_x∞ f(t)e^{−V(t)}dt。由于 E f x=0，E q=0（Dirichlet integration），所以 uniform calibration H shift 常量消去。

真全 Aμ ψ=f+(U_x−V′)q。stationary weak χ 满足 Aμχ=δμ β。故
 Eμ χ_cal f = Eμ_x[q Ψ′] − Eμ_x[q Cov_{μ(y|x)}(χ_G,U_x)] − Eμ_x[q Cov_{μ(y|x)}(eχ,U_x)],
eχ=χ_ref−χ_G，Ψ′=Eμ(y|x)β0。calibration shift ∝x 在 conditional covariance 中也消失。真实高 Hess≥η=9+r，||∇eχ||₂≤||Y||₂≤.273907074，因此最后项
 ≤ ||Y||₂/sqrtη * sqrt(Eμ_x q² Var(U_x|x)).
没有假设条件 Wick 独立。

## 2. 真实 marginal 约束改善

真实条件 high density vs Gaussian a=3 的已证 D2 numerator upper（非仅 normalized density），参数 binary。Q2=∫:y²:，Q3=∫:y³:。exact Gaussian Var Q2=.248474519,Q2 L4=.671313623；Var Q3=1.929827026,Q3 L4≤1.936115241（完整 charge-cut graph）。U_x 常数以外 =u/2 x Q2+u/6 Q3，奇偶使第四矩 cross only even。由 conditional D2 和 CR lower E||y||²，V''=E U_xx−Var U_x 得在 |x|≤.25/.25–.5/.5–1 的 true curvature 下界 2.213883338/2.073447153/1.574730510（旧全局约 .996）；外部继承旧 C0+slope x²，不采用负新界。CURVATURE.json 逐 bin 留存。

更直接的真实 marginal unnormalized 约束：Jensen 高 partition lower 给 w(x)≥q0(x)=exp(−(r+u S_a/2)x²/2−u x⁴/24)。旧 centered m2 BL upper 的 sqrt 是相同 Jensen 归一的 numerator upper；进一步重新做 p=1 的 positive BL staircase（a=3,c=2.3,step1/250），精确 directed hat convolution，得到更强 cell partition ratio upper：x~0/.25/.5/1/2 为 1.129787866/1.134868405/1.151080548/1.237267757/2.250844666，CONDITIONAL_Z_P1.json。与真实 curvature envelope 及 quadratic determinant tail 上界取 min 得 w upper。无重采物理；这些是确定性高斯积分上界。

STEIN_P1.json 用 signed ratio bisection 对 ∫(x⁴−b x²)w 逐 cell 取 w lower/upper；b∈[.9311084747314453,1.1418399810791016]，相对 Z∈[1.5057228683907724,1.7680575986019247]。在 x≥0 对 q 的 numerator t(t²−b) 使用 signed interval、true w envelope 与 denominator；8 以外用四次 tangent density 与 κ lower 给点值 q upper。得到：
- actual ||q||₂≤.337142698253；
- actual sqrt(E q² Var(U_x|x))≤.549488602498；
- signed E q Ψ′∈[−.036157773352,+.012929859164]（E q=0，减常量 .025，原定向 Ψ′ bins 与全局 upper/lower 交集）；
- actual eχ conditional covariance fee≤.056812345464。
先前纯 L/U curvature envelope 和 p2-only Jensen loose route 作为负结果保留；不挑数据。

## 3. χ_G 与 U_x 的真实 conditional covariance 及全 true tail

对给定 x，χ_G 的 high-centered polynomial F=x Q_y + C3_high（Q_y=g Σ [mK/(2K+3m)] :|y|²:），U_x high polynomial G=u/2 x Q2+u/6 Q3。原 χ_G reference m 与条件 ν_a 的 zero Wick constant 差不影响 conditional covariance（F、G 均任选高 Gaussian center）。纯高 neutral cubic 无自 contraction 留零腿。Exact Gaussian covariance = A x²+B，A=.003800884595311，B=.042446183031652。Gaussian F/G 的二、四矩由 charge-block graph 与奇偶 mixed Cauchy 上界。

真实 μ_x 条件 covariance 不能代入 Gaussian 值：
 |Cov_{μ_x}(F,G)−Eν_a FG| ≤ CV_x sqrt(Varν_a(FG)) + CV_x² ||F||₂ν ||G||₂ν。
同时由 conditional D2 的 centered variance Cauchy cap，取交集。减常量 B 因 E q=0。central cell 用 qp 的真实 interval 加 signed covariance interval；跨 bin 取最大 CV。外部 |x|>cut 不用发散 CV_x，而用 **global actual μ/ν_m D2** 与 Gaussian x/high independence，对 conditional absolute covariance 作 Cauchy：
 |Eμ q Cov(F,G) 1_tail| ≤ D2 [Eν_m F⁴1_tail * Eν_m q⁴G⁴1_tail]^(1/4)。
另付减去 B 的 tail。Gaussian x integral 8 外 tangent exact polynomial. 计算 cut1/1.5/2/2.5/3 全保留；cut3 最好，central [-.077506511204,+.070575795143]，tail fee≤.004078529677，完整真实 χ_G conditional term [-.081585040881,+.074654324819]。

## 4. 结果与严格范围

组合三项，真实校准 χ_cal 与低立方波形的配对
 **Eμ[χ_cal :x³:] ∈ [−.167624443634,+.151327245508]**。
乘上之前 Gaussian-generated low cubic coefficient +.000101092253（加 guard）后，该孤立项造成的绝对费≤**1.6945549662e−5**，显著小于原粗低 conditional 整体 fee .00186。既非 sign proof，也不意味着完整低均值已付清。
尤其 **真实 Eμ_y[D·F_H|x]−Eν_y[D·F_H|x]** 仍欠。这一非高斯条件 correction 可包含非线性 x 依赖，不得因已付孤立 cubic 就省略。用户物理主问题、原有限驱动/lag、RG 指数、Gate D 不变。

复算：python conditional_curvature.py；python conditional_Z_upper.py（直接 p1）；python stein_zero_p1.py；python chi_covariance.py。STEIN_ZERO/STEIN_JENSEN 是较粗失败路线，不能作为最终 fee。
