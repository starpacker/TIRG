# R5 true conditional μ0 cubic Taylor coefficient 与 quintic remainder：严格负结果

**状态：真实 x=0 conditional 高 Gibbs 的弱 stationary 低 sector Taylor 公式及保守 actual interval；不认证符号或 Gate D。** 无新物理样本、确认或相机。独立追加到上一包 CONDITIONAL_CORRECTION，原数据及其归档不改。

## 1. exact actual t=0 derivative

t=x²，Rbar(x)=x g(t)。上一包 exact high parity decomposition R=xE0(y)+O0(y)+x²O1(y)，E0 even、O0/O1 odd。c=u/6，μ_t^e 的 unnormalized score S_t=−uQ2/4+c Q3 tanh(c sqrt(t)Q3)/(2sqrt(t))（常数不影响 Cov）。T_t=tanh(c sqrt(t)Q3)/sqrt(t)，F_t=E0−(O0+tO1)T_t，g=E_{μ_t^e} F_t。t=0 为**实际** conditional high μ_{x=0}，并非 Gaussian。

F0=E0−c O0Q3；F′0=−c O1Q3+(c³/3)O0 Q3³；S0=−uQ2/4+c² Q3²/2。真 cubic coefficient
g′(0)=E_μ0 F′0+Cov_μ0(F0,S0)，展开为
−c E O1Q3 −u/4 Cov(E0,Q2)+uc/4 Cov(O0Q3,Q2)+c²/2 Cov(E0,Q3²)
−c³/6 E O0Q3³+c³/2 E O0Q3 E Q3²。
g(0)x 在实际 uniform calibration 线性配对消去；g′(0)x³ 不消去。这不是用 previous Gaussian high Poisson proxy 的 cubic 当成真实 Taylor coeff。

## 2. Signed Gaussian reference 精确图枚举

taylor_graph.cpp 对 Q3³ 枚举三顶点 Wick multigraph。外腿数 d=3/5，内部边 J=(9−d)/2。d5 patterns (2,0,0)/(1,1,0)，d3 (3,0,0)/(2,1,0)/(1,1,1)，按 vertex orbit multiplicity。每图 labeled slot prefactor (3!)³/(∏ external factorial ∏ edge factorial)，对 unique sorted external partitions 及 high charge convolution 求和。Triangle one free momentum loop exact finite. 两顶点 Q3Q2/Q3² 类似。17 个独立 toy 中性词与 exact labeled-slot Wick 产品逐值相等。Guard 包含输入/正项 abs mass。

Gaussian high a=3 signed contractions：
E O0 Q3³ degree3 .002205809783838，degree5 .000876508945913；sum .003082318729751；
Cov(O0Q3,Q2) .000157087746396；
Cov(E0,Q3²) .000532352793105；
O1Q3, E0Q2, O0Q3 用上一包 exact signed cross。
Gaussian g′(0) interval **[−6.535144670324e−5,−6.535111840376e−5]**。符号明确，但与上一包 high Poisson proxy cubic −9.90276e−5 不同（方法也不同：这里是 exact Gaussian-reference evaluation of true Taylor formula）。

## 3. actual μ0 transfer：主瓶颈是高阶乘积，不是低 marginal

用已证 conditional μ0/ν_a CV≤.759397158（x∈[0,.25] 的真实 conditional BL bound）。对 scalar E P 用 CV times centered Gaussian SD；对 Cov(F,G) error≤CV ||F_c||4||G_c||4 +CV²||F_c||2||G_c||2。使用前包 exact charge-block L4、Q3 exact sixth/eighth moment 和 HC 高阶延伸。TAYLOR_ACTUAL.json 的 actual cubic interval：
 **g′(0)∈[−.007223015341,+.007107405108]**。
贡献 fee 中最大两项：
- Cov(O0Q3,Q2) coefficient-weighted fee .003230531741；
- E O0Q3³ coefficient-weighted fee .002368193243。
E0Q3² covariance fee .000872804；其余也保留。由实际 marginal cubic pairing bound .167624444，未知真实 g′0 单项本身仍有 ~.00121 fee，远大于目标约5e−5。无法严格减去已知符号 actual cubic；未证明真 coefficient 为零。

## 4. actual 中心 quintic 与外域 remainder

g″=E F″+2Cov(F′,S)+Cov(F,S′)+Cum(F,S,S)。利用 T 的 integral representation tanh z/z=∫_0^1 sech²(sz)ds；h=sech² z 的 h'''' absolute≤24（h''=4h−6h²，h''''=(4−12h)h''−12(h′)²），故 |T″|≤(2/5)c⁵|Q3|⁵；|S′|≤c⁴ Q3⁴/6。用 actual conditional D2 与 exact high moments/HC，Cov centered L2、Cum≤||F_c||2||S_c||4²。QUINTIC_REMAINDER.json：
- |x|≤.25: actual sup |g″|≤11.855946，已付真实 marginal x^10 moment，χ pairing of central quintic remainder ≤.000574951；
- |x|≤.5: ≤12.547839，对应 remainder fee≤.024472257。
这些是真四/五阶 moment upper 的失败，不使用截断 cubic 宣布精度。

TAYLOR_TAIL.json 用全 true μ/ν_m D2、原 m-component exact L4 charge moments 与 Gaussian x tail，条件 Jensen 付外域 Rbar，再加实际 g0/g′0 coefficient interval 对 x/x³ tails。g0∈[−.001171972952,+.000996422386]；cut .25/.5/1 的 actual outer Taylor pair fee upper .010544548/.010504248/.010299893。实际 tail 多项式费主要来自未知 cubic coefficient。Taylor 路线劣于上一包高条件 Poisson correction 的直接完整 fee .000974222。

## 5. 结论

实际真 cubic Taylor 公式已得到，Gaussian signed 值和完整实际 interval 已审计；现有 absolute high product moments / density CV 无法严格认证实际高阶 covariance，quintic 预算更差。无需继续放大该 route 的相同粗 moment 计算。需要新的 signed conditional high μ0 multi-product Poisson/control，或其他目标特定 contraction；不能用 Gaussian Taylor coefficient 冒充实际 RG matching。无新物理，不宣称 Gate D。

复算：g++ -O3 -std=c++17 taylor_graph.cpp -o taylor_graph；./taylor_graph > TAYLOR_GRAPH.json；python taylor_graph_fixture.py；python taylor_actual.py；python quintic_remainder.py；python taylor_tail.py。依赖前一包固定 exact component/rank 高 moments、真实条件 D2 和 p1 marginal envelope。
