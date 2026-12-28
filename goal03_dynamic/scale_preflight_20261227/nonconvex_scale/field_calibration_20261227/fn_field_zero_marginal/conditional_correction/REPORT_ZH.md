# R5 dominant triad 的真实 μ_x 非高斯低均值 correction：有号条件 Poisson 与负结论

**状态：实际 conditional mean 的严格有号 proxy 和完整 actual correction fee；尚未认证 stationary score。** 无新物理、数据、确认或相机。上一包 ZERO_MARGINAL_EXACT 已付 Gaussian-generated cubic 与真实校准 χ 的配对；这里对剩余真实 μ_x−ν_x 非高斯项另付。

## 1. exact zero-power / high parity 分解

原 dominant Rψ 的 degree1 零线性已因实际 weak uniform calibration 消去。对 3/5-chaos 逐词，保留 zero coordinate x 的 Wick reference m，将 nonzero y 从 Gaussian mass m 改到 a=3；Wick transform 所有 opposite contractions 用 s_a−s_m 精确重建。得
 R(x,y)=x E0(y)+O0(y)+x² O1(y)
（原本允许 x³E1，但 E1 逐项为0）；E0 even，O0,O1 odd。COMPONENTS/COMPONENT_BLOCKS：Gaussian high E0 degree2/4 variance 2.35090143e−7/1.56600856e−7；O0 degree3/5 8.30505145e−8/1.67581779e−7；O1 degree3 8.61085990e−8（仅12词）。E0 mean −7.62625840544e−6，O means0。完整 charge subset block graph 得 E0 centered L4≤.001419825，O0≤.001498396，O1≤.000528227；Q3 high exact positive graph sixth/eighth bounds 490.807223/104428.618562。

真实 conditional μ_x 的 symmetrized high law（t=x²）：
 dμ_t^e ∝exp[−U_H(y)−(u/4)t∫y²] cosh(c sqrt(t) Q3), c=u/6。
故 exact 「Rbar(x)=x g(t)」，
g(t)=E_{μ_t^e}[E0−(O0+t O1)T_t], T_t=tanh(c sqrt(t)Q3)/sqrt(t)，t=0 按连续扩展。Calibration 消 g(0)x。|T_t|≤min(c|Q3|,t^-1/2)，|T_t′|≤min(c³|Q3|³/3,1/(2t^1.5),c|Q3|/(2t))；由 tanh z−z sech²z=∫2s tanh s sech²s ds≤2z³/3。真实 score S_t=−u Q2/4+c Q3 tanh/(2sqrt(t)) up to constant。g′=−E O1 T−E(O0+tO1)T′+Cov(E0−(O0+tO1)T,S)。Conditional D2（sym averaging 不增 norm）、exact charge moments+HC 付费。DERIVATIVE_BOUND: x≤.25 的 derivative upper .0282011，x .5–1 upper .00982743；covariance 高阶乘积为主。该绝对导数路线太松，负结果保留。

## 2. 有号 high-only conditional Poisson proxy

固定 x，A_G,H mass a=3，ψ_H=A_G,H^-1(R−Eν_a R)。真实 conditional D_x=∇_y(U_x−U_G)：
W_x−Eν W_x=(ℓ(x)/2)Q2+(u x/6)Q3+(u/24)Q4，
ℓ(x)=r−a+u S_a/2+u x²/2。
Rbar_μ=Eν R−Eμ[D_x·∇ψ_H] exact；Gaussian mean of D·∇ψ=Covν(R,W_x) by reversible IBP, 不需展开 degree7 全 product。

COMPONENT_SIGNED 精确高 Wick cross：
Eν E0 Q2=.0001637256163814；
Eν E0 Q4=.0006486818187359；
Eν O0 Q3=.0002885364879890；
Eν O1 Q3=.0001109109014196；
每项有 signed abs-mass guard。Gaussian signed conditional proxy 为
 x[a0+a1 x²]，
a0∈[−.0001011751157062,−.0001011747533407]，
a1∈[−.0000990276905003,−.0000990274906063]。
与旧 mass m 的 first high-flux cubic −.000101092253 接近但不是假定 μ 结果。a0 线性 true calibration 消掉；a1 cubic 的 isolated actual χ pairing 依上一包 ≤约1.66e−5。

## 3. 真 μ_x correction 价格，不将 Gaussian proxy 当真实低均值

实际 D_x·∇ψ_X 的 even/odd decomposition P=x Pe(t)+Po(t)，high flux norm exact Σ variance/Σλ；对 D 的 degree1/2/3 Wick products 以 charge convolution Cauchy 及逐阶 triangle 定向；Pe centered 方差和 Po 方差分别计算。μ_x even density deviation≤CV_x，odd mean 取 CV_x||Po||₂ 与精确 tanh bound min。CONDITIONAL_POISSON.json 的 true pointwise correction upper（x bins 0–.25/.25–.5/.5–1）.000945541/.001350669/.003036378。高阶 variance fee 仍过大。

为降低 actual fee，也使用原 exact parity R：
Eμ R−Eν R 的 even part ≤|x| CV_x ||E0−mean||₂；odd part ≤min(CV_x||O0+tO1||₂,c|x|D2||O0+tO1||₄||Q3||₄)。加上 signed Gaussian correction 的 exact polynomial，和上一 pointwise Poisson bound 取 min。这是真条件 density comparison，未假定 Wick center。
以已证 p1 对实际 marginal x 的 pointwise PDF upper 作中心 squared error 积分。外部 |x|>cut，不用爆炸的 conditional CV：用 **global actual μ/ν_m D2**、Gaussian high component L4 charge graph、zero-tail Gaussian tangent，条件 Jensen：
||Rbar_μ 1_tail||₂ ≤ sqrt(D2) (Eν_m[R⁴1_tail])^(1/4)，proxy polynomial tail 同法。中心/外部 disjoint L2 合并，再乘已证真实 ||χ_cal||₂≤.532670191。

INTEGRATED_FEE.json 保留 cutoff1/1.5/2/2.5/3 全部结果；最小 cutoff2.5：central correction L2≤.001681281，actual tail≤.000719941，总 actual non-Gaussian low conditional correction L2≤.001828939；与 χ_cal 配对 fee≤**.000974222**（旧 full low mean粗 fee .001859037，下降但仍远超目标）。单独 cubic 已付清，不可因此忽略该 ~10^-3 correction。Negative means current proof route insufficient, not actual response zero.

## 4. 处置

真实 sym conditional identity 和 signed first Poisson proxy 提供后续可测试的定量起点；要压低 ~10^-3 需实际 conditional density signed covariance/second Poisson 或直接 true stationary conditional solve，绝对高 chaos multiplier norm 和现有 CV 上界仍太粗。没有建立实际原有限驱动、真实 camera score 或 RG 指数/Gate D。

复算：g++ -O3 -std=c++17 components.cpp -o components；./components > COMPONENTS.json；g++ -O3 -std=c++17 component_blocks.cpp -o component_blocks；./component_blocks > COMPONENT_BLOCKS.json；python q3_moments.py；python derivative_bound.py；g++ -O3 -std=c++17 component_signed.cpp -o component_signed；./component_signed > COMPONENT_SIGNED.json；python conditional_poisson.py；g++ -O3 -std=c++17 component_blocks_m.cpp -o component_blocks_m；./component_blocks_m > COMPONENT_BLOCKS_M.json；python integrated_fee.py。依赖先前 high_flux exact rank coefficients、STEIN_P1 true marginal envelope 和旧 actual density cert。所有输出仅数学。
