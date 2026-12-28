# 实际 Q2 active form 所需的 signed derivative inequality：搜索与界限
为 actual stationary 2-form energy，保守 quartic Hessian (uPφ²P/2) 本身正，active symmetric Db contribution 为 (-gint Δφ z²)。若对所有宽带 R 的实 Fourier fields 存在
 |∫Δφ z²| ≤ C sqrt(Kmax) ||φz||₂ ||∇z||₂
且 C²<2u/(g²Kmax)=61.7284，则 Young 可把该项吸收进 K 梯度和 quartic 正项（精确系数: Cg sqrtK ·a b <2sqrt(1·u/2) a b）。这会改善真实 two-form 高 sector 的物理强制性；仍需 low negative r 及真实传播。
**尚未证明此 signed inequality 或适当 C。** Erdélyi–Szabados 的一般 real trig weighted factor derivative theorem 含随 degree 增长的 log（2002, Algebra i Analiz 14(4), 36–53，[原文摘要](https://www.mathnet.ru/eng/aa868)），该 log order 本身 sharp，不能把一般加权导数简单当普通 Bernstein constant。它不排除本研究的 signed pairing 特殊取消。

## exact lower family
在任意 R 一维（嵌入 3D ball），z=a+cos(Rx)，φ=c+d cos(Rx)。则 numerator |∫φ'' z²|=R²|ad|；||z'||=R/√2。固定 a,d 最小化 ||φz||² over c，得 c=−ad/(a²+1/2)，
 ratio²=2 t/[t/2+3/8−t/(t+1/2)]，t=a².
在 t=(3+2sqrt6)/10 时 exact 最大（此二模族内）=24/5+32sqrt6/15=10.0255781179..., ratio 3.1663193329065。这说明任何全域 C 至少3.1663，但低于 coefficient absorption threshold sqrt61.7≈7.856。不是全局最值证明。
## deterministic finite Fourier optimizations
对固定 z，maximize φ via weighted Gram G_ij=∫e_i e_j z²、d=∫Δe_i z²，φ∝(G+λI)^−1d，最终 ratio 以未正则化真 polynomial 积分复核。再对 z 做 analytic gradient search，多 seed、exact Fourier quadrature >4R、无物理 acquisition。 
1D R3,4,8,12,16,24,32,48,64 的找到的 ratio ≤3.1663194；2D ball R1,2,3,4,6 和 3D ball R1,2,3,4 均找到约3.1662–3.1663193（从二模族初始化可达到近 closed form；未找到更大的 numerical witness）。这些是**有限样本 optimization lower bounds**，不是严格 upper 或渐近结论，不能据此把 actual sector 强制性当已证。仍优先真实低源传播的有号 bound，避免把 generic 高 inverse 强制性冒充额外 D^-3/8 smoothing。
复算 signed_active_form_1d_search.py、signed_active_form_ball_search.py；JSON 含找到的 Fourier coefficients。
