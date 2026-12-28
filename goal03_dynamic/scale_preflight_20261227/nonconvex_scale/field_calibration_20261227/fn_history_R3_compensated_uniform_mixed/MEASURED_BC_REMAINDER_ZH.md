# 实测非零 b,c 的 compensated finite-h 尝试：仍不能排零

同一 actual R3 passive base 和独立 M=0 H′，原 measured b,c charge，h=.004。无 acquisition。全 uniform zero spin 双方向 strict 已在 REPORT_ZH.md。此处不移植该结论。

Let a_i=K_i+1, e_i corresponding unit spin gradient, b_i=(1/2)P(e_i φ²) with consistent conjugate convention, ∇C=P(e_{-i}φ); magnitudes independent of choice of opposite labels. M=0 removes scalar exponential anchor. Set J_a(t)=∫₀ᵗe^{-a s}ds, K_h=∫₀ʰ J_a(t)dt, H_h=∫₀ʰ K_t dt=∫₀ʰ(h−s)² e^{-a s}ds/2. Exact Witten w_t=−∫ e^{−(t−s)A1}b_i e^{-a s}ds; ⇒ w_t+J_a(t)b_i norm≤K_t||A1 b_i||, and ||w_t||4≤J_a(t)||b_i||4. For D_t=∫P_{t-s}(Ṽ·∇P_s X_i), subtract J_a(t)V_i (field component absent for nonzero i), then ||D_t−J_a(t)V_i||₂≤K_t(||L V_i||+||Ṽ||4 ||b_i||4). For inner time ∫ J_a(s)ds=K_t and scalar propagator error ∫(t−s)e^{-as}ds=K_t exactly. Thus

 **|p(h)−K_h p''(0)|≤H_h [||s∇C||||A1 b_i|| + ||LC|| (||L V_i||+||Ṽ||4||b_i||4)].**

No added a_i V_i or scalar time-rate remainder. Both terms use same actual H′ calibrated score and force. Since H_h/K_h is half the expectation of y=h−s under density proportional to y e^{a y}, monotonic in a≥0, H_h/K_h≥h/3. To guarantee sign from positive curvature and absolute fee, must pay third coefficient <(K_h/H_h)p''_lower≤(3/h)p''_lower.

Actual static fees: ||s∇C||≤||s X||, ||b_i||4≤4.79, force L4 same J828,β199. Shifted vector Bochner for b_i generalizes earlier count to pairs p,q with r=p+q−i retained:
 ||L b_i||²≤ #pairs+Σ a_r/a_p+N q4/2;
 ||a b_i||²≤Σ a_r²/(2a_p a_q)+(a_i EZ/2)² by even BL;
 quartic term ≤N^1/4 sqrt(Eφ8)/4. Thus ||A1 b_i||≤||Lb_i||+||a b_i||+quartic. For V_i quadratic coefficients c_{pq}, p+q=i:
 ||L V_i||²≤4Σ c² +4Σ c² a_p/a_q +(1/2)√(5q4)·m_i, m_i=4Σ c²/a_q.
 Last follows true complex linear derivative pointwise fourth moment ≤5 m_i² by actual anisotropic strong-convex scalar fourth and Cauchy (3 sufficient via real/imag, 5 conservative). For LC, same Bochner with ∇C=P(e_iφ), Hess count masked, kinetic sum, quartic ≤(1/2)√(5q4)Σmask1/a_p. All exact cutoff masks and true actual Gibbs moment envelopes, not Gaussian Wick expectation.

Exact verify_measured.py gives outward A1 b_i ≤394/405 (b/c), L V_J ≤2623/2473, L Vβ ≤1079/687, LC_i≤15 both. With root updated strict curvature lower J b207.99,c151.29; β b77.41,c6.44 (tirg_actual_R3_compensated_edge_curvature and independently improved even gap), the third absolute fee and upper budget (3/h curvature lower) are:

 |tangent|b fee|b budget ceiling|c fee|c budget ceiling|
 |---|---:|---:|---:|---:|
 |J|214278.8|155992.5|215251.8|113467.5|
 |β|68701.15|58057.5|63888.15|4830|

Exact numbers printed by verifier; these are upper bounds on absolute fee vs sufficient budget, not lower bounds on actual error. Hence prior positive curvature cannot yet establish actual measured b,c sign at fixed h.

Next signed coefficient (with this exponential convention) is exact
 R_i=−〈s∇C,A1 b_i〉 +〈LC,L V_i−Ṽ·b_i〉,
 since w_t=−J b_i+K_tA1 b_i+... and D_t=J V_i+K_t(L V_i−Ṽ·b_i)+..., hence p(h)=K_h p''(0)+H_h R_i+next time remainder. The first term requires actual odd score pairing with polynomial ∇C·A1b_i of degree≤5; via s=A^-1(−div μ Ṽ), this is a directional true stationary Poisson response, not given by uniform M=0, or known cubic cutoff edge E_i alone. The second term is actual stationary polynomial moment degree≤8; exact joint score/ordinary moments or signed Schur trial would be needed. Bounding R_i alone does not remove subsequent signed propagation error; price fourth-order remainder or use exact spectral/Galerkin residual. This identifies precise next physical debt. No extra integration; measured finite h remains unresolved, not Gate D.
