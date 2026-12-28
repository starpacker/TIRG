# 原 R3 finite-gap 投影的同密度误差球联合价格
范围：原 zero-field r=u=1,H=0,g=.02,R3, h=.004；旧 12-control 静态 M, ell 和原 G，旧 signed Duhamel transport 不改，全部以原同一 g4 及其 radius ε=.345526233362120686 为前提。零新物理采样、零新 generator trial、确认未读、不混入独立校准盒。
此前 separate worst endpoint 对 M<0，ell<0，G>0 分别用同一个原 density error budget 三次，实际共用 e=ρ−g4，μf=γ(g4 f)+⟨e,f−γf⟩。重新执行已封存两份12-control有理源脚本，获得真实静态 residual polynomials P_M,P_ell，共同 cube orbit，本次另加原 G=|X_e X_b|²，未拟合新 G。Gaussian covariance 精确为 Σ b_i c_i w_i（orbit aggregate coefficients，w_i=m_i∏s/o_i），如下：
mean=(-1.7179785040661285e−5,−.001941599720166404,.003989710593872668)
Gram diag=(1.1642869133614503e−9,3.3448446597549923e−6,9.248594938081947e−6)
offdiag C_Mell=3.425878608769559e−9,C_MG=−1.0434519020994557e−9,C_ellG=−1.8286018665162594e−8；相关系数约 .05489768,−.01005552,−.00328771。精确有理 Gram 对称正半定（主子式检查），所有有理数在 log。
若 x=⟨e,P_M−γP_M⟩, |x|≤ε√C_MM，任一其他 j 的实际均值上包：
m_j+(C_Mj/C_MM) x + √[(ε²−x²/C_MM)(C_jj−C_Mj²/C_MM)]。
此式由在 Hilbert space 对 P_M 一维正交投影、剩余预算 Cauchy 导出，不作独立假设。x 区间用向外平方根、均匀 N slabs，有理端点。各 slab 取线性项端点 max，预算用该 slab 中最小 |x|；根向上开，且与旧独立上包取小。M 正值不允许：所有 slab M_H<0；L_H<0，G_H>0；ell_h≤(K_L/h)ell+fee_U/(2h)，旧 K_L=.00340280767305023、fee_U=.000002864995325947175；每 slab 对 2M ell_h/G 的 lower 做单调端点乘除，再取所有 slab 最小值（有理），因所有 M 和 ell_h 都严格负，G正。No claim joint attainability; is outward lower.
采用同 g4 G 单独上包的 independent 值1.61682532258e−6，ratio .10692318966。Joint 256 slabs→2.99661542007e−6，1024→3.03126861725e−6，4096→**3.03989950918e−6**。原 positive full A c pairing upper1.51213719654e−5，所以同号投影 ratio≥.20103331338（≥20.10333%）。相较上一 packet 的分开定价10.21725%，几乎翻倍；它是单个真实 latent quadratic channel / 原完整有号 c 动态配对的比值下界，不是 KL 份额，不保证 residual sign，不证明主导。主导需要超过50%（投影下端>7.5606859827e−6），本次仍未及。原 five-frame KL、指数、Gate D 保持未过。
