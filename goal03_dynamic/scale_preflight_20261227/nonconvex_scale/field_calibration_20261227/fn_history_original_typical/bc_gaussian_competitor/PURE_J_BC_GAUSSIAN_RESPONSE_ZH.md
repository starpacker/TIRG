# h=.004 的 pure J 双模功率方向：Gaussian source-only 精确二阶压力测试
2026-12-28。用户要求实际 M1 b,c fixed-gap 的 Jp 上界。以下不是实际相互作用 M1 证明，而是独立必要性压力测试：排除以**纯几何/奇偶/单圈本征耦合命名**推出该上界。真实 actual generator 的 signed memory 与纯 odd reference 证明另存。没有任何新 physical integrations。

数学 reference 取原 R3 Fourier sphere、K=9|k|²、Gaussian equilibrium OU rates Λ=K+1 (D=1)，原 b=(1,1,0), c=(1,2,0), h=1/250=.004。物理二次 vertex pure J: F_J=2P(φΔφ), λ=0. 在 θ=J=0 处的 field compensation H_J=−E_0(F_J)_0 完全消除零模 drift 的一阶 Gaussian mean（equivalently Wick-order quadratic force, no mean). 非零 k 仍真实 charge structure。数学 stationary derivative 可在加 ε² stabilizing negative quartic gradient 的 finite-R confining family 定义；选择系数使 radial coercivity uniform for ε small（quadratic perturbation via Young），该 ε² reversible stabilizer 的 linear antisymmetric response在 Gaussian equilibrium严格为零，故不影响本二阶 direction coefficient。若仅按 formal Wick source expansion，下面为精确该 coefficient 的数学算术检验，不将其转移为实际 M1 的 Taylor theorem。

记 f=:X_b X_-b:, g=:X_c X_-c: (Gaussian Wick centered power)。考察 F_ε(h)=E_ε[f P_h^ε g−g P_h^ε f]。ε=0 time reversible F=0；奇偶使一阶0。写 true source expansion μ=μ0+ε μ1+ε²μ2, P=P0+εP1+ε²P2, 二阶系数:
 μ2(fP0g−gP0f)+μ1(fP1g−gP1f)+μ0(fP2g−gP2f).
以 OU normal-ordered monomial W_I, L0 W_I=−Λ_I W_I, Λ_I=Σ Λ_p。Wick derivative of B F_J yields exact polynomial sparse transitions; stationary moment recurrences μ1(W)=μ0(BW)/Λ_W, μ2(W)=μ1(BW)/Λ_W (nonempty). Constant source compensated means μ1 only degree3 nonzero. Semigroup Duhamel P1 coeff ∫_{u+v=h}e^{-Λ_Iu−Λ_Jv}, P2 coeff time simplex ∫e^{−Λ_Iu−Λ_Jv−Λ_Kw}. All Wick coefficient/scalar moment arithmetic exact fractions. Exponentials enclosed by 59/60-term alternating rational series (x=Λ h modest); computed interval width <1.85e−110. File pure_j_bc_response.py and PURE_J_BC_GAUSSIAN_RESPONSE.json.

Results (unit pure J² coefficient):
- static μ2(fg)=3150171432/625304119375.
- μ2 stationary term =−8.40667049477793e−4;
- μ1 mixed propagator term =+7.44620644758599e−4;
- μ0 two-source dynamics term =+7.08027639672927e−6.
Their signed sum at **original fixed lag h=.004**
  **−88967/10^9 < F_ε(h)/ε² leading coefficient < −88966/10^9**.
Curvature coefficient computed independently of exponentials: F''_ε(0+)/ε²=4536/2375>0, static triad b,c,c−b =−21/2375 times ε; c+b outside R3. Exact second-derivative generator identity for pure J (curl sign opposite bare g) gives −8(K_c−K_b) times that triad =4536/2375, matches. Thus positive curvature does not even determine frozen-lag sign; main negative slope/convolution dominates here. **No symmetry enforces zero pure J² at frozen h** in this Gaussian source model, even after first-order mean-field compensation.

This is not a counterexample to actual interacting 3D claim, nor proof that actual J² dominates. It pinpoints why actual physical parity/transport projection price cannot be replaced with geometry, bare current naming, or one-loop eigenvalue. Independent actual static field/energy calibration and nonperturbative conditional signed bounds remain essential. Gate D NOT PASS, no new physical sample.
