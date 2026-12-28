# 一次 conditional Gaussian statistical affine regression：R3 pre=.04，数学 feasibility

与 LOCAL_LINEAR_BRIDGE_PREFLIGHT_ZH.md 同一两个预定 old static anchors（first fine chain0 各根，SHA核验）、同一固定 first Hartree Sobol 数学 node 及 reversal、原 A 六实读出+噪声，原 measured gap=.004,Tmovie=.016。只用先前已授权的数学 pre=.04，stationarity identity 允许 pre-propagation，不改变物理五帧。此处恰 **一次** old global conditional Gaussian reference 的 statistical update，不做新物理 trajectories、动态 acquisition、确认或扩 node menu。

## 1. Exact Gaussian affine regression 与更强的 higher-chaos energy cap
在旧 conditional Gaussian bridge 的固定 segment midpoint (4 pre×.01 + 4 original gaps×.004) 得 μ_t,Σ_t。对 true polynomial b，Gaussian L² 最佳 affine approximation
 b_ref_new(t,z)=E_old b + E_old Db ·(z−μ_old)
（Gaussian Stein + mean regression）。这是每个 fixed x,y 的数学 reference，可合法依 y 选择；对给定 y 的 Girsanov identity 仍 pointwise valid，不是从真实动态轨迹拟合。只冻结 old bridge update 一次，分段常量 J,c，重新计算全部 123 state transition, covariance, new conditional mean/covariance, future score 和 full 30 movie likelihood，不能假定新 conditional 仍等于旧。

对任意 conditional Gaussian (including updated) 的 exact chaos decomposition:
 b(Z)=bbar+B1(Z−μ)+R2+R3, B1=E Db.
Affine reference Jz+c gives δb mean d=bbar−Jμ−c, linear K=B1−J. Orthogonality gives
 E||δb||²=||d||²+Tr(K Σ Kᵀ)+E||P_R R2+P_R R3||².
在 spatial x 的 local centered Gaussian scalar ξ and gradient η，mean field v, variance s, gradient covariance G, cross c_g:
 R2=g Σ(η_i²−G_ii)−(u/2)v(ξ²−s),
 R3=−u/6(ξ³−3sξ).
Exact local integrated higher cap by projection contraction:
 E||P R2+P R3||² ≤ ∫ [2g² tr G²+(u²/2)v² s²−2ug v ||c_g||²+u² s³/6].
Grid19³ >6R exact polynomial integration. Cross term retained signed; formula nonnegative positive Gaussian moment. Thus mean/linear exact projected energy and higher-chaos cap substantially sharper than entire unprojected F² cap. Mixed score exact:
 Eδb·∇log h = d·mean_score −Tr(Q_future^-1 A_future (B1−J)Σ A_futureᵀ).
Piecewise affine deterministic transitions via exact-form augmented/Van Loan matrix exponentials composed across all intervals. Both global baseline and updated evaluate same sharp cap with 2 Gauss nodes per each of8 segments. Numerical matrix arithmetic/quad nominal, not directed time/population proof.

## 2. All four results, no cherry selection
Energy cap integrated /4, nominal (F/R):
root1 global .16798688/.16626912 → updated .07785814/.07640500;
root2 global .18778470/.18390923 → updated .09266584/.09183574.
Mean+linear updated integrated residual only .00090279/.00090881, .00166792/.00164880，higher chaos remains .07695535/.07549619,.09099792/.09018694. Global conditional energy cap decreases 50–54%.

Nominal J_cap:
root1 −.16226068/−.16354956 → −.07693285/−.07639821;
root2 −.24635872/−.22919203 → −.09732966/−.09462704.
Combined conditional log p0+J lower:
root1 −11.69445200→−11.60490708 and −12.15125561→−12.06209555;
root2 −14.31588299→−14.21624999 and −13.54704147→−13.44477496.
All four +.0895–.1023 log (factor~1.09–1.11), whereas reducing energy by half did not give orders-of-magnitude denominator gain. Actual conditional log likelihood reference p0 changes slightly (some directions worse), therefore energy improvement alone not sufficient. Old frozen point tangent had worse combined bounds; one statistical update is better than global Hartree at these four comparisons, but only modest denominator improvement.

## 3. Scope
This establishes a concrete viable Gaussian reference family and sharper pointwise algebraic Wick cap, NOT true continuous population or compact-core uniform denominator. Two anchors are not actual stationary integration; numerical time/linear algebra lacks rigorous error, actual numerator signed likelihood and full KL upper not certified. No further update/node expansion given modest gain; no dynamic physical runs. Gate D NOT PASS.
