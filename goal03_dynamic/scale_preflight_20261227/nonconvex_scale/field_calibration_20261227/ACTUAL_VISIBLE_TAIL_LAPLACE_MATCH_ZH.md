# 从真实 tail sandwich 到可见条件物理漂移：非微扰大幅度 Laplace 判据
延续 ACTUAL_NONPERTURBATIVE_STEADY_TAIL_BARRIER。固定 finite R 真 active steady，原 camera 的线性可见 Fourier subspace L，hidden H=L^⊥，no new physical measurements。此为可检验的 actual conditional current qualitative criterion，非尺度指数。

固定 z∈L, z≠0，条件 X_L=t z，t→∞。令 w(z)=argmin_{w∈H} U4(z+w)，x̄=z+w(z)。U4 正且严格凸（finite Fourier nonzero polynomials），hidden Hess M=U4''_{HH}(x̄)>0，unique，smooth away z=0。实际 stationary log sandwich −U4+χ3+χ2−U2+O(||X||) 代入 hidden X_H=t w(z)+ξ。对 compact ξ，
 logρ(t x̄+ξ)=common(t,z)+t²[-½ξ^T M ξ+∇_H χ3(x̄)·ξ]+O_z(t(1+||ξ||³+||ξ||²+||ξ||)).
原因 U4 hidden first derivative=0; χ3 degree3。由 strict positive hidden Hess plus coercive quartic，先在 ξ/t small region 使用 quadratic gap、cubic derivative Lipschitz on annulus，outside 固定相对邻域用 quartic gap O(t⁴) dominate cubic O(t³)；由 Gaussian-completed square 得 ξ 条件 tail tight，任意固定 moments converge。于是 actual conditional
 X_H−t w(z) -> M^-1 ∂_H χ3(x̄)
in probability and moments。对 z 在离0 compact 可用 uniform Hess min 与 smooth transport，uniform. 不需要假定未知 ρ 的点态导数或 Gaussian conditional；误差 O(t) 小于 ξ concentration speed t²。

actual conditional low drift b_L：
 E[b_L|X_L=t z] = −t³∂_L U4(x̄)+t²[B2,L(x̄)−U4''_LH(x̄) M^-1 ∂_H χ3(x̄)]+o(t²)
uniform compact z away0. 真实 H、r drift 低阶，保留原 quartic。由 implicit minimizer derivative D_z w=−M^-1 U4''_HL, 
 ∇_z [U4(x̄)]=∂_L U4(x̄),
 ∇_z [χ3(x̄)]=∂_Lχ3−U4''_LH M^-1∂_Hχ3.
故 t² term 的非梯度 part 恰是 **V2,L(z)=B2,L(x̄)−∂_L χ3(x̄)**。它是 degree2，且 V2,L·∇_z[U4(x̄)]=0（transport v2·G=0, G_H=0）。

若实际 observed conditional current c_L=E[v_L|X_L]=0 恒成立，则 E[b_L|X_L] 等于 ∇log ρ_L，任闭合 smooth loop 上的循环积分为0。缩放 loop t z，消去 leading conservative term，再除 t³、取极限，得到 V2,L 保守。L 至少 real dimension≥3（原 camera 六），L∖{0} simple connectivity；V2,L 若 gradient 且 tangent to strict quartic levels，沿 −∇U4(x̄) 流其势函数不变，degree2/continuous extension to0 保证其 constant。因此
 **若能找到任一 z 使 V2,L(z)≠0，则实际 true conditional camera current 不可能恒零。**
这与 previous physical *full* coordinate current nonzero proof 不同，确实为投影后 qualitative criterion。尚未为实际 B 找到严格非零数值/符号 witness；可在最高 mode 单相位附近对真实 quartic transport linearize 推进。不同于固定帧距 KL 非零，更不是 uniform exponent。

对原 A，R-invariant visible z 的 unique minimizer 必 R-invariant，χ3 R-odd 与 physical B2 R-odd，因此 V2,L(z)=0 恒成立。故此 t² 判据**恰被实际 A parity 消除**，不能伪造 A 的非零；需要下一阶 χ2 与真实混合。此结论来自真正 stationary tail，而非人为 readout p。
Gate D NOT PASS；没有物理采样。
