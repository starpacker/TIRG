# 夜间并行轮 18：真实 weighted spectral Gram 关闭最深窗 β=.65 全 active 高并集直接响应；B 真微时窗的定量非零

**Gate D OPEN。** 最深原 zero-field τ≥−.234 的高并集 signed direct response 证书迅速从 β=.845 降至 **β=.65**（高并集占 retained sphere 体积约 72.54%），严格 M0>.002。β=.75/ .8 还获得 >.02/ .03 恢复余量。真实 endogenous low history 仍未闭合。原 model、固定驱动、五帧 h0=.004 都不变；零新积分。

## Gate 1 — 使用 product 的真实低频分量，不把整个乘积当作 cutoff 2 的最坏高频

沿 826822c / ROUND17 的完整 actual adjoint response。记 e=M0−τ=〈fX²,v〉/6，χ=T*(B−D_a),v=f−χ，P0=E||Xv||²，Q0=E||v DX||²，x²=E〈χ,Cχ〉，p²=P0/6，z=E f²||X||²，B=fP_H X²/6，C=9K_H+τ。原 subtract energy identity
```
Q0=||D(Xv)||²−P0+6e+6(d_K−d0)
  −6||(I−K)^.5 C^.5 χ||²−12a〈v DX,D(I−K)χ〉.
```
这里 f 空间常数，v包含 f−χ，χ only high retained. **关键遗漏的正项：fX 全在原物理 cutoff P 内**。因此 6e=〈fX,P(Xv)〉，by Cauchy ||P(Xv)||²≥36e²/z。由于 Xv 最大 support 2，
```
||D(Xv)||² ≤4P0−3||P(Xv)||² ≤4P0−108e²/z.
```
对原 active cross same square completion 得 actual
(1−6a²δ²)Q0≤3P0+6e−108e²/z, δ²=(1−β²)/(9−t/β²).
继而旧 e bound 改成
```
e≥p²+x²−sqrt(k2) x sqrt(3p²+e−18e²/z).
```
括号为非负（来自 actual Q0 bound）。取 theta>3k2/4, theta<1, ell=k2/(4theta)，Young + actual p²≥6e²/z 得
```
(1+ell)e≥(1−theta)x² +6e²/z.
```
原 (1−3ell)6/z 系数的损失**精确抵消**。以上全是实际 active dχ 插入，不是 Gaussian、passive 或忽略返回的低阶展开。

进一步利用 exact weighted Gram，不仅使用最小权3：
```
(6e)^2 ≤ z_w 〈P(Xv),(4−K)P(Xv)〉,
z_w=E f²〈X,(4−K)^−1 X〉 ≤ z/4+G/12=(3z+G)/12.
```
最后 bound 由 spectral k∈[0,1] 上凸函数 1/(4−k)≤1/4+k/12。于是 ||D(Xv)||²≤4 P0−36e²/z_w，原完成平方给 (1−6a²δ²)Q0≤3P0+6e−36e²/z_w。Young 之后严格更强
```
(1+ell)e ≥(1−theta)x² +
 [6/z + ell (72/(3z+G)−18/z)]e².
```
括号增量≥0（G≤z）。同时保留 ROUND17 actual source Y_H upper 与 x²≥(z−6e)²(9β²−t)/Y_H；因此同一个 e∈(0,t+M0_margin] 上严格做区间最小化。

**Exact interval certifications**（未新增物理轨迹）：
- 2D z,t 且第一版 low projection Gram: β=.75/.78/.8 的 .002 通过，β=.70/.65/.60 未排除；β=.8 margin .020 通过。
- 2D weighted Gram: β=.68,.70,.72,.73 的 .002 通过；β=.65 未排除；β=.75 .020、β=.8 **.030** 通过，.040 未排除。
- **5D joint λ,t,m,G,Y**：不使用任何 D_force upper 假设。加回 ROUND15 actual shared trace dual, true mean residual, radial second bound, R mean+Gram, Agrad and Y_H joint bounds; 1024 exact outward spectral cells. β=.66 margin .002 7488 boxes PASS min contradiction .0000211776；**β=.65 margin .002 9114 boxes PASS min .0000857199** (2264 direct signed, 1495 mean and further moment exclusions), max depth35. β=.64/.62 attempted, not completed within this round, no claim. All positive and completed negative runs saved; interrupted runs not scored.

This now covers 72.54% of actual retained high sphere, substantially broader than ROUND17. It is a necessary **direct prescribed-complement tangent restoring** margin in the actual weighted regular limit; genuine endogenous low histories can still cancel the residue. No criticality/no-go asserted.

## Gate 1 / 3 — exactly where endogenous low-history response needs to enter

In the same actual linearized high tangent computation, allow a nonzero prescribed perturbation w_L of the remaining nonzero lower modes, besides q perturbation f. The high tangent is w_H=T(−B+P_H Db w_L), using same zero-initial retarded boundary. Scalar weighted actual q drift response with direct adjoint χ as above:
```
〈f, δ b_q〉= −M0 + 〈P_L Db* v,w_L〉, v=f e0−χ .
P_L Db* v = −P_L(X² v)/6 −2aP_L D·(v DX).
```
Here commuting kinetic/mass term vanishes on the low nonzero projection because v only has q and high coordinates. Sign of adjoint active divergence follows spatial IBP. Thus any actual response representation by this tangent decomposition with negligible boundary/remainder that cancels restoring must obey
```
M0−o(1) ≤ (sqrt(P0)/6) ||X w_L|| +2a sqrt(Q0)||D w_L|| .
```
All norms in same actual probability/time/spatial weighted computation. Translation invariance of f(q)-weighted background, equivariance of χ solving its unique high adjoint equation, and nonzero charge imply expected vector P_L Db* v has no nonzero-mode mean (at each time). Hence a deterministic nonzero-wave low perturbation independent of actual microscopic history cannot contribute via its mean pairing; **endogenous alignment of lower-mode response with actual high/low composite force is necessary in this tangent route**. This is an exact bridge *target*, not a proof that actual conditional stationary response is given by a prescribed tangent. The latter and boundary/old-history/finite-secant error remain unpaid; ROUND16 source-composite divergence and ROUND17 entropy criterion are relevant.

## Gate 2 — true B protected short-lag mixed coefficient has a volume-uniform physical remainder modulus

ROUND10: original actual fixed drive finite R B three-frame antisym contrast Δ_h (physical lag h=s units) has mixed derivative
M0_B=2sqrt(2)a S_c/(V R²)>0.
Exact M(t,s)=〈b_i*,P_t(ψ_c P_s b_j)〉−swap. Prior norm bound becomes quantitative using actual original projected-force all fixed-order moment bounds (a27605f archived force.md, e349f1b), not a local Gaussian approximation. For any single unit real Fourier mode e_j, both e_j and scaled gradient are uniformly bounded. Explicit b derivative gives
```
||∇_state b_j|| ≤ 9+|τ|+||X² e_j||/6+2a||DX·De_j|| .
L b_j =〈∇ b_j,b〉 +(1/V) Δ_state b_j.
```
For a nonzero j, Δ_state cubic term =−N ψ_j/3, active term zero by real paired basis Σ|De_i|²=TrK constant; hence (1/V)Δ_state b_j=−n ψ_j/3. Original all fixed p moments of ||X||₄, ||b|| (from projected cubic force bound) and ||DX||₂ give uniform in R ||L b_j||_{L^p(ρ)}<C_p. Likewise
```
L(ψ_c b_j)= b_c b_j +ψ_c L b_j +(2/V)〈e_c,∇ b_j〉,
||L(ψ_c b_j)||₂≤C,
||b_i*||₂≤C.
```
The last uses actual directional backward drift variance equal expression E b_i²−4DΛ_i+4D² I_i and actual score cap, or aggregate true backward force norm. Stationary generator Duhamel and Holder (L²/L⁴):
```
||P_t(ψ_c b_j)−ψ_c b_j||₂≤Ct,
||ψ_c(P_s b_j−b_j)||₂≤Cs.
```
Thus **|M(t,s)−M0_B|≤C(t+s)** with finite R-independent C in original bounded τ range, all active drift INCLUDED. This yields a genuine finite-R nonzero interval with polynomial lower radius. Actual S_c≥1/(25V) from directional Fisher ⇒ M0_B≥c R^-8; choose physical h≤c0 R^-8 (constant c0 conservative from above uniform moment budget). Then M≥M0_B/2 over [0,h]², and Δ_h≥(M0_B/2) h². No new physical lag selected or measured. For original frozen h_R=.004R², sufficient uniform condition would instead be h_R C_R<M0_B/2 where C_R is the exact directional derivative norm sum above; uniform C bound insufficient by many powers. **Frozen lag .004 remains unproved**; this is a quantitative structural theorem, complementary to ROUND17 qualitative analytic generic lag.

## Gate 3 — explicit microscopic detectability, not the desired correlation-time information exponent

At mathematical h=c0 R^-8 the protected contrast is ≥c R^-24. Original Gaussian readout in physical ψ coordinates has noise variance O(1/R); cubic contrast unaffected by independent noise on its three distinct modes. True witness second moment bounded uniformly using actual fixed-order moments. Cauchy against triangular discrimination yields I_B(h)≥c R^-48, and the antisymmetric cubic statistic's sign on n independent movies has each error O(R^48/n) by Chebyshev (choose sign convention, original time reversal flips the statistic). If actual static critical S_c∼R^(-1−η) and true standardized sixth moments, η≥0, micro h∼R^(-6−η), contrast ≥c R^(-18−3η), witness physical noise second moment O(R^-3), giving lower ≥c R^(-33−6η) and corresponding sufficient independent repetition order. These bounds are far too weak for the macroscopic fixed-frame θ target and use a different analytical lag; no actual acquisition, redefinition or acceptance credit. They identify why uniform drift bound alone cannot establish the original critical information exponent: one needs the genuine rescaled finite-gap **relative** propagation closure, not just smoothness and bare nonzero curl.

Three gates OPEN. Next target actual low-history alignment / high-high composite bound, and actual frozen-time direction-dependent spectral propagation/physical clock. 
