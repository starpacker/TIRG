# 真 finite-u passive source 的 nonlinear-coordinate Ward：missing-noise 项与实际相机 readout 响应

原 M1 finite Galerkin, X real Fourier, φ field, P retained cutoff, physical potential U, L=DΔ_X−G·∇ (G=∇U), V_J=−2P(φ Kφ), β=P|∇φ|². 本证明是真 actual interacting passive base, not Gaussian. 为避免把 missing-noise stationary score 或 quintic 一概当无价值局域梯度，建立完整 finite-h observable mixed operator identity。数学 coordinate transform 只用于 derivation，不改原物理仪器、场、质量或时间。实际 acceptance 仍 frozen.

## 1. Quadratic coordinate and exact generator commutator

F(X)=.5 Pφ² vector, A_F=F·∇, M=DF=P(φ·) symmetric, Δ_X F=N e0. At finite cutoff exact
 [L,A_F]= W·∇+2D M:∇²,
 W=D N e0−M G+ Hess(U) F.
Expand
 **W=−β−(r/2)Pφ²+(u/12)Pφ⁴+D N e0+R_edge**,
 R_edge=(u/6)P[φ(I−P)φ³]−(u/4)P[φ²(I−P)φ²].
Proof: K F−M Kφ=−P|∇φ|² by Laplacian product, rF−M rφ=−r/2 Pφ², quartic Hess F−M G=(u/4)P[φ²Pφ²]−(u/6)P[φ Pφ³]. Both sharp cutoff terms kept.

Missing-noise tangent N_miss=−2D M:∇² therefore
 **N_miss=−[L,A_F]+W·∇.**
This is a mathematical generator tangent, not finite-amplitude allowed negative diffusion. For rigorous finite-R differentiation may use bounded smooth coordinate cutoffs F_Rc and positive reversible mobility tangent local, then send cutoff→∞ on actual quartic tails; direct raw polynomial identity alone does not make global T_ε=X+εF bijective.

A related exact check:
 Q_mob=2D M:∇²+2(D div M−M G)·∇.
 Q_mob−[L,A_F]=∇(D N X0−F·G)·∇, stationary reversible mobility vs coordinate differs by pure gradient. Coordinate pushforward stationary score s_coord=−div_μ F=−N X0+F·G/D; correctly Q_mob score zero. This confirms sign conventions and exhibits actual quintic/projector pieces inside s_coord.

## 2. Full fixed-h mixed observable Ward (all time placements)

Let T_ε be coordinate map generated infinitesimal F. The generator of transformed process Y=T_ε(X), same physical law in different coordinate, is T_ε^* inverse L_j T_ε^* where L_j=L+j V·∇, any physical active V (e.g. V_J). Expansion
 L_{j,ε}=L+j V·∇+ε[L,A_F]+j ε[V·∇,A_F]+....
Initial stationary law transforms too; using same readout function O evaluated on Y gives actual original-path expectation E_{L_j} O(T_ε(X_0),...,T_ε(X_T)). For differentiable stationary finite-frame test (bounded smooth detector conditional likelihood or polynomial with actual moments), define
 L_V(O)=∂_j E_{L+jV} O|0,
 M(V,R;O)=∂_j∂_ε E_{L+jV+εR} O|0 (complete stationary+all semigroup placements; if R formal use valid tangent).
Then exact:
 **M(V,[L,A_F];O)= L_V(O'_F) − L_{[V·∇,A_F]}(O)**.
Here O'_F=Σ_frames F(X_t)·∇_{X_t}O, derivative of actual observation functional. For detector, differentiate actual conditional noisy likelihood; not changing noise protocol, only mathematical chain rule inside expectation.

Consequently true missing-noise mixed response
 **M(V,N_miss;O)=−L_V(O'_F)+L_{[V,A_F]}(O)+M(V,W;O)**.
This is a complete finite-h operator identity at passive base, not simply changing stationary score without propagation. In actual even movie O, F quadratic and O'_F has odd spin parity; first current V odd-source detection may therefore be nonzero. In particular for b,c power arrow,
 Ẋ_i=2 Re(\overline{X_i}F_i),
 O'_F=Ẋ_b(0)S_c(h)+S_b(0)Ẋ_c(h)−Ẋ_c(0)S_b(h)−S_c(0)Ẋ_b(h).
These extra thermal Fourier coordinates F_i contain low hidden triads and high pairs; actual high conditional slow-thermal analysis can pay part, but low hidden readout derivative must not be discarded.

## 3. Physical commutator explicit (not guaranteed gradient)

For V=V_J=−2M Kφ, first-order Lie commutator drift G_comm=DF V−DV F:
 **G_comm=−2 M² Kφ+2 P(F Kφ)+2 M K F.**
For unprojected smooth continuum field, reduces φ² Kφ−2φ|∇φ|². The scalar quartic-gradient derivative of ∫φ² |∇φ|² is 2φ²Kφ−2φ|∇φ|²; thus G_comm=½∇(∫φ²|∇φ|²)−φ|∇φ|² (plus exact retained projection differences), residual not automatically reversible. Its direct actual first-odd-current observable response remains separate. Exact retained formula should be used for original sharp cutoff.

## 4. Interpretation: not yet a Jp theorem

This reorganizes actual missing-noise/coordinate terms into explicit camera thermal readout response, actual commutator drift, and known local gradient+edge tangents. It does NOT supply a free elimination of pure J²: substituting the mobility identity can return tautological original source; local field/mass calibration needs actual dynamical F_H etc, not chosen via arrow. Also s_noise stationary score and full generator mixed M are distinct objects, cannot substitute without accounting changed diffusion/current. The value is an exact directional whole-movie target involving low observed thermal Fourier coordinates and true commutator instead of arbitrary global noise derivative. Original u=1 critical fixed drive, actual p normalization and relative propagation remain open, zero acquisition, Gate D NOT PASS.
