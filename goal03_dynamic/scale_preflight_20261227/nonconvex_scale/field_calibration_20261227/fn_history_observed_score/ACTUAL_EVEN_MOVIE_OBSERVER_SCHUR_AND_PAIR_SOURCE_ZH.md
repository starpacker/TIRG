# Actual even-movie bilinear score: exact observed source, Schur cancellation and finite-h pair reachability

Mathematics-only. True finite Galerkin passive μ, additive diffusion D, reversible L=D(Δ−G·∇), G=−b0/D=∇U/D. Source V first-order drift, Ls=div_μ V, j=B−D∇s solenoidal for physical direction. Y sign-even observed movie with independent reversal-equivariant detector. A bounded sign-even time-odd test, original pair b,c within this class after detector averaging. No actual fixed-drive Taylor uniformity or new samples. Form identities below assume finite-R relevant Poisson domains (bounded A and polynomial drift with existing confinement; otherwise read in weak form/core via truncations); no uniform low gap asserted.

## 1. Actual observable-specific gradient source representer

From root exact even-movie kernel, ℓ_A(s)=E[A 𝓑_Y(j,s)]=E[A H_o(j) H_e(s)]+½E[A(w(X0)−w(XT))], Lw=j·∇s. Define Z=A(Y)H_o(j), α_t=E[Z|F_t] with independent detector noise revealed at0 (or orthogonal additional martingale). Write dα_t=k_t·dW_t. Since H_e=s(X0)+√(2D)/2∫∇s dW, the first term is E[a s]+E[b0·∇s] with

    a(x)=E[Z|X0=x],
    b0(x)=√(2D)/2∫₀ᵀ E[k_t|X_t=x]dt.

Bounded A, H_o∈L² imply α martingale well-defined. β(x)=½(E[A|X0=x]−E[A|XT=x]) centered. By reversible L and w equation, boundary =E[(L^-1 β)j·∇s]. Thus

    b=b0+j L^-1β, r_A=a−div_μ b (center constants), ℓ_A(s)=<r_A,s>.

Solve −L Φ_A=r_A in actual form domain. Then for Ls_V=div_μ V exactly

    ℓ_A(s_V)=<V,∇Φ_A>.

This is a genuine reachable signed observer source; depends on j and A but not choice of s_V. General energy fee isn't needed to identify the pairing. Relative bounds between two physical scores can be phrased directly in their signed source projections for the same A (or supremum over bounded A). This is not proof of smallness.

## 2. Exact low score decomposition with one combined Schur defect

Split actual passive x low,y high; P condition on x, Q=1−P. L_H conditional high, L_l marginal low. Let χ_H clamped score L_Hχ_H=div_{μ,H}V_H, centered Pχ_H=0; w=Qs_J−χ_H,s_l=P s_J. By previous full score lift (now D included), P v_l=V_inst−D∇_l s_l−D Cov(w,G_l|x), V_inst=P(V_l−D∇_lχ_H). Stationarity of true marginal current gives L_l s_l=div_{μ_l}(V_inst−D Cov(w,G_l)). Choose actual independent low field score s_p=X0/D (or other low potential source), coefficient κ from physics not observed fit. Put −L_l φ_l=P r_A as low form equation. Then exact

    ℓ_A(s_J−κs_p)=<V_inst−κD∇s_p,∇φ_l> + <χ_H,Qr_A> + <w,F_A>,
    F_A=Qr_A−D Q(G_l·∇φ_l)=r_A+L φ_l ∈Q.

Here D factor arises from P∇_l w=Cov(w,G_l). QLφ_l=−D Q(G_l·∇φ_l); signs checked. Hidden direct observer coupling and induced low marginal flux are **combined in F_A before absolute values**. Clamped high term =<V_H,∇_H(−L_H)^−1Qr_A>. For w use exact Schur low gradient elimination with form a=D E|∇|², S on Q retains low residual derivatives, S≥D η. Let U_l=V_l−D∇_lχ_H, U_s=Π_sol P U_l, U_fluc=Q U_l, F_U=Q(G_l·U_s). Then

    <w,F_A>=<U_fluc,Q∇_l S^-1 F_A>+<F_U,S^-1 F_A>.

No extra D in these source pairings because w equation uses form a and source <U_l,∇q>. D in definition of F_A accounted above. This identifies two specific reachable hidden corrections, not full norm ||U_l||. If r_A=−Lφ_l for a low φ_l, F_A=0 exactly, so w cancels irrespective of size. Thin shell n² clamped residual curvature applies to first low source only at fixed bounded low background; cannot silently apply to all retained low configurations or these hidden projections.

Actual full local cubic probe s_ε=∫φ³/(3D) is equivalent in this observed signed kernel to physical field: ℓ_A(s_ε+(2r/u)s_H)=0 by exact zero-mode translation Ward and mixed J derivative at passive point, original nonzero Fourier camera. The induced kinetic mixed term is gradient and passive arrow-null. A low-truncated cubic potential is not same as full cubic; high-inclusive difference remains in this ledger. This is independent physical normalization, not choosing κ to fit observed result.

Pure J exact V_J=∇Φ_sym+V_cross with Φ_sym=−(2/3)∫φ²Kφ, V_cross one-form −(1/3)Σ_{ijk}(K_j−K_i)c_ijk X_k(X_j dX_i−X_i dX_j), by symmetric cubic algebra (negative root original area/g). Thus observer source pairing involves signed cross-shell areas of reachable gradient, same-shell differences zero. At x_low=0 actual safe thin shell, all-high physical scaled remainder norm O(n²): K'−K_* on shell O(n), pointwise variance proxy of ψ O(n), of (K'−K_*)ψ O(n³); actual concentration and Cauchy of fourth moments give product L² O(n²). This prices that particular high contribution O(n²)||∇_H Φ_A||, not cross-shell triads with retained high-ish low legs. To compare to generated local Θ(ũ n) times independent physical p response needs a relative reachability bound on ||∇_H Φ_A|| and nonzero p denominator. Not proven by shell energy alone.

## 3. Actual finite-h pair source via signed semigroup, no time derivatives of source

For detector-averaged pair A=f(X0)g(Xh)−g(X0)f(Xh), f,g bounded smooth sign-even camera functions; sums over pairs by linearity. P_t=e^{tL}; T=j·∇ skew. K_t=∫₀ᵗ P_{t-v} T P_v dv skew. Then exact r_pair:

    r = f K_h g−g K_h f − L U_h − T L^-1 Z_h,
    U_h=∫₀ʰ[(P_{h−t}f)(K_t g)−(K_{h−t}f)(P_tg)]dt,
    Z_h=fP_hg−gP_hf (centered by reversibility).

Proof half-density generator transform: K_ε=L+ε(B+T)+ε² K2, B=−Ls/2 multiplication; antisymmetric coefficient of K2 is T2=−D∇w·∇−j·∇s/2, divergence relation Lw=j·∇s. Endpoints √h_density f,g yield <s,fK_hg−gK_hf>. Ordered B,T double insertion equals −<Ls,U_h>=−<s,L U_h> using skew K_t and both orders. T2 pair is −D∫<∇w,U∇V−V∇U>dt (U=P_{h−t}f,V=P_tg); IBP yields ∫<w,U LV−V LU>=<w,Z_h>=−<s,T L^-1 Z_h>. Thus exact finite h, no small-time assumption. This coefficient of E_ε A equals ℓ_A(s) (A reversal-odd; forward-reverse half difference factor correct).

## 4. Schur defect of temporal source and actual reachable propagation condition

Write A0=−L, C=P A0 P, B_c=P A0 Q; S=A_Q−B_c* C^-1 B_c in form sense from exact low score elimination. For r_A=A0 Φ_A and φ_l=C^-1 P r_A, exact Q identity

    F_A=r_A−A0 φ_l=S QΦ_A,
    ||F_A||_{S^-1}=||QΦ_A||_S=inf_{ℓ low}||Φ_A−ℓ||_{A0}.

In particular for temporal term r=A0 U_h, S^-1F_A=Q U_h exactly; its signed hidden correction equals s(w,Q U_h), not separate high inverse and low score absolute products. If U_h is low-only, this hidden correction exactly zero. This is actual reachability metric for finite-h score rather than generic full path energy.

Can isolate necessary source estimates for actual low f,g propagation. Let u_t=P_t f, v_t=K_t f (use separately f,g). Q u0=Q v0=0. The exact closed Q equations with low feedback are

    Q u_t=−∫₀ᵗ e^{−(t−s)A_Q} B_c* P u_s ds,
    Q v_t=∫₀ᵗ e^{−(t−s)A_Q}[Q T u_s−B_c* P v_s]ds.

A_Q≥Dη via conditional gap preserves all retained low derivatives. Energy for zero initial ∂q=−A_Qq+F gives ∫||q||²_AQ ≤∫||F||²_AQ^-1 (and terminal ||q||²≤same integral). Actual B_c* P u=D Q(G_l·∇_l P u). Thus high gap prices only reachable low prediction-force and conditional current Q T u, not all retained low modes. If their actual relative source norms are small, get small energy leakage. For U_h, compare product terms to low products (P u)(P v): exact difference (P u)Qv+(P v)Qu+Qu Qv; apply product energy to this chosen low approximant before Q projection. Bounded u_t by Markov contraction, v_t and gradient products still require directional moments; not obtained from static high gap. Residual pair source fK_hg−gK_hf−T L^-1 Z_h separately needs observer-specific Schur defect. No blanket adiabatic assumption. This is explicit finite-h mathematical target, not proof of actual smallness.

For relative p dominance use independent physical p response denominator e.g. A*=sign 𝓑_Y(j,s_p), bounded time-odd, so ℓ_{A*}(s_p)=||𝓑_Y(j,s_p)||1 if nonzero. Need transfer lower bound on this denominator AND upper signed residual from §§2–4. Gaussian matched pure J² counterexample shows neither follows from symmetry/static match alone. No actual full critical theorem, no Gate D PASS, no new samples.
