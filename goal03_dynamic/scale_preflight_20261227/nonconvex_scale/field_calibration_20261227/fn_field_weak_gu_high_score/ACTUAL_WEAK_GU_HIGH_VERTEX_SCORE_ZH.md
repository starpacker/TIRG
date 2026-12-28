# Gaussian weak g² 双功率有限三模支持与实际 quartic u 切向高壳 vertex mixing

Original physical quadratic active β_k=Σ_{p+q=k}(-9 p·q)X_pX_q, engineering K_k=9|k|², finite retained sphere. Fixed h=.004, no physical acquisition. Gaussian reference q_k=K_k+m>0, Gibbs at u=0, physically stabilizing positive m reference; actual negative-mass full interaction cannot be reached by this expansion without separate proof. Formal/analytic weak Taylor where response domain exists; no full u=1 or actual critical extrapolation. Parent causal tree proof verified.

## 1. Independent exact Wick operator proof at order g², any h

L0 Gaussian OU, μ0 Gaussian, V=β·∇, distinct nonzero nonparallel Fourier powers f_b,f_c centered (rank2 Wick, L0 eigen −2q_b,c). Because β_i(p,q) has zero coefficient when either input is zero, Vf_i is pure neutral rank3 Wick, every triad contains ±i and no zero leg. Potential rank1 contractions would require an X_i partner in β_i with other input0, coefficient zero. s1 weak active stationary log score solves L0 s1=div_μ0 β=−V†1, consists of rank3 plus possible linear zero-mode. V† f=−Vf−f div_μ0β.

At order g², stationary lag pairing consists of double Dyson (V,V), one Dyson with s1 initial tilt, and s2 initial density term. Double Dyson core <f_b,V P_τ V f_c>=<V† f_b,P_τ V f_c>; only rank3 of V†f_b overlaps. From −Vf_b already contains b; from f_b cubic term one cross contraction leaves a rank3 triad containing b (both contractions would rank1); from f_b×linear zero rank3 only b,−b,0, cannot overlap Vf_c. Therefore only neutral triads containing ±b and ±c and third ∓(b±c). One Dyson with s1 f_b same Wick argument. For static s2 term use stationarity:
 <s2 f_b f_c>=<s1 V(f_b f_c)>/[2(q_b+q_c)],
since f_b f_c pure rank4 eigen. V product=f_b Vf_c+f_c Vf_b. Rank3 from single contraction requires both b,c, rank1 from double contraction impossible (Vf_c neutral cannot contain b,−b and nonzero c). Thus same finite triad support. Disconnected means removed in covariance, independent detector powers add conditional constants only and don't alter b,c cross. Root general causal proof includes zero in support; for exact physical dot-product vertex the zero-leg cases vanish. This is rigorous reference support for any h, not actual quartic interaction.

## 2. Charge no longer excludes high at g²u: concrete connected tree

At one additional quartic perturbation (cubic drift), take S_b^g leaves (−b,k,b−k) from external Z_−b times X_b^g(k,b−k). Take S_c^{gu} as Z_c X_−c^{gu}, with ACTIVE root −c from inputs a=b−k−c and j=k−b. Inside X_a^u, quartic leaves (b,−k,−c). Wick contract external Z_c with −c leaf internally, and remaining three charges (b,−k,k−b) cross all three S_b leaves. All modes retained for arbitrary high k sufficiently away cutoff boundary, coefficients of both active vertices ∼−K_k in dot products nonzero, quartic coupling nonzero. This connected diagram links different observed b,c active triads via quartic vertex containing both low charges and high line; not mere isolated diagonal tadpole. This proves charge/Wick selection alone cannot restrict order g²u support to finite low triads or diagonal self energies. It does not prove nonzero full antisym after all time integrals, because other diagrams may physically cancel.

## 3. True passive quartic derivative of physical weak-active score

More concrete high-loop calculation in actual physical source (not arbitrary toy). Let μ_u exact passive Gibbs with potential U0+u/24∫X⁴ at fixed positive reference mass m. L_u=L0−u/6 C·∇, C=P_ret X³. Let s(u) actual weak-g score of active physical β relative μ_u, centered, satisfying
 L_u s(u)=div_{μ_u} β.
At u=0 write s0=s(0), v0=β−∇s0 true Gaussian solenoidal projection. Differentiate at u=0 (scalar constant in score irrelevant):
 **L0 s'_u(0)=−(1/6)〈C,v0〉.**
This is exact true passive response tangent; no new physics. For physical path r'(0)=−EZ_γ/2 (normal-order mass counterterm, NOT assumed actual calibration), right side becomes −〈P_ret :X³:,v0〉/6, since C=:C:+3EZ_γ X. A physical uniform H derivative adds gradient score/constant effects and is distinct.

### Exact Gaussian quadratic current coefficient

For neutral triad a,p,−k with k=p+a, β_k(p,a)=(K_p+K_a−K_k)/2=Ksum/2−K_k. Weighted divergence cubic −Σ q_k X_−k β_k, OU inverse divides by Q=q_p+q_a+q_k; gradient of symmetrized cubic score yields weighted mean of the three vertex coefficients. Thus v0 quadratic normal coefficient
 c_k(p,a)=\bar K−K_k, \bar K=(q_p K_p+q_a K_a+q_k K_k)/Q.
Normal quadratic expansion valid since E v0=0 by true div_γ v0=0 tested with linear coordinate; possible zero-mode constant precisely normal ordered. No Gaussian dynamics assumed beyond actual u=0 reference.

### One-cross-contraction rank3 high vertex

In 〈P_ret :X³:, v0〉, rank3 Wick component arises from one cross contraction between cube and quadratic. For low external ordered a+b+c=0, choose v0 output k=p+a, inputs p,a; cube output −k from −p,b,c; contraction covariance 1/q_p. Two choices quadratic leg and three cube legs give factor6. Source −1/6 cancels that factor. Therefore the exact low rank3 source polynomial contribution from high internal pair region H (both p,p+a∈H) is
 −Σ_{a+b+c=0 ordered low} F_H(a) :X_a X_b X_c:,
 F_H(a)=Σ_{p,p+a∈H} q_p^-1 c_{p+a}(p,a).
Ordinary cubic tadpole 3EZ_γ 〈X,v0〉 is a separate mass term if mass path fixed. This cross vertex is not diagonal tadpole.

Pair p↔−p−a (same set for inversion-symmetric H), k'=−p, Q unchanged. Exact
 q_p^-1 c_k(p,a)+q_k^-1 c_{−p}(−k,a)
 = (q_a/Q)[(K_a−K_k)/q_p+(K_a−K_p)/q_k].
**Strictly negative for both high p,k with K_p,K_k>K_a.** Therefore F_H(a)<0 whenever eligible pairs exist. This shows actual physical u-derivative of static score has a nonzero high cross-vertex source before possible addition of mass tadpole/other directions. It is not inferred from one incomplete movie diagram. L0 inverse on low rank3 eigenvalue −Q_low changes sign of resulting score coefficient.

## 4. Leading local cubic gradient and high boundary correction

For broad safe high annulus H with p,k~R and fixed low a,m, pair identity gives
 weighted c pair = −(q_a/2)(1/K_p+1/K_k)+O_a(R^-4).
To verify: dropping fixed m,Ka from high denominators makes error O(R^-4); leading −q_a(Kk/Kp+Kp/Kk)/(Kp+Kk) differs from −q_a(1/Kp+1/Kk)/2 by −q_a(Kp−Kk)^2/[2 Kp Kk(Kp+Kk)]=O(R^-4) for fixed shift a. Sum over paired p region (half factor) gives
 F_H(a)=−(q_a/2)Σ_{p,p+a∈H}1/K_p+O(R^-1).
Missing fixed-charge boundary count O_a(R²), each high 1/K~R^-2, so write S_H=Σ_H 1/K_p≈R and
 **F_H(a)=−q_a S_H/2+O_a(1).**
Sym over low neutral a,b,c gives source coefficient +(q_a+q_b+q_c) S_H/6 +O(1), hence low quartic score derivative coefficient
 **s'_u(0) rank3 high-cross leading =−(S_H/6)∫ :X_low³: + boundary O(1)**,
with finite fixed low set and ordered polynomial conventions. This leading vertex correction is genuinely local cubic potential (gradient score), relative boundary O(R^-1) for broad H. For thin H use exact sum and boundary comparison; do not falsely use S_H~R then.

This clarifies actual perturbative physical mixing: high source not absent, but leading contribution may be a gradient/static score renormalization. Mass tadpole normal ordering would remove separate 3EZ〈X,v0〉 term, not this cross term. Independent physical mass/field Schur might mix with this contribution but has not been proved to remove it; local cubic potential is not automatically expressible as mass/field gradients. At order g²u movie it may enter s1×v1 and v1 corrections. Full finite h dynamic signed cancellation, actual u=1 continuation, critical renormalized p/J still unpaid.

Zero new physical integrations; no fixed model perturbation run. Gate D NOT PASS.
