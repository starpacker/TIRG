# Actual hidden-source polynomial change of observable: exact gradient cancellation to second order
2026-12-30 original fixed-drive M1, continuous zero field. This is an exact finite-dimensional Galerkin generator identity, not an expansion of the dynamics or an unprojected Cole–Hopf approximation. It localizes the amplified-source debt to reaction moments and a third-order active term, without assuming high-band contraction. No extra physical sampling.

## 1. Actual nonzero-mode moment ledger
Use c=a/9=.02/√(1/3)≈.034641, η=ψ−q, A=∫η², C=∫η³, G=∫|Dη|². Let P_H project onto every original nonzero real Fourier mode, n_H=dim(P_H), D_*=∫η⁴, B=||P_Hη²||², E_*=∫(P_Hη²)η³, R_2=∫(P_Hη²)|Dη|², G_1=∫η|Dη|². All integrals are normalized Haar averages on the original Fourier sphere. Denote the actual physical-time generator by L.

Since η itself is in the hidden subspace, projecting the nonlinear drift does not affect its inner product with η. In the η² inner product the projection MUST be retained. Direct Itô and integration by parts give
$$
 LA=-18G-2\tau A-\tfrac19(3q^2A+3qC+D_*)+2aG_1+2n_H/V,
$$
$$
 LC=-54G_1-3\tau C-\tfrac16(3q^2 C+3q B+E_*)+3aR_2.
$$
The second Itô correction equals (6n_H/V)∫η=0 because the sine/cosine basis square sum is exactly n_H at every spatial point. In the reaction term ∫P_Hη²(q+η)^3 the constant q³ vanishes by the nonzero-mode projection, and ∫P_Hη² η²=B.

## 2. An observable, not a new physical simulator
Define the hidden-only polynomial f=c A/2+c² C/6. In Lf the G_1 coefficients are ca and −9c², exactly equal and opposite. Therefore the actual H_m=aG−C/18−mA/6 satisfies
$$
 H_m+Lf = R(q,\eta)+c n_H/V,
$$
$$
 R=-C/18-mA/6-c\tau A-c^2\tau C/2
 -\tfrac c{18}(3q^2A+3qC+D_*)
 -\tfrac{c^2}{36}(3q^2C+3qB+E_*)+\tfrac{a c^2}{2}R_2.
$$
All explicit G and G_1 disappear. This is exact even when a=.18√3 is held fixed. The only explicit gradient-quadratic active term in the residual is a c² R_2/2=a³R_2/162, numerical coefficient ≈1.87×10^-4. Do NOT delete the projection-dependent fifth-moment E_*; this would artificially remove a real interaction. This is not the full physical entropy-production scaling.

Uniform actual Q4² moments imply E||∇f||²=O(1), Var f=O(1): ∇f=cη+c² P_Hη²/2. Also |R_2|≤||η²||₂||Dη||₄²≤C_B||η||₄⁴ by the original-band Bernstein derivative bound (smooth Fourier cutoff, no Lp bound on the sharp spherical projector needed). Thus ||a³R_2/162||₂≤C a³ uniformly in R. That is an amplitude bound, not an O(V^-1/2) fluctuation bound. No unverified uniform spatial sixth moment is used.

## 3. Slow growing source must survive this exact cancellation
The real semimartingale f has martingale instantaneous mean-square rate (2/V) E||∇f||². For the two-sided stationary time-frequency projection Π_Ω onto |ω|≤Ω,
$$
 \|\Pi_\Omega\delta Lf\|_2\le\Omega\sqrt{\operatorname{Var} f}+
 \sqrt{\frac{2\Omega}{\pi V}E\|\nabla f\|^2}.
$$
Prove by deterministic time convolution of df=Lf dt+dM. The derivative of the convolved f has L² norm bounded by Ω times its norm; martingale time-tone power is white at its second-order intensity by orthogonality of disjoint increments, without independence from f. Smooth cutoffs and L² limits justify sharp projection.

Consequently if an actual critical candidate has χ→∞, slow q spectrum, S→0 with VS²→∞ and P(j)=O(1/V), take Ω=V^-1/4. Existing current/variogram identity ensures the fraction of q power outside this band is o(1). The previously established actual signed cross lower then gives
$$
 \liminf \operatorname{Re} E[(\Pi_\Omega W)^*\Pi_\Omega\delta R]/S\ge d
$$
on the corresponding fixed-m restoration window. Here the Lf projection is o(√S) since Ω²=o(S), Ω/V=o(S). Thus the large low-frequency gradient-energy contribution cannot by itself explain critical amplification: the transformed polynomial reaction residual must also carry the actual positive low-frequency return. This is a genuine new necessary condition on the actual fixed physical drive, not a claim the residual is small or that criticality is excluded.

## 4. Explicit transformed restoring correction
Let q'=q+f (new observable only). Its martingale gradient has zero-mode part 1 and hidden part ∇f; its drift is
$$
 Lq'= -\tau q-q^3/18-q A/6-C/18-c\tau A-c^2\tau C/2
 -c(3q^2 A+3q C+D_*)/18
 -c^2(3q^2 C+3q B+E_*)/36+a c^2R_2/2+c n_H/V .
$$
Differentiate in q at fixed η (also the derivative in q' at fixed η). The thermal factor multiplying −1/6 is
$$
 q^2+A+2c q A+cC+c^2qC+c^2B/2
 \ge q^2+[1/2+cq-(cq)^2/2]A .
$$
Indeed C²≤AB by Hilbert space Cauchy, and c²B/2+c(1+cq)C≥−(1+cq)^2 A/2 by completing the square. This bound is deterministic and valid for every original field; the coefficient can become negative for large |q|. It does not establish globally positive transformed restoring rate in the negative-mass window. For small |cq| at least approximately half the original A stiffness survives, without any independent-mode approximation. This identifies which changed variable can be used in subsequent exact path estimates and which stiffness terms must be paid.

Scope: actual original stationary finite-volume M1 only. Strongest new proof is the exact removal of the order-a and order-a² explicit gradient-square channels from the hidden-source generator normal form; the residual R and its actual covariance/variogram still require a proof. The current criterion 9ffaa259 and Gate D remain open. No confirmation access or sample acquisition.
