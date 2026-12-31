# R70 — 原 M1 零模实际概率流必不为零；外场校准不能用平衡直方图重加权替代

2026-12-31 10:37 Shanghai. Gate D OPEN. Original actual finite Galerkin model at fixed nonzero drive, no physical integrations, no altered field experiment. We prove an exact obstruction for every finite retained cutoff with at least one nonzero mode, every mass and uniform field. This provides an actual model-specific reason independent conjugate-field calibration is essential.

## 1. Exact zero-mode hidden current theorem

Let \(X=q e_0+Y\) with \(Y\perp e_0\), real normalized Fourier space, \(A(Y)=\int Y^2,\ C(Y)=\int Y^3,\ G(Y)=\int|\nabla Y|^2\); drift
$$b=-9K X-\tau X-PX^3/18+aP|\nabla X|^2+H e_0,\quad a\ne0.$$
The finite-dimensional elliptic invariant density \(\rho(q,Y)>0\) is smooth and unique; diffusion \(1/V\). Its true stationary current velocity is \(j=b-V^{-1}\nabla\log\rho\), with \(\nabla\cdot(\rho j)=0\). Note that the marginal current in a single real stationary q is always zero after integrating Y, but that does not force the full-state component \(j_q(q,Y)\) to vanish.

**Theorem: \(j_q\) is not identically zero for this actual diffusion.**

Suppose to the contrary \(j_q=0\) almost everywhere; smoothness and full support imply everywhere. Then the exact q equation gives
$$
 V^{-1}\partial_q\log\rho=b_q
 =H-\tau q-q^3/18-q A/6-C/18+aG.
$$
Integrate only in q:
$$
 \rho(q,Y)=\exp\!\left\{V[Hq-\tau q^2/2-q^4/72-q^2 A(Y)/12-q C(Y)/18+a q G(Y)]\right\}F(Y),
$$
where \(F(Y)>0\) is smooth, with no assumed form. The high drift expanded in q is
$$b_Y=b_Y^{(0)}-q^2Y/6-q P_Y Y^2/6,$$
where \(b_Y^{(0)}=-9K Y-\tau Y-P_Y Y^3/18+aP_Y|\nabla Y|^2\). From the integrated score, \(\nabla_Y G=2K Y\), \(\nabla_Y C=3P_Y Y^2\). Thus the actual current forced by the hypothesis is
$$j_Y(q,Y)=J_0(Y)-2a q K Y,\qquad J_0=b_Y^{(0)}-V^{-1}\nabla_Y\log F.$$
Now stationarity, \(j_q=0\), and positivity of \(\rho\) imply at every q,Y
$$
 0=\nabla_Y\cdot j_Y+j_Y\cdot\nabla_Y\log\rho.
$$
For each fixed Y this is a polynomial in q. Its degree-three coefficient is exactly
$$\frac{Va}{3}\langle Y,KY\rangle.$$
There is no other degree-three term: \(\nabla_Y\log\rho\) has highest q-degree two, \(j_Y\) degree one, divergence degree at most one. The coefficient cannot vanish for all Y when a≠0 and any nonzero retained mode exists. Contradiction.

Hence \(E_\rho j_q^2>0\) at each actual finite R; polynomial moments and directional Fisher control ensure finiteness. This is the true full-state current in the q direction, **not the marginal observed q time arrow**. It is not a uniform lower bound on its critical scaling, and does not alone prove any singular EPR.

## 2. Consequence: exact exponential field reweighting is impossible at every finite R, even infinitesimally

Take the original stationary reference at any fixed H. For a candidate new external field \(H+\lambda\), define the equilibrium-like static histogram tilt
$$\tilde\rho_\lambda(X)=Z_\lambda^{-1}e^{V\lambda q(X)}\rho(X),$$
which is normalizable by finite-volume quartic tails. The actual perturbed drift is \(b_\lambda=b+\lambda e_0\). If this tilted law were invariant, its current velocity would be exactly \(j\), since the score gradient acquires \(V\lambda e_0\). However
$$\nabla\cdot(\tilde\rho_\lambda j)=V\lambda\,\tilde\rho_\lambda j_q,$$
not identically zero for **any** nonzero \(\lambda\) by the theorem. Thus reweighting the original stationary histogram by a Boltzmann factor linear in q cannot produce the true full stationary field-perturbed law.

Equivalently use the actual invariant density derivative score \(s_H=\partial_H\log\rho_H\) (finite-R smooth parameter dependence). The stationary Fokker–Planck equation differentiated in H, and the time-reversed generator \(L_\rho^*\) in \(L^2(\rho)\), give
$$L_\rho^* s_H=V^{-1}\cdot V\partial_q\log\rho=\partial_q\log\rho,$$
while \(L_\rho^*[V(q-Eq)]=\partial_q\log\rho-V j_q\). Therefore
$$
 \boxed{L_\rho^*[s_H - V(q-Eq)]=V j_q\ne0.}
$$
Neither mass/field calibration nor its linear response can in general be obtained by equilibrium reweighting of the original full invariant law. In particular the score mismatch is nonzero; for some bounded smooth test observable \(f=L\psi\) with compactly supported smooth \(\psi\),
$$\partial_H E f-V\operatorname{Cov}(f,q)=V E[\psi j_q]\ne0$$
by choosing \(\psi\) detecting the nonzero continuous function \(j_q\). This last formula holds with f frozen as a function at the reference H, not differentiated as an explicitly parameter-dependent observable. It does not exclude equality of the two responses for special observables, including possible accidental equality for q itself.

## 3. What this changes for Gate 1

The bona fide external-field susceptibility and fluctuation susceptibility cannot be equated simply by assuming ordinary equilibrium histogram reweighting for the full state. R56–59 found that the original field-response and fluctuation proxies look similar at the finite R4/R5 short times, but those are empirical diagnostics, not equality of stationary laws or vanishing true q current. This theorem establishes an actual microscopic obstruction at every finite R. If the original zero-field mass path lacks a critical point, a redesigned independent conjugate-field and mass calibration must use the actual dynamics or a rigorously controlled generator response, and not tune an externally supplied field on the measured arrow outcome.

No rigorous bound on the renormalized critical-field location or exclusion of emergent criticality follows. This is complementary to R67/68's reflection obstruction and R66's actual sensitivity budget. Original Gate D remains OPEN; no change to real acquisitions or protocol.
