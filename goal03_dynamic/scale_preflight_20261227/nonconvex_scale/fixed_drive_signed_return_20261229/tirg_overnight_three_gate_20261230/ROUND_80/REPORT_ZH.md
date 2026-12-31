# R80 — 备用理论方案（仅供讨论）：同一标量场、精确 Gibbs 静态、严格非平衡与相机选择定则

2026-12-31 11:08 Shanghai. **NOT the original M1, NOT a new experiment or Gate D/Phase04 acceptance.** This is a concrete mathematical contingency if the original zero-field critical family cannot be established and the user decides to use a controlled independent implementation. It retains scalar interacting fields and the original Fourier camera geometry, while removing the unknown active stationary critical-point shift by construction. The general skew-drift invariant-measure recipe is known (e.g. [Ma, Chen & Fox (2015)](https://proceedings.neurips.cc/paper_files/paper/2015/file/9a4400501febb2a95e79248486a5f6d3-Paper.pdf), [Duncan, Lelièvre & Pavliotis (2016)](https://doi.org/10.1007/s10955-016-1491-2)); the new candidate is the explicit spatial/measurement calculation below, not the generic invariant recipe.

## 1. Explicit nonreversible scalar Galerkin dynamics with exactly the passive interacting Gibbs statics

Same normalized spatial torus, real retained Fourier space, \(K=-\Delta\), diffusion \(D=1/V\), confining even \(U(X)=9\langle X,KX\rangle/2+\tau\|X\|^2/2+\int X^4/72\). Let \(Q_X\) be the real state-space linear operator
$$ Q_X v=P\left[\nabla X\cdot\nabla v+\tfrac12(\Delta X)v\right].$$
By spatial periodic integration by parts \(Q_X^*=-Q_X\). It is translation and inversion covariant and linear in X. For a fixed nonzero physical drive parameter \(\lambda\), define
$$
 j_i(X)=D\lambda\,\rho^{-1}\sum_j\partial_{X_j}(\rho (Q_X)_{ij}),
 \qquad \rho=Z^{-1}e^{-U/D},\qquad
 dX=(-\nabla U+j)dt+\sqrt{2D}\,dW .
$$
The state-space divergence of Q uses the real complete Fourier basis. Direct calculation yields
$$ j=D\lambda(\operatorname{div} Q_X)-\lambda Q_X\nabla U,\qquad
 \operatorname{div} Q_X=\tfrac12\operatorname{Tr}(K)e_0 .$$
Indeed the summed directional derivative is the projection of \(\sum_j[|\nabla e_j|^2+e_j\Delta e_j/2]=\operatorname{Tr}K/2\) using normalized complete sine/cosine pairs. In the steady equation, \(\nabla\cdot(\rho j)=D\lambda\sum_{ij}\partial_i\partial_j[\rho (Q_X)_{ij}]=0\). This proves the exact invariant interacting Gibbs law, without treating the true original M1 steady state as Gibbs. The confining quartic Lyapunov still works: \(j\cdot\nabla U=D\lambda(\operatorname{div}Q)\cdot\nabla U\) because Q is skew, and at each finite R this is at most cubic while \(-\|\nabla U\|^2\) has dominating degree-six coercivity; standard elliptic irreducibility gives unique invariant. At constant X, Q vanishes and \(j=D\lambda (\operatorname{Tr}K/2)e_0\ne0\) as long as one wave is retained. For time-even physical variables with fixed drive (reverse does not flip λ) its true stationary path EPR is \(D^{-1}E\|j\|^2>0\) at every finite R. This is an exact nonzero dissipative candidate, not merely a reversible process with transformed readout.

The passive critical statics in this candidate, if independently known or established for the selected UV/lattice implementation, are **identical** at every λ. Thus no separate active magnetic counterterm has to be discovered to identify its static critical point. This does not prove critical existence for the original sharp-cutoff Gibbs model, nor dynamic exponent preservation; if using it as a separate model, choose and independently validate passive statics rather than assume criticality.

## 2. Exact all-history camera A selection, at arbitrary finite drive, with the original geometry

The stationary density is even under global field sign reversal \(C:X\mapsto-X\). Since Q is odd in X, \(\nabla U\) odd and \(\operatorname{div}Q\) constant, the current j is even. In \(L^2(\rho)\), \(L=L_{\rm sym}+L_{\rm odd}\), \(L_{\rm odd}=j\cdot\nabla\), with adjoint \(L^*=L_{\rm sym}-L_{\rm odd}=C L C\). Hence the **entire stationary reversed trajectory law** equals the forward law with every field sign flipped (by equality of all stationary finite-time semigroups), not only a covariance identity. Translation invariance of U and Q makes spatial translations symmetries of the forward path law.

All three actual camera A Fourier wavevectors have odd x-index. A physical half-period x translation multiplies each observed complex mode and its conjugate by −1. Thus the global sign flip of this camera's path is the same observed transformation as a true spatial translation, which does not change its law. Independent centered circular Gaussian readout preserves this identity. Therefore
$$I_A(h)=0$$
for every finite history length, time grid, sensor strength and nonzero drive in this **new candidate only**. This is not a claim about original M1, whose A arrow is strictly nonzero in R53.

## 3. Actual interacting B has a protected nonzero infinitesimal time arrow, with no stationary-density reconstruction

For smooth f,g of this candidate, directly integrate the skew drift:
$$E_\rho[f(j\cdot\nabla)g]=D\lambda E_\rho[\langle\nabla f,Q_X\nabla g\rangle].$$
The Hessian contraction cancels by skewness. In complex Fourier notation \(Q_{r,p}=-\tfrac12(|r|^2-|p|^2)X_{r-p}\) (physical wave vectors); \(Q\) is anti-Hermitian in the complex representation. For a neutral cubic triangle \(k_i+k_j+k_l=0\), set \(f=X_{k_i},g=X_{k_j}X_{k_l}\). The real/bilinear continuation of the preceding identity gives
$$\left.\partial_h\{E[f(X_0)g(X_h)]-E[g(X_0)f(X_h)]\}\right|_{h=0}
=D\lambda[(|k_j|^2-|k_i|^2)S_l+(|k_l|^2-|k_i|^2)S_j],$$
where \(S_j=E_\rho|X_{k_j}|^2>0\). This uses the real invariant Gibbs moments, not Gaussian replacement. Pick the largest-magnitude leg of actual B's triangle (shells 1,2,5). Both bracket coefficients strictly negative; no cancellation. The real contrast is nonzero for sufficiently small positive lag, including with independent centered Gaussian detector noise since the monomial uses distinct modes. Thus **same interacting dynamics, same number of shell modes, A strictly no-arrow at every history, B actual visible arrow at small lag** for this candidate.

A mixed physical readout \(\psi_c=X_c+\epsilon P(X^2)_c\) for one A sensor removes the exact selection by sign parity: reversibility identity becomes \(P_\epsilon^{\rm rev}=P_{-\epsilon}\), because parity flips X but not quadratic X and the half-translation flips both at odd x charge. The two noisy laws then have an \(\epsilon\)-dependent KL with a computable conditional score. This gives a direct testable route to restoration; **nonzero restoration coefficient and actual renormalized energy mixing/cross-scale θ have not been proved**. A strictly zero and B nonzero are not two finite positive exponents. The dynamical clock and singular EPR background still need independent scaling.

## 4. Decision scope

This is a candidate controlled Gibbs-stationary non-equilibrium scalar model with original camera geometry, not the original active drift, not execution of Phase04 or silent switching. It offers a fallback if the user judges the real M1/independent calibrated route too expensive, retaining the central observation-algebra question and avoiding the unknown active static critical-field issue. It may also serve as an independent theoretical reference if approved, alongside the existing M2 concept. The generic Gibbs-preserving drift construction and basic exact parity argument are not in isolation a Nature-level novelty. To fulfill the original headline, one must still establish genuine interacting criticality (passive statics independently), fixed physical clock, two nonzero distinct observer exponents via restored channels, and singular EPR/background audit. The original Gate D remains NOT PASSED.
