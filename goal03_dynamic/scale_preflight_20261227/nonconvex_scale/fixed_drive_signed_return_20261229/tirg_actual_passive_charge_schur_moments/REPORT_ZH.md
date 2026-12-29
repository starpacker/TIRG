# Original true R3 passive powers: tighter Schur intervals using charge-parity Witten lower, no static integration

Original passive true quartic Gibbs μ, R3, r=u=1, K_i=9|i|², N=123 real modes. This strengthens actual static power bounds for the fixed-gap Ritz/weak-current matrix, not Gaussian model powers or actual active fixed-drive data. All numbers are mathematically certified rational source enumeration; no physical simulation, no sign-based parameter selection.

Let A=−L0, A1=−L0+Hess U. For any unit complex Fourier basis vector e_i (unitary from original real cosine/sine pair; zero real), the exact Witten and Dirichlet identities give
  P_i=E_μ|X_i|²=〈e_i,A1^-1 e_i〉.
Let Q be orthogonal complement of the constant vector e_i inside its true translation-equivariant even vector sector. Put Z=E Σ|X_k|², a_j=K_j+r, q=Q A1 e_i. Translation invariance ⇒ 〈e_i,A1 e_i〉=a_i+uZ/2. Exact rank-one Schur:
  **P_i^-1=a_i+uZ/2−Δ_i,  Δ_i=〈q,(Q A1 Q)^-1 q〉≥0.**

For vector component j, q_j is u/2 times the centered Fourier coefficient (φ²)_{j−i}, with scalar charge j−i, even inversion. For j=i the constant direction removed so centered even scalar gap≥2r by true strong convex even Poincare (unweighted r version). For j≠i use the actual passive charge-parity spectral lower proved in tirg_actual_passive_charge_parity_gap. In this integer R3 with K=9|k|²,r=1, shortest cost for nonzero charge q even is
  w(q,+)=9||q||_1 + smallest even integer ≥max_j |q_j|.
Indeed an integer step with component magnitude≥2 can be split into unit-component same-sign vectors, and if needed one zero to retain its parity; this reduces cost because 9(|k|²−|k|_1) dominates the saved rate 1. Remaining |component|≤1 steps need at least max|q_j| and total L1 charges; choose same-sign grouped steps then zero if parity requires. All such grouped steps retained R3. Opposite-direction steps cannot reduce either lower. Use gap(q)=w(q,+) for q≠0, 2r for j=i.

The true Witten form Q A1 Q≥diag_{j}(a_j+gap(j−i)) on this equivariant Q subspace (quartic Hessian PSD). Genuine even centered anisotropic BL bound, proved previously by whitening and even Poisson/Bochner, gives
  Var((φ²)_m)≤2 Σ_{p+k=m} 1/(a_p a_k)
for the exact retained mask. This is half ordinary complex-quadratic BL; the unitary extension uses squared real gradient norm and complete Fourier pairs, not treating conjugate modes as independent. Hence
  **0≤Δ_i≤D_i=(u²/2) Σ_j [Σ_{p+k=j−i}1/(a_p a_k)]/[a_j+gap(j−i)].**
All sums finite exact rational. The Q spectrum lower does not remove conditional covariance by assumption; it is a real operator bound and q is actual Gibbs-centered.

## Self-consistent true stationary power bracket, no numerical expectation

Combining lower/upper inverse Schur:
  1/(a_i+uZ/2)≤P_i≤min(1/a_i,1/(a_i+uZ/2−D_i)),
when latter denominator positive. Original BL gives Z≤Σ 1/a_i. The sums of the monotone reciprocal expressions give exact lower and upper fixed-point inequalities for Z. Rational bisection (55 steps) brackets roots, first proving all upper denominators positive at lower Z. Then substitute outward Z lower/upper into P_i. Code verify.py enumerates all 123 modes and writes outward decimal LEDGER.json (File contains only derived exact bounds). No physical sample, variational fit, or empirical covariance.

Actual outward intervals:
  E Z∈[3.340211734704974,3.395310069613316].
  P_a (K=9) ∈[.085487219192605,.086853121239774];
  P_b (K=18)∈[.048314651989238,.048661906792735];
  P_c (K=45)∈[.020965391260225,.021009663612734].
Schur D_i caps .156414871270493, .120150760593232, .072961123257870 respectively.

For the original R3 passive closure test Q=Re(X_a X_c bar X_b²), agent fourth-derivative signed expectation uses Gaussian comparator stiffness K+2.5 and W=U−Uγ. Exact physical IBP first terms E[X_l W_i]=1−(K_l+2.5)P_l for matching charge; other charge products vanish. Consequently actual strict sum of the four first derivative contributions has upper
  **1−11.5P_a +2(1−20.5P_b)+1−47.5P_c ≤ .040140162865524.**
This is significantly below BL-only .11585; pass this exact bound to signed Gram closure ledger. The sign of the full Q still needs all other actual derivative terms and their correct normalization; this report alone does not prove sign. For reference true exact E|W_i|²=(K_i+2.5)²P_i−(K_i+2.5)+(r−2.5+uZ/2) by two coordinate IBPs.

This is genuine actual static variance tightening at R3 passive r=u=1, useful for actual fixed-gap Ritz and weak-source coefficients. It does not certify finite .004 weak arrow sign by itself, cannot extrapolate to negative critical r without new coercivity, and does not change original active physical parameters. No physical integration or confirmation; Gate D open.

## Iterative sharpening (same true inequalities)

Instead of bounding Var((φ²)_m)≤2Σ1/(a_p a_k) in every application, retain previously verified true P_p^U and use Var≤2ΣP_p^U/a_k. This decreases D_i and sharpens selfconsistent Z upper and the next P^U. Source-only refine.py iterates five times with P^U and D_i rounded upward to rational 10^-16 grid, Z lower down and upper up each bisection, preserving rigorous inequalities. Final:
  E Z≤3.3728586161038074 (same lower 3.3402117347049742),
  P_a∈[.0855693363336399,.0864841332207288],
  P_b∈[.0483408704860806,.0485806478825292],
  P_c∈[.0209703266633794,.0210013777050302].
  Exact first-IBP four-term upper =757728514466301/20000000000000000=.03788642572331505.
The earlier LEDGER is preserved independently because it is already sufficient for the collaborator's strict signed Gram certificate. This refined ledger increases the rigorous margin, not a changed physical estimate or new integration.
