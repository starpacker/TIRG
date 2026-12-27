# Even-sector Poisson residual and anisotropic weighted active fee
Original zero-field passive law only; active correction and matched field protocol remain separate. No new physical samples.

Let L=Δ−∇U·∇ on the original real finite Fourier modes and A=I+K. U(X)=1/2<X,AX>+∫φ⁴/24, so Hess U>=A>=I and μ is invariant under X→−X. The fixed quartic detector-averaged witness is even, the conditional u and the passive approximation ψbar are even, and rψ=u+Lψbar is even with μrψ=0. Thus the centered solution eψ=(-L)^+rψ is even.

Bochner identity, extended by form closure from smooth test functions:
  ||Leψ||₂² = E||Hess eψ||_HS² + E<∇eψ,Hess U ∇eψ>.
Each real partial derivative is odd and has zero μ mean. Apply the original gap>=1 to every partial derivative and sum:
  E||Hess eψ||_HS² >= E||∇eψ||².
Therefore
  E<∇eψ,(2I+K)∇eψ> <= ||rψ||₂².
In particular the even-sector gap is >=2: the same inequality on smooth centered even f reads <f,L²f>>=2<f,(-L)f>; the even subspace reduces L, so its nonzero spectrum lies in [2,∞). This yields ||∇eψ||₂ <= ||rψ||₂/√2 and ||eψ||₂ <= ||rψ||₂/2 (not a claim for arbitrary odd functions or a finite numerical kernel).

From the existing strict ||rψ||₂ <= 2.671486258946599e−6, outward simple rounded limits:
  ||∇eψ||₂ <= 1.890e−6; ||eψ||₂ <= 1.336e−6.
The still-unpriced stationary term now has rigorously valid anisotropic form
  |E[ε b_c·∇eψ]| <= ||rψ||₂ * sqrt(E[ε² b_c^T (2I+K)^−1 b_c]).
This is stronger than unweighted Cauchy, particularly for nonuniform high Fourier modes. It is not a numerical bound on the outstanding weighted ε product. Avoid substituting Gaussian polynomial b norms for the true ε-weighted moment. The proof uses original passive gradient diffusion, quartic convexity, and exact parity; it cannot be transplanted automatically to g>0 or H≠0. No weak sign, finite-drive inference, or Gate D pass.
