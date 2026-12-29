# Why ordinary reflection-positive infrared bounds cannot be imported directly at the sharp Fourier regulator

A source-only obstruction relevant to independent critical matching and normalized detector moments. This is NOT a statement that the actual interacting active model has no continuum critical limit, nor a new physical counterexample to Gate D. It prevents using an unverified standard lattice-Ising inequality to close the sharp Galerkin model.

Take the positive-mass Gaussian comparison on the original periodic Fourier torus with sharp spherical cutoff B_R. Reflection in one spatial coordinate x_1→−x_1. For fixed transverse integer momentum k_perp, retain the corresponding finite set of longitudinal frequencies |n|≤N(k_perp). Gaussian covariance in that coordinate is
    C(t)=a_0+2 Σ_{n=1}^N a_n cos(nt),
with every a_n>0 (nonzero N). Reflection positivity on test functions supported in the open positive half of the circle would require the Hankel quadratic form with kernel C(s+t) nonnegative:
    Q(f)=a_0(∫f)^2
          +2Σ a_n[(∫ f cos nt)^2−(∫ f sin nt)^2] ≥0
for all real smooth f of compact support in that half. For complex transverse test use its conjugate in the reflection pairing; zero transverse momentum suffices.

There are nonzero smooth compact-supported f with ∫f=0, all cos moments zero, all sine moments except one chosen n0 zero, and ∫f sin n0 t≠0. To see this, take any smooth nonnegative bump η positive on some open subinterval of the half-circle. The finite trigonometric functions {1, cos nt, sin nt} are linearly independent there (real analytic continuation, then Fourier orthogonality). Their Gram matrix in weighted ηdt inner product is strictly positive definite. Solve the finite linear system of desired moments and set f=η times the resulting trigonometric linear combination. Thus Q(f)=−2a_n0 |∫ f sin n0 t|²<0.

This is an exact explicit failure of reflection positivity for finite sharp Galerkin GAUSSIAN comparison, even with positive mass and no physical dynamics. Untruncated continuum Green function or spatial lattice nearest-neighbor formulation can have different properties: their positivity cannot simply be transferred through a sharp finite Fourier projector. No simulation, no use of external material.

Implication for the critical proof: one cannot use reflection positivity of a standard local lattice φ⁴/Ising model as a premise for an actual sharp-regulator infrared bound, magnetization-normalized moment inequality or operator scaling unless a suitable approximation/continuum-transfer theorem is proved for the actual regulator. Our separately derived actual radial moments and true conditional high coercivity are valid and unchanged. This obstruction is consistent with explicit sharp boundary nonlocal |k| terms in a Hodge ledger; it does not prove these terms survive full interacting cancellation. The actual interacting model might have another route to its normalized moments, or regain intended universality after suitable true limiting argument.

For Gate D, preserve original cutoff and independently match physical ξ, p_B, and actual moments/tails rather than use formally universal values as input without transferring the needed conditions. No alteration of original physical protocol, no data or confirmation. Mathematical warning only, not a new failure criterion or claimed physical phase.
