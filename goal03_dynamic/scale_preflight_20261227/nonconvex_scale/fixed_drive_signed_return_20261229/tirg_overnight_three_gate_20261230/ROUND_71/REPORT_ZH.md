# R71 — 任意共轭场与质量的联合平衡重加权都不可能等于真实固定驱动稳态

2026-12-31 10:39 Shanghai. Actual finite Galerkin M1, a≠0, at least one retained nonzero Fourier wave. No simulation, physical protocol change or confirmation. This is an exact extension of R70, relevant because the independent field/mass critical calibration cannot be replaced by a joint equilibrium histogram tilt.

## 1. No full-state radial current cancellation around any constant center

Write \(Y=X-ce_0\) for arbitrary real c, \(b(X)=-\nabla U_c(Y)+a\beta(Y)\), where \(U_c\) is the original passive confining quartic potential including the original uniform H, expressed in shifted coordinates, and \(\beta(Y)=P|\nabla Y|^2\) is homogeneous of degree two. Assume \(j(X)\cdot Y=0\) everywhere for the true invariant \(\rho>0\). Smoothness would also upgrade an almost-everywhere identity to this. Along every ray \(Y=r u\) of fixed state-space unit u, \(V^{-1}\partial_r\log\rho(c e_0+ru)=u\cdot b(c e_0+ru)\). Integrate from r=0. The value at the center is independent of u by continuity. Since \(\beta\) is homogeneous,
$$V^{-1}\log\rho(X)=\text{const}-U_c(Y)+aS(Y),\qquad S(Y)=\tfrac13\langle Y,\beta(Y)\rangle.$$
Consequently the hypothesized current is exactly \(j=aJ(Y)\), \(J=\beta-\nabla S\) a homogeneous quadratic tangent field. Stationarity forces the polynomial
$$\nabla\cdot J+VJ\cdot(-\nabla U_c+a\nabla S)=0.$$
Its degree-five homogeneous term comes solely from \(J\cdot P Y^3/18\), so necessarily \(J\cdot P Y^3=0\) everywhere.

Now decompose Y itself as \(Y=y e_0+Z\) with \(Z\perp e_0\) an arbitrary nonconstant retained field. Put \(G_Z=\langle Z,KZ\rangle>0\). Then
$$ S(Y)=\tfrac13[y G_Z+\langle Z,\beta(Z)\rangle],\quad
 J_q=2G_Z/3,\qquad J_Z=J_Z^{(0)}(Z)-2y KZ/3.$$
In the scalar polynomial \(\langle J(Y),P Y^3/18\rangle\), the y³ coefficient is
$$\frac{2G_Z}{3\cdot18}-\frac{2G_Z}{3\cdot6}=-2G_Z/27\ne0.$$
The two terms are from constant component y³/18 and high component \(y^2 Z/6\); no other term has degree three in y. This contradicts the required identity. Thus **for no scalar c can the actual invariant current be tangent everywhere to spheres centered at \(ce_0\)**. The conclusion is for the original fully interacting finite-volume generator, not any assumed equilibrium reference.

## 2. Joint field and mass tilt no-go (exact and linearized)

Apply any genuine parameter change \((\delta H,\delta\tau)\ne(0,0)\) while maintaining original finite cutoff, physical activity, diffusion and quartic coefficient. The drift shift is \(v=\delta H e_0-\delta\tau X=\nabla W\) with \(W=\delta H q-\delta\tau\|X\|^2/2\). A mathematical equilibrium-like reweight is \(\tilde\rho=Z^{-1}e^{VW}\rho\), normalizable by quartic tails. Its current under the perturbed drift is exactly the original j, so stationarity of this candidate is equivalent to \(j\cdot v\equiv0\). If \(\delta\tau=0\), R70's exact theorem contradicts this. If \(\delta\tau\ne0\), then \(v=-\delta\tau(X-ce_0)\) with \(c=\delta H/\delta\tau\), and §1 contradicts it. Therefore **no nonzero combination of the two perturbations has the true new invariant law equal to the Boltzmann histogram tilt of the old law**.

For a direction \((h,t)\), the actual stationary parameter score \(s_{h,t}\), whose finite-R existence follows from the existing smooth parameter family, satisfies the same exact generator obstruction:
$$
 L_\rho^*\left(s_{h,t}-V[W-EW]\right)=Vj\cdot\nabla W,
 \qquad W=hq-t\|X\|^2/2 .
$$
The right side never vanishes for a nonzero direction. Indeed the differentiated stationary adjoint equation has source \(\rho^{-1}\nabla\cdot(\rho\nabla W)\), whereas the reversible part of \(L_\rho^*[V W]\) equals the same source and its skew part is \(-Vj\cdot\nabla W\). Thus no nonzero joint parameter direction has an exact equilibrium linear-response **density score**. This makes the two mismatch directions linearly independent; it does not imply that the two selected scalar mean responses have an invertible Jacobian without a separate proof.

## 3. Interpretation

This rules out an otherwise attractive shortcut in a two-parameter critical calibration: trying to recover the actual nonequilibrium stationary manifold from one zero-field archive solely by reweighting with conjugate field and quadratic mass. It supports use of independent real or rigorously controlled generator response for both relevant physical controls. The finite-R full-density mismatch does not quantify the deviation of low marginal responses, does not prove a critical endpoint or its absence, and does not authorize experiments. Gate D remains OPEN. The original zero-field path and independently calibrated path must remain separate.
