# R67 — 原始 M1 的严格对称性破缺：任意常量移位都不能恢复有限盒稳态反演对称性

2026-12-31 10:27 Shanghai. Gate D OPEN. No physical integration or protocol changes. This is a rigorous structural result on the actual finite Galerkin M1, not an equilibrium surrogate and not an infinite-volume no-go theorem.

## 1. Exact zero-field one-point asymmetry with a scale-uniform bound

Original physical drift in the unit-band real retained space:
$$b(X)=-9KX-\tau X-PX^3/18+aP|\nabla X|^2+He_0,$$
with \(a=0.18\sqrt3>0\), \(H=0\) on the original protocol, diffusion \(1/V\), normalized constant \(e_0=1\), projection \(P\). The actual stationary expectation of the zero Fourier equation gives
$$E_\mu[\tau X(x)+X(x)^3/18]=aG,\quad G=E_\mu\int|\nabla X|^2,$$
where translation invariance identifies every fixed spatial point. This is not a field-calibration measurement. The R12 proven actual unweighted population caps are \(G>.344,\ z<7.71,\ Q<59.38\) for sufficiently large R in the original mass window (allow asymptotic vanishing errors). The fixed drive therefore induces a nonzero odd one-point expectation greater than 0.1072485 in physical drift units, regardless of whether the uniform mass is close to zero.

Let \(p\) and \(p^{-}\) be the true single-point stationary marginal and its reflection, and \(O(x)=\tau x+x^3/18\). Minkowski and the actual quartic moment bound imply
$$\|O\|_{L^{4/3}(p)}\le .234\sqrt{7.71}+59.38^{3/4}/18<1.839.$$
The analogous norm under reflection equals the same, since O is odd. Under a maximal coupling of the two marginals, Hölder on the mismatch event gives \(2|E_p O|\le 2\|O\|_{4/3}\operatorname{TV}(p,p^-)^{1/4}\). Thus, with conservative rounding and actual asymptotic caps,
$$\liminf_{R\to\infty}\operatorname{TV}(p_R,p_R^-)>1.15\times10^{-5}.$$
Strict sign-breaking of the actual **unshifted microscopic one-point law** survives the cutoff thermodynamic limit. The small numerical floor is mathematical, not a prediction of the observed size of asymmetry. An exactly sign-symmetric *unshifted microscopic* stationary law at a separately calibrated H would require \(H=-aG\), a nonzero opposing term. Such a relation is necessary, not sufficient, and is not a prescription to change the original protocol.

## 2. Finite-box theorem: no constant shift can produce a reflection-symmetric stationary law, even if H is free

Fix any finite retained real Fourier space containing at least one nonzero mode, any real constant c, H and tau, and \(a\ne0\). Set \(Y=X-ce_0\), and decompose its actual drift into odd and even vector functions under \(Y\mapsto-Y\):
$$
b_o(Y)=-9KY-(\tau+c^2/6)Y-PY^3/18,\qquad
b_e(Y)=aP|\nabla Y|^2-cPY^2/6+(H-\tau c-c^3/18)e_0 .
$$
Suppose the actual invariant density \(\rho_c(Y)\) were even. In its exact stationary Fokker–Planck equation the diffusion and divergence of \(b_o\rho_c\) are even, while the divergence of \(b_e\rho_c\) is odd; both parity equations must vanish separately. In particular \(\rho_c\) would be the invariant law of just the gradient odd drift. The finite-dimensional elliptic diffusion with the confining quartic potential
$$ U_c(Y)=\tfrac92\langle Y,KY\rangle+\tfrac12(\tau+c^2/6)\|Y\|^2+\tfrac1{72}\int Y^4 $$
has unique Gibbs invariant density proportional to \(\exp[-VU_c]\), including when its quadratic part is negative. Consequently the second parity equation demands the polynomial identity
$$\nabla_Y\cdot b_e -V\langle b_e,\nabla_Y U_c\rangle=0\quad\text{for every }Y.$$
Full support and continuity justify the pointwise identity.

**First evaluate only constant configurations \(Y=y e_0\).** There \(P|\nabla Y|^2=0\), the derivative of this active term is zero, \(\nabla_Y\cdot(-cPY^2/6)=-cNy/3\), \(N\) real retained dimension. With \(d=H-\tau c-c^3/18\), the identity becomes
$$-cNy/3 - V(d-cy^2/6)[(\tau+c^2/6)y+y^3/18]=0\quad\forall y.$$
Its \(y^5\) coefficient forces \(c=0\); the \(y^3\) coefficient then forces \(d=H=0\).

**Now evaluate an arbitrary nonzero retained real wave** \(Z\) plus variable constant \(y\), \(Y=y e_0+Z\). The remaining even drift \(aP|\nabla Z|^2\) and its state divergence are independent of y. Its contraction with \(\nabla U_0\) has coefficient of \(y^3\) equal to \(a\int|\nabla Z|^2/18\ne0\). This contradicts the required polynomial identity. No other hypothesis about the static distribution or dynamics is used.

Hence no actual finite-volume stationary law of this model is exactly invariant under reflection about **any** constant center, for any uniform H, as long as nonzero active drive and a nonzero retained Fourier mode are present.

## 3. Physical interpretation and limit of this result

A uniform order-parameter shift cannot algebraically convert the active model into an exactly Z2-symmetric stationary model. Even a nonzero H canceling a mean source cannot remove the shift-independent even operator \(aP|\nabla Y|^2\). This exposes why treating the original bare zero-H path as an Ising-symmetric critical line is not justified. It does **not** exclude emergent Z2 symmetry of renormalized long modes after coarse-graining or the occurrence of a critical endpoint without microscopic reflection symmetry. Even for equilibrium critical fluids such emergent symmetry can arise; the exact finite-box obstruction does not assert absence of a critical endpoint here. Nor does the uniform microscopic odd-observable bound imply a uniform lower bound on the renormalized conjugate field.

The remaining first-gate question is now sharply physical: does the one-parameter bare tau path accidentally cancel the relevant *renormalized* field at a genuine mass zero under fixed physical drive? Existing original R4/R5 data after exact noise controls do not indicate a divergent length or clock. The theorem demonstrates that a symmetry-based assumption of automatic cancellation is invalid. Need an actual renormalized field bound, rigorous large-volume no-go or a genuine critical construct. A separate two-parameter critical endpoint study might be scientifically meaningful, but changing H, new integrations, or redefining Gate D requires user direction. Preserve the original R3 same-box conditional ordering and detector-degree results; no Gate D acceptance changed.
