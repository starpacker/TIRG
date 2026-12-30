# Exact microscopic reflection obstruction for original fixed-drive M1

Status: strict finite Galerkin theorem; original zero-field criticality still INCONCLUSIVE. No integrations or confirmation access.

## Statement
For any finite Fourier truncation containing the zero mode and at least one nonconstant real mode, the nondegenerate additive-noise stationary law of
```
b(psi) = 9 Delta psi - tau psi - P(psi^3)/18 + a P(|D psi|^2) + h
a = .18 sqrt(3) > 0
```
cannot be invariant under reflection psi -> 2m - psi, for any constant real center m and any constant conjugate field h. This holds for arbitrary real tau. P is the orthogonal Galerkin projection, and integrals below are spatial averages. Diffusion matrix in orthonormal real Fourier coordinates is V^-1 identity. No clamped high modes, perturbation expansion or Gaussian closure is used.

## Proof
Set y=psi-m. Let b_o(y)=(b(m+y)-b(m-y))/2 and b_e(y)=(b(m+y)+b(m-y))/2. Explicitly,
```
b_o = 9 Delta y - (tau + m^2/6)y - P(y^3)/18
b_e = h - tau*m - m^3/18 - (m/6)P(y^2) + a P(|D y|^2).
```
If the true stationary density rho(y) were even, it would be invariant under both b_o+b_e and the reflected drift b_o-b_e. By linearity the same rho would be invariant under b_o. This odd drift is the negative gradient of the coercive quartic potential
```
U(y) = (9/2) integral |Dy|^2 + (tau + m^2/6)/2 integral y^2 + integral y^4/72.
```
The finite-dimensional elliptic gradient diffusion has the unique Gibbs invariant density exp(-V U)/Z, including for negative mass (quartic confinement and irreducibility). Subtracting the two stationary Fokker-Planck equations then requires the polynomial identity
```
div b_e - V <b_e, grad U> = 0
```
at every point. Smoothness and positivity of Gibbs density allow pointwise evaluation; divergence b_e is affine in y since b_e is degree two.

Evaluate at a constant y=x. Define k=tau+m^2/6, c=h-tau*m-m^3/18. Then
```
<b_e, grad U> = (c-m*x^2/6)(k*x+x^3/18).
```
The x^5 coefficient is -m/108. Since div b_e is at most linear, m=0 follows. Now the x^3 coefficient becomes h/18, so h=0 follows. With both m=h=0, write y=x+eta where eta is any fixed nonzero, nonconstant, zero-mean real Fourier field. The even drift is then a P(|D eta|^2), independent of x. The x^3 coefficient of <b_e,grad U> is a integral |D eta|^2/18 > 0 because P retains the constant mode. Again div b_e cannot cancel it. Contradiction. QED.

## Consequences and exact limitation
* No choice of uniform field/mass/constant center restores **full microscopic** reflection symmetry. Therefore a calibration objective requiring all odd microscopic moments to vanish is impossible, even on the independently calibrated field branch.
* A true long-distance Ising-like fixed point can still have emergent symmetry after rescaling and operator mixing. This theorem does NOT exclude a shifted or unshifted critical point in the original zero-field stationary family. It does not establish Gate D or constrain the time-arrow KL ordering.
* Calibration, if separately authorized, must target relevant scaling fields and independent correlation-length divergence, not microscopic skewness alone. The actual missing zero-field inequality remains the uniform feedback bound D=V E Var(b_q|q) versus Lambda^2/K or an alternative actual critical/no-go condition.
* Exact parity diagnostic, without assuming symmetry: write rho_s=(rho(y)+rho(-y))/2, rho_a=(rho(y)-rho(-y))/2. With L_o^* the odd-drift Fokker-Planck generator and A_e^*=-div(b_e dot), the true stationary equations are L_o^* rho_s + A_e^* rho_a=0 and L_o^* rho_a + A_e^* rho_s=0. The second source cannot be discarded merely because low-mode odd moments become small. In particular the microscopic odd component must be nonzero; coarse-grained suppression requires independent scale estimates.

Preceding actual full-field source proof: 71216246d7c2cdbf74eea6afc47592fd917d7155. Conditional source proof: dd3403fdb922ac486476507ffc391f3060fd52bd. Exact reflection obstruction is distinct from both and from the deterministic continuum front benchmark. Original R6 replacement budget remains pending; no physical acquisitions in this proof.
