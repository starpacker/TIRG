# Actual hidden-force slow-spectrum necessity for the original zero-field M1

**Status: a new necessary condition / no-go criterion, not a Gate D PASS.** Solo analytic derivation. No physical integrations, no confirmation access, no collaborator calls. The original fixed-drive continuous stationary M1, its zero external field, parameters and spectral cutoff are unchanged. Inputs: the exact original zero-mode force; 76dc6cc (actual restoring floor), 272f6906 (weighted regular-critical slice proof), e349f1b (marginal regularity). The previously proved common metric, finite-secant direct response and short-window posterior results do not bound true endogenous history, and are not assumed to do so here.

## 1. Exact zero-mode-subtracted force (no clamped trajectory)

Use physical normalization, spatial average <...>, K=-Delta, cutoff ||K||<=1, a=.18 sqrt(3), q=<psi>, eta=psi-q, m=E q, S=Var q, chi=V S, Z=(q-m)/sqrt(S), q0=2/V. The original actual q equation is

dq = b dt + sqrt(q0) dW0,
b = -tau q - q^3/18 - q <eta^2>/6 - <eta^3>/18 + a <|D eta|^2>.

Define the hidden-only zero-mode-subtracted source on the ACTUAL eta path,
H(eta) = -tau m -m^3/18 -m <eta^2>/6 -<eta^3>/18 +a <|D eta|^2>.

This does not change the dynamics, freeze q in the hidden trajectory, substitute a clamped stationary law, or redraw hidden variables. It only evaluates the scalar physical force polynomial at common q=m. Exact algebra gives

H = b + (q-m) L,
L = tau + <eta^2>/6 + (q^2+qm+m^2)/18,
L-(tau+<psi^2>/6) = -(q-m)(2q+m)/18.

All unnormalized field moments used below are controlled uniformly by the actual Q=<psi^4> moment bounds (e.g. eta^3 average squared <=C Q^(3/2)). Thus ||H||_2 and ||L||_2 are uniformly bounded, and L-(tau+<psi^2>/6) tends to zero in L2 if S->0, by interpolation with actual all-order Q bounds. No uniform standardized fourth moment is assumed.

## 2. True slow criticality forces a large, persistent hidden source

Take a proposed regular zero-mode critical sequence in the hardest mass window tau>=-.234, with S->0, chi->infinity, microscopic normalized slowness, and the actual weighted moment inputs of 272f6906. In particular for each fixed bounded nonnegative Lipschitz weight w(Z) of positive asymptotic mean, that proof gives liminf E[w (tau+<psi^2>/6)]/E w >= ell=.095. (It used actual stationary slow regular slices, not clamped conditional Gibbs measures.) Assume positive and negative normalized intervals of nonvanishing mass; explicitly, take two fixed 0<=h_+,h_-<=1 Lipschitz functions supported in [r,R0],[-R0,-r] respectively, r>0, and p_±=E h_±>=p0>0 eventually. This holds for ordinary nondegenerate two-sided regular scaling; it is stated, not inferred merely from weak convergence.

Put w_R(Z)=h_+(Z)/p_+ -h_-(Z)/p_-. It has mean zero, bounded Lipschitz norm, E w_R^2<=2/p0, and z w_R(z) is bounded Lipschitz and nonnegative.

Let f be any fixed nonnegative C_c^infty(0,1) of integral 1. Let T_R>=1 be such that the weighted normalized displacement d_R(t)=||Z(t)-Z(0)||_2 satisfies int_0^1 f(u)d_R(T_R u) du->0. This includes any fixed T by actual microscopic slowness and dominated convergence, and permits growing windows without any high-trajectory comparison or exp(.234 T) penalty. Write Hbar= int_0^1 f(u) H(eta(T_R u)) du. The exact SDE, integration by parts with f supported inside (0,1), and adaptedness of w_R(Z(0)) show

E[w_R(Z(0)) int f(t/T_R)b_t dt/T_R]/sqrt(S)
= -1/T_R int_0^1 f'(u) E[w_R(Z(0))(Z(T_R u)-Z(0))] du.

For T_R->infinity this is O(1/T_R); for fixed T it is o(1) by microscopic slowness. Likewise for the full force sum and derivative-free time average, the error is zero in the appropriate limit. For the (q-m)L term, use
w_R(Z0) Zt - w_R(Zt) Zt = w_R(Z0)(Zt-Z0) + [w_R(Z0) Z0 - w_R(Zt) Zt].
Its L2 norm is <=C d_R(t). Multiply by L_t via Cauchy, uniformly in R. The stationary same-time term is E[w_R(Z) Z L]. Its difference from E[w_R(Z) Z (tau+<psi^2>/6)] is o(1). Apply weighted actual lower ell separately to weights h_+ Z and -h_- Z. Their sum gives liminf E[w_R(Z) Z L]>=2 r ell.

Consequently liminf E[w_R(Z0) Hbar]/sqrt(S)>=2r ell. Eventually it exceeds r ell. Because the label has mean zero, Cauchy gives the genuine hidden-source variance lower:

**Var(Hbar) >= c_* S, c_* = p0 (r ell)^2/2 >0.**

This is an actual dynamical criticality NECESSITY. For every fixed window it already requires hidden-source spatial susceptibility >=c_* chi; for growing slow windows it requires a corresponding *integrated temporal* susceptibility. In detail let C_H(t)=Cov(H_t,H_0). By stationarity and f bounded,
Var(Hbar) <= (2 ||f||_infty^2 / T_R) int_0^{T_R} |C_H(t)| dt.
Hence

**V int_0^{T_R} |C_H(t)| dt >= c_* chi T_R/(2 ||f||_infty^2).**

In particular a uniform O(1) bound on the space-normalized integrated covariance of this zero-mode-subtracted hidden source would strictly exclude a regular slow critical sequence in original M1. Even uniform O(1) space-normalized variance alone is impossible on such a sequence. The analytical advantage over the previous frozen-q same-noise trajectory argument is that T_R can be a polynomial physical time below the critical clock; there is no exponential trajectory amplification, and no unproved full hidden conditional mixing assumption used for the necessary lower. The difficulty has not vanished: actual H is a nonlinear sum of globally q-excluded fields, and not a priori a short-range local random field.

## 3. Genuine low physical frequency, not merely equal-time covariance

Let nu_H be the spectral measure of actual centered stationary H in physical time, convention C_H(t)=int exp(i omega t) nu_H(d omega). No Markov approximation of H. The above time average has variance int |fhat(T_R omega)|^2 nu_H(d omega). Since f is smooth and compactly supported, |fhat(v)|<=C_N (1+|v|)^(-N) for every N, and <=1. Uniform actual E H^2 yields, for any Omega_R>0,

nu_H([-Omega_R,Omega_R]) >= c_* S - C_N' (1+T_R Omega_R)^(-2N).

For a conventional polynomial critical candidate S=R^(-s+o(1)), physical clock R^z, if normalized slowness holds on subcritical windows T_R=R^(z-eps/2), then choose Omega_R=R^(-z+eps), 0<eps<z, and N eps>s. It follows that

**nu_H([-R^(-z+eps),R^(-z+eps)]) >= (c_*/2) S eventually.**

This requires the true physical z / slow-window property, not engineering frame h=.004 or an assumed z=2. It establishes necessity at the genuine dynamic scale (up to arbitrary power slack), not just a statement about static overlap.

Because H is the linear combination of the actual centered nonzero-mode quadratic A=<eta^2>, cubic C=<eta^3>, and gradient G=<|D eta|^2>, with coefficients (-m/6,-1/18,a), spectral projection and Cauchy imply

nu_H(B) <= (m^2/36 +1/324+a^2) [nu_A(B)+nu_C(B)+nu_G(B)].

The independently archived actual mean bound -.8<m<1.775 (f666b53) gives coefficient <.188 eventually for this window. At least one of the three original physical hidden composites must therefore carry low-frequency variance >= c_* S/(6*.188). Cross correlations may be signed and large; it is not permissible to impose independent components or identify the gradient term alone as EPR. This specifies which hidden source sectors must contain a critical spectral pole. The static force-risk bound in the old finite R4/R5 boxes does not certify the necessary asymptotic condition.

## 4. Exact noise-paid low-frequency Ward row (all finite R)

There is also a nonasymptotic frequency-domain constraint independent of any slowness. The two-sided stationary q equation, interpreted in distributions, is b=dot q -sqrt(q0) dot W0. White noise has spectral density 1/(2pi) in the above convention. For any bounded spectral band B, the joint stationary process and the generalized white noise can be filtered with square-integrable band filters; white noise is recovered from q,b increments, so this is a jointly stationary representation, not a claim of independence. Approximate by smooth filters if needed. Write P_B for the stationary time spectral projection, applied to centered variables. The triangle inequality gives

||P_B b||_2 <= (sup_{omega in B}|omega|) sqrt(nu_q(B)) + sqrt(q0 |B|/(2pi)).

In particular B=[-Omega,Omega] gives ||P_B b||_2/sqrt(S) <= Omega + sqrt(2 Omega/(pi chi)). This is an exact upper including the actual martingale, not a hand-waved cancellation of the low-frequency force. From H=b+(q-m)L,

||P_B(H-EH) - P_B((q-m)L-E[(q-m)L])||_2 <= Omega sqrt(S) + sqrt(q0 Omega/pi).

If in addition the actual energy coefficient L is self-averaging in the **weighted** sense E[Z^2 (L-ell_R)^2]->0 for a deterministic bounded ell_R (e.g. uniform standardized fourth moments and L4 self-averaging suffice), then in any band Omega_R->0 with nu_q(B)/S->1, the sharp coherent-source identity follows:

||P_B(H-EH)-ell_R P_B(q-m)||_2/sqrt(S)->0.

Actual microscopic slowness implies normalized q spectral measures converge weakly to the atom at zero, by the Fourier characteristic-function criterion, so some sequence Omega_R->0 captures asymptotically all q variance. If ell_R has positive lower floor, the hidden source has the same nonzero normalized spectral mass as q with its coefficient ell_R squared. Weighted self-averaging has NOT been proved in actual M1 and is not needed for sections 2-3.

## 5. Additional exact radial and gradient Ward rows at the same physical frequencies

Let E2=<psi^2>, Q=<psi^4>, G1=<psi |Dpsi|^2>, G2=<|Kpsi|^2>, Agrad=<psi^2 |Dpsi|^2>, Cgrad=<Kpsi |Dpsi|^2>. Define n=rank(P)/V and n2=Tr(K)/V. The actual stationary Itô polynomial identities (no continuum replacement of the cutoff) are

d(E2/2) = [n-9G-tau E2-Q/18+a G1]dt + sqrt(q0)<psi,dW>,
d(G/2) = [n2-9G2-tau G-Agrad/6+a Cgrad]dt + sqrt(q0)<Kpsi,dW>.

The first uses integration by parts; in the second <Kpsi,P psi^3>=3 Agrad and K commutes with P. The martingale rate spectra are white with ensemble intensities q0 E E2 and q0 E G2 (martingale increments are orthogonal, no independence from the drift claimed). Actual E E2, E G2, Var E2 and Var G are uniformly bounded by the archived moment estimates. For band B=[-Omega,Omega] the two centered drift rows therefore have L2 spectral norms <= C (Omega + sqrt(Omega/V)). On a critical candidate S->0, chi->infinity, at Omega=o(sqrt(S)) this is o(sqrt(S)). Thus the true slow critical covariance matrix of the actual nonlinear radial and gradient sources has two more almost-null rows, *simultaneously* with the exact q-force row. In particular one cannot independently assign source exponents by comparing equal-time variances of gradients and cubic terms. The null rows themselves do not force positive definiteness or eliminate the signed cancellation; an actual spectral matrix or genuine mixing upper is still needed.

## Verdict and next step

This strengthens the first gate's bottleneck from an order-one conditional response requirement to a genuine low-frequency necessary singular hidden-source susceptibility, with a noise-paid actual Ward certificate. It does NOT establish that the hidden source is short-range or that its actual low-frequency mass has the necessary sign/coherence. No true zero-field critical point, rigorous exclusion of one, actual A/B critical difference, or Gate D exponent follows. The previous conditionally verified single R3 A<B is unchanged. Next: attack/prove the actual hidden-composite low-frequency matrix upper or nonzero singularity in the original zero-field fixed-drive model, rather than more finite-box KL proof or substituting a Gaussian or clamped law.

Analytic only; no new physical data or integrations.
