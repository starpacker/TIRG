# Deterministic planar-front reference for the field-bias obstruction (not actual stochastic Gate D)
2026-12-30. A useful physical distinction: even the noiseless nonconserved active equation has a phase-selection field shift due to interface motion, whereas the actual finite-noise UV-induced uniform source measured in R4/R5 is much larger. This does not close the original stochastic critical problem.

The recent primary result [Nonequilibrium nucleation theory for nonconserved fields (arXiv:2606.18911, section Active Model A)](https://arxiv.org/abs/2606.18911) explicitly studies competition of activity and external field in nonconserved scalar phase stability, in the **weak-noise** nucleation regime. We independently derive the one-dimensional deterministic reference for our own normalized coefficients. Do not apply their droplet/nucleation result as a strict statement for our stationary finite-noise sharp Galerkin model.

## Derivation
Drop the noise and projection *only for this reference*. Along coordinate with D=d/dx consider
```
psi_s=9 psi_xx+a psi_x²+t psi−psi³/18+h, t=−tau>0.
```
For an increasing translating planar profile φ(x−v s) joining the outer stable roots φ−,φ+ of f_h(φ)=tφ−φ³/18+h, the ODE is
```
9φ''+aφ'²+vφ'+f_h(φ)=0.
```
Multiply by exp(2aφ/9)φ', integrate entire interface; assuming smooth profile and zero derivative at both infinities,
```
v ∫ exp(2aφ/9)φ'² dx = − ∫_{φ−}^{φ+} exp(2aφ/9) f_h(φ) dφ = −I(h).
```
At bare h=0, φ±=±sqrt(18t); f0 is odd and positive on (0,φ+), exp weight is increasing since a>0. Thus I(0)>0 exactly, and v<0 for the increasing front: the positive phase invades. A static planar coexistence interface is impossible at h=0 in this deterministic continuum reference for every t>0,a>0, conditional only on the stated interface shape/endpoints.

In the three-root range, I'(h)=∫ exp(2aφ/9)dφ>0 (root boundary terms vanish). At the negative spinodal h=−(2t/3)sqrt(6t), I<0 by the sign of f between outer roots. Unique deterministic planar-front balance h_*<0. Small a expansion for fixed t:
```
I(0)=(2a/9)·(4 t m³/15)+O(a³), m=sqrt(18t),
I'_a=0(0)=2m,
h_*(t,a)=−(8/15) a t²+O(a³).
```
Sign is exact; numerical roots below via deterministic quadrature/bisection (not interval certified).

| tau | deterministic h_* (approx) | leading small-a |
|---|---:|---:|
| −.234 | −.009094 | −.009105 |
| −.200 | −.006644 | −.006651 |
| −.175 | −.005088 | −.005092 |
| −.15625 | −.004056 | −.004059 |
| −.30 | −.014942 | −.014965 |

There is no stochastic trajectory or new physical integration in this check.

## Connection and strict limitation
This deterministic field selection tends to zero as t→0; it **does not exclude** a deterministic critical point at tau=h=0. The stochastic original M1 has finite local noise even as V→∞ (noise amplitude per Fourier mode drops, number of modes grows). Its sharp projection additionally changes deterministic fronts. Thus the deterministic h_* cannot be substituted for its actual stationary field counterterm or prove no-go there. The actual original finite-noise R4/R5 mean uniform source aEG−EC/18 is about .13, order(s) larger than this deterministic shift. This emphasizes that the relevant original first-gate obstacle is the fluctuation-generated field and signed conditional feedback, not just front preference. The independent conjugate-field calibration (if chosen by user) must determine actual finite-noise field and mass rather than setting h=h_* or h=0 from a passive picture. Original Gate D remains OPEN.
