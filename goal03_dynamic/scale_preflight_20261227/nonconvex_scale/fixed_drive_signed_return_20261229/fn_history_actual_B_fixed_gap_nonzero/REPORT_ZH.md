# Actual B nonzero beyond sufficiently short lag: analytic exceptional set and exact five-frame derivative certificate

Original fixed-drive true continuous stationary M1, sharp Fourier ball, unchanged B detector, five frames. No new samples. R3–6 odd×odd projected current was established in ACTUAL_B_PARITY_SECTORS_NONZERO_ZH.md; this packet extends the finite-lag statement but does **not** settle h=.004.

## 1. Actual sectorial generator, not a Gaussian frequency argument
Fix finite R. Write ρ for actual positive-arm stationary density, G=∇U4, v=b−∇logρ, L=Δ+b·∇. Use the previously proved true global log-tail remainder Lipschitz: logρ=−U4−U2+χ3+χ2+W, ||∇W||∞<∞ (finite-R constant), χ3,χ2 homogeneous and C¹ on sphere. Hence
    −x·∇logρ ≥ c_R |x|⁴−C_R,   |v(x)|≤C_R(1+|x|²).
The first follows Euler x·G=4U4≥u||x||⁴/6 and lower degrees; second follows cancellation of leading quartic drift. For smooth compactly supported real or complex f, integrate div(xρ |f|²):
    Eρ[−x·∇logρ |f|²] = N||f||²+2 Re Eρ[bar f x·∇f].
Cauchy and r²≤εr⁴+Cε imply
    Eρ[|x|⁴ |f|²] ≤ C_R(||∇f||²+||f||²).
This extends by weighted Sobolev completion. Therefore |〈f,v·∇g〉|≤C_R(||∇f||²+||f||²)^1/2||∇g||. Since div(ρv)=0, T=v·∇ is skew on the core and on the form domain. The form of −L on H¹(ρ), a(f,g)=〈∇f,∇g〉−〈f,Tg〉, is closed sectorial after a positive norm shift; real diagonal equals ||∇f||². The sectorial form theorem yields holomorphic semigroup in a nonempty sector containing the positive real axis. It is the actual Markov semigroup: on smooth compact test functions its generator is the original differential operator; diffusion has locally smooth coefficients, true confining nonexplosion, stationary law and unique martingale problem. Equivalently by energy uniqueness of the stationary L² weak evolution (local cutoff then H¹ form). The stationary Markov solution is in the form energy class by the usual dissipation identity, and the form solution agrees; no new stationary reference. Constants and sector angle are only finite-R. Repeat for negative drive by exact physical parity.

## 2. A bounded actual two-frame odd×odd witness already suffices (except isolated lags)
The previous actual finite-R tail proof establishes that the R_B-odd component of the visible stationary current measure is not the zero finite signed vector measure for R3–6. Here R_B is internal field/translation sign swapping parity on the B coordinates, commuting with Gaussian detector. Let F,G be Gaussian-smoothed bounded single-frame characteristic functions, with their real/imaginary parts. The derivative of their two-frame contrast is
    A'_{F,G}(0)=〈F,LG〉_ρ−〈G,LF〉_ρ=2〈F,TG〉_ρ.
Odd physical-drive/parity projection takes half difference of this with its R_B-reflected counterpart, evaluating on R-odd current measure. For Fourier frequencies ξ,η the complex value is proportional to iη· Fourier[mathscr J_-](ξ+η), times both nonzero detector factors. Nonzero vector Fourier transform implies some ξ,η such that it is nonzero; choose real or imaginary characteristic pair component that preserves nonzero signed derivative. Thus there exists a fixed bounded real two-frame witness A_R(t) with A_R(0)=0, A'_R(0)≠0, using original detector only. By §1 A_R is real analytic on (0,∞). It cannot vanish identically since near0 its derivative is nonzero. Its positive-time zeros Z_R are isolated (locally finite on compact subsets of (0,∞)), none sufficiently close to0.

The same witness can be applied to pairs of original movie exposures separated by jh, j=1,2,3,4. If odd×odd posterior J_B(h) is zero on the WHOLE five-frame movie, all such bounded tests must have zero contrast. Thus
    {h>0:J_B(h)=0} ⊂ ⋂_{j=1}^4 (Z_R/j).
In particular true original J_B(h)>0 for every h outside a locally finite exceptional set; same simultaneous conclusion for R3–6 outside union of these sets. This is stronger than sufficiently-short-time only but not proof for the specified h=.004: analyticity does not exclude a rational fixed time, and even four simultaneous zeros are not analytically impossible. No assertion for R7/8 current: existing static parity positivity there is a distinct sector.

## 3. Actual five-frame gives strong derivative-to-fixed-lag sufficient threshold
Use A_R above. Its derivatives through order5 exist on [0,4h] for Gaussian-smoothed characteristics: true L^j on each exponential is polynomial times exponential with polynomial degree≤3j; all fixed-R stationary moments finite. Localizing generator action and use semigroup contraction justify differentiation. Write explicit interpolation derivative
    Q_h=[48A(h)−36A(2h)+16A(3h)−3A(4h)]/(12h).
Since A(0)=0, this is derivative at0 of degree4 interpolant across nodes 0,h,2h,3h,4h. Generalized Rolle exact interpolation remainder: subtract interpolant and C ∏_{j=0}^4(t−jh), select C to make derivative at0 vanish; repeated root plus four nodes gives f^(5)(ξ)=5! C. Consequently
    |A'(0)−Q_h| ≤ (h⁴/5) sup_{0≤t≤4h}|A^(5)(t)|.
At h=.004, h⁴/5=5.12×10^−11 exactly. So strict
    |A'_R(0)| > 5.12×10^−11 M_{5,R}
proves nonzero original J_B(.004) without requiring that A(h) itself has the small-gap sign. Q_h is an actual bounded original movie test after multiplying by h and normalizing total coefficients. Pure payoff from already budgeted four lags, not extrapolating weak drive or changing detector. The fifth derivative cap can be obtained from actual forward generator alone:
    M_5 ≤ ||F||₂||L⁵G||₂+||G||₂||L⁵F||₂
plus reflected counterpart with projection factors (or equivalent sign-arm norms). No adjoint unknown score derivatives necessary. Upper moments through degree30 in generator polynomial square can suffice with true stationary moments, although likely loose. At present the tail current proof has no explicit useful |A'_R(0)| for a bounded characteristic, and no matched high-degree norm ledger at each R4–6. Thus this criterion is rigorous but UNPAID; no new sampling or mathematical giant graph run. Merely choosing a high-amplitude rare witness may make derivative minuscule, and analytic exceptional-set proof does not fix this quantitative debt.

## 4. Scope
Actual true M1, finite R3–6 nonzero odd×odd direction for generic engineering lag, precise full-five-frame fixed-gap sufficient test. No claim for exact original .004 beyond prior legitimately certified cases; no uniform critical-family lower, no Jp dominance, Gate D remains unpassed. This route cleanly identifies what a targeted future mathematical moment/certificate would need, rather than repeated static tail computations.
