# Actual zero-mode score cannot carry divergent filtered current: explicit noise-scale bound
2026-12-30 original continuous M1, fixed physical drive and zero field, −.234≤τ≤0. A direct actual directional score estimate eliminates the unknown stationary density from the current-growth test on the deepest fixed-mean mass window. It needs no conditional density, no negative-mass new samples or auxiliary Gaussian. This is an unconditional actual score bound, not a claim that the current itself is bounded.

## 1. True physical zero-mode Fisher information
Let V=R³, dψ=b ds+√(2/V)dB, q=∫ψ, Z=∫ψ², Q=∫ψ⁴, q-direction score s_q=∂_q logρ for the actual stationary density. With normalized constant vector e_0, the exact derivative along q is particularly simple:
$$
 b'(\psi)e_0=-\tau e_0-\Pi\psi^2/6 .
$$
No active gradient appears since D e_0=0. Fix L>0 and a deterministic smooth θ:[−L,0]→R with θ(−L)=0, θ(0)=1. The prescribed path variation θ e_0/√V is produced by the adapted Brownian control (θ'e_0−θ b'e_0)/√2. Actual terminal Brownian integration by parts (same finite-dimensional admissible controlled path argument as worker POWER, no conditional law replacement) gives
$$
 E[\partial_q g]/\sqrt V=E[g S_\theta],\qquad
 S_\theta=\tfrac1{\sqrt2}\int_{-L}^0(\theta'e_0-\theta b'e_0)\cdot dB.
$$
Consequently −s_q/√V=E[S_θ|ψ(0)] in L² and I_q/V≤ES_θ². By stationarity the right-hand side is exactly
$$
 \tfrac12\int_{-L}^0[\theta'^2+2\Lambda\theta'\theta+B_q\theta^2]ds,
 \quad \Lambda=\tau+EZ/6,\quad
 B_q=\tau^2+\tau EZ/3+E\|\Pi\psi^2\|_2^2/36 .
$$
Choose θ=sinh(√B_q(s+L))/sinh(√B_qL) (linear if B_q=0). Cross term is Λ; the other integral is √B_q coth(L√B_q). First establish the finite-L inequality using localization and the actual moments of ψ, then let L→∞ at fixed R. This gives the actual directional Fisher certificate
$$
 \boxed{I_q/V\le\tfrac12(\Lambda+\sqrt{B_q}).}
$$
The argument does not require any uniform mixing time or path perturbation asymptotics in L. It is an explicit form of the true directional path-score estimate, specialized to the zero mode and its exact gradient-free Jacobian.

## 2. Uniform strict numerical bound at −.234≤τ≤0
Let n_R=dimΠ/V, a=.18√3, t=.234, c=1/18−a²/16>0. The exact stationary Z equation and spatial integration by parts give
$$
 0=n_R-9EG-\tau EZ-EQ/18+a E\int\psi|D\psi|^2
 \le n_R-8EG+tEZ-cEQ .
$$
Indeed the active absolute term ≤(a/2)√(QG) by original bandlimit ||D²ψ||≤√G, and Young absorbs one G. Write x=√EQ, EZ≤x. For sufficiently large R, n_R<4.189. The actual worker conditional path energy theorem extends to −1≤τ≤0 and gives liminf EG≥.244, so eventually EG≥.243. Thus
$$
 c x^2-tx-(4.189-8\cdot .243)\le0 .
$$
At rational x=9.51 the polynomial is strictly positive (>.00468), hence x<9.51. Since τ≤0, Λ≤x/6<1.585 and B_q≤t²+x²/36<2.566981<1.615². Exact rational arithmetic verifies the strict margin. Therefore
$$
 \boxed{I_q/V<1.6\quad \text{for sufficiently large R}.}
$$
Absent use of the lower G receipt, x<11.865 gives I_q/V<1.99; this backup uses only the actual radial identity. Finite boxes may use their exact n_R in the same inequality; the displayed uniform 1.6 bound is asymptotic, not a finite-R3 claim. CHECK.json verifies rational endpoint arithmetic.

## 3. Consequence: score is at microscopic rather than amplified scale
Original velocity j=b_q−V^{-1}s_q, b_q=−τ q−q³/18−qA/6−C/18+aG. The proved true Fisher bound yields
$$
 E|j-b_q|^2<1.6/V.
$$
With U_X(s)=∫_0^∞e^{-u}X(s-u)du and P(X)=E U_X², the causal filter is an L² contraction, so
$$
 \boxed{\left|\sqrt{VP(j)}-\sqrt{VP(b_q)}\right|<\sqrt{1.6}.}
$$
In particular 1+VP(j)≍1+VP(b_q) directly on −.234≤τ≤0, including beyond the −.222 arbitrary-copy J0 window. The same microscopic difference applies to any positive-rate normalized causal exponential filter. The unknown full stationary density score therefore cannot cause divergence by itself: the actual physical scalar drift carries any divergent current power. This gives a simpler alternative to the signed shifted-force equivalence, requiring the actual original q,A,G,C histories rather than derivatives of density.

Filtering dq gives U_{b_q}=q-U_q-N_q (actual martingale filter ||N_q||²=1/V). Thus
$$
 \left| \sqrt{VP(j)}-\sqrt{V E|q-U_q|^2}\right|<1+\sqrt{1.6}.
$$
The last observable equals V times [S−∫_0^∞e^{-s}Cov(q(0),q(s))ds]; this follows by stationary scalar covariance and integrating the exponential kernel twice. This is a concrete fixed-physical-time band-pass variogram test with explicit additive uncertainty in square-root units, not an assumed dynamical exponent. Existing finite-burn correlation summaries do not give certified population values.

## 4. Limits
The actual microscopic score estimate is unconditional under the original stationary model and inherited actual energy lower bound. The remaining requirement is a true bound or growth proof on P(b_q) (or equivalently the signed hidden-force target); C_H remains the separate static debt. Do not confuse small score error with small drift, and do not acquire new data. Gate D remains OPEN.

Pinned actual energy and controlled path premises: a27605f168881a6725614e34f54bdbd9035225f5, round5/r4/conditional/CONDITIONAL_ZH.md §§3,4,7 and round5/power/POWER_ZH.md. Original current/variogram and polynomial target: 974a00d5657749ea82280967ef84a613ca8df5ed, 215b258f54e3f41731a4cc841f9108a02192468b.
