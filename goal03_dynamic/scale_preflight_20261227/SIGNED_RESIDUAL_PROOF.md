# Cross-scale feasibility: direct two-sided estimate in signed density, before spending trajectories
2026-12-27 Shanghai. Original model and freeze unchanged. Goal is to reduce both sides of R=log I_A−2log I_B, not another single upper endpoint. No confirmation data.

## 1. Precision problem
Using the fixed-box final A upper and earlier compatible A/B endpoints, R lies between -2.0453383 and 9.8778024; full width 11.92314. A alone contributes 9.803485 (multiplicative ratio 18096.7) and B contributes 2.119656. Over a decade the illustrative near-four-dimensional slope 1/6 gives signal 0.383764, not a three-dimensional prediction. A sufficient preflight resolution target is combined endpoint contrast width below this signal; with symmetric budgets and all four individual KL bounds having equal U/L=r, 6 log r < .383764, or r<1.06605 (~3.20% symmetric relative halfwidth). This is not a lowered gate or a required exact budget allocation. Correlated, certified estimates can do better; correlation cannot simply be assumed from common pseudorandom seeds. See preflight.json.

## 2. Exact quadratic two-sided certificate
Let P,Q be forward and reversed measures on the SAME physical path with observation C and compatible reversal. For camera A we are FREE to lift to the +g/-g sign mixture because the exact field-inversion/half-translation T fixes the camera; physical visible laws remain exactly the same (see ACTIVE_SIGN_WARD.md in the preceding checkpoint). Let m=(p+q)/2, a=(p−q)/2 as densities relative to a common reference. x=a/m, x_C=E_m[x|C]. Define J_C=E_m x_C². For any fixed visible function φ,
\[
L_φ=2 E_m[x φ(C)]-E_m φ(C)^2,\qquad J_C=L_φ+\|E_m[x-φ(C)|C]\|_{2,m}^2 .
\]
The lower witness is measurable via an exact forward/reverse contrast (E_P φ−E_Q φ), minus the symmetric second moment. No fitting on confirmation data. The identity is a Pythagorean square, so errors are quadratic, not linear in the norm of a residual.

Any z with E_m[z|C]=0 yields J_C≤L_φ+E_m(x−φ−z)². In finite-dimensional coordinates (y,h) with y the visible measurement including noise, z=div_h(m v)/m has conditionally zero mean under integrability and vanishing boundary flux. Thus one may use conditional Stein controls.

An even simpler route dispenses with evaluating a hidden score: take any reference signed and mixture densities a0,m0 (m0_C positive), define φ=a0_C/m0_C; a0−φ m0 has zero visible pushforward exactly. The conditional contraction then gives
\[
\boxed{ L_φ\le J_C\le L_φ+\mathcal E,\qquad
\mathcal E=\int\frac{[a-a_0-\phi(C)(m-m_0)]^2}{m}. }
\]
If a reference conditional computation is approximate, explicitly add the certified residual pushforward in the same norm; never assume zero. A common reference m0 on its own does not prove comparability; the true denominator must be paid. This is exactly a signed transport error, NOT the absolute KL of full physical/reference paths. Polynomial reference a0 can be signed; m0 may be a positive passive law. Bounds apply conditionally to any deterministic/proven estimates of L and E. For actual physical law with measurement reversal, I_C=2 E_m[x_C atanh x_C]; hence I_C≥2L_φ, and I_C≤2(L_φ+E)+a separately paid nonlinear tail. The excess function f(x)=2x atanh x−2x² is even and convex, so by Jensen its integral is ≤ that of the full lifted x. It is also ≤ (2/3)E_m |atanh(x)|^4 from |u−tanh u|≤|u|³/3. Use original posterior cutoff proof if this fourth-moment fee is too loose. Reference-side Gaussian calibration can evaluate actual marginal fee; that is not generally available for physical field.

## 3. Why sign-lift matters
Original active field has exact P_A(g)=P_A(-g) including finite movie noise because parity T=-tau_half_x fixes the three A modes. Lifting sign mixtures removes all odd terms in p and q *before any Cauchy bound*. For passive stationary reference m0 and a0 chosen as g² times the second-order signed density, then if the true lifted densities have the indicated weighted L² expansion, a-a0=O(g⁴), m-m0=O(g²), φ=O(g²). The error E=O(g⁸), compared with J_A~g⁴ when the allowed signal is nonzero. This estimate needs the weighted true-denominator control and cannot be extrapolated from a tiny convergence radius to g=.02. Unlifted absolute odd score errors are O(g) and are fatal for A.

The known continuous-steady sign-mixture log-ratio identity L=a_even+2atanh(tanh u*tanh(Q/2)) also retains cancellation exactly. Set A=tanh(a_even/2), B=tanh u*tanh(Q/2). Its lifted direction posterior is x=(A+B)/(1+AB). Globally |x-A-B|≤|AB| (since |A+B|≤1+AB). Set t=a_even/2, q=Q/2; then
|x-(t+u q)| ≤ |t|³/3 + (|u|³|q|+|u||q|³)/3 + |t u q|.
All terms retain even sign parity. This polynomial proxy is not asserted small at physical g=.02. The true stationary even/odd boundary density corrections and rare tails still need explicit proof. The approach targets these jointly instead of charging an O(g) hidden current separately.

## 4. Diagnostic verification; not a physical result
stein_ou.py: ordinary-float two-block noisy five-frame OU exact marginal KL against general conditional Gaussian Stein residual. Quadratic lower+residual pricing is checked. At g=.02, A's interval ratio 1.020214 even without sign lift (triangle pricing 1.77283), B ratio 1.000620. sign_stein_ou.py: the +/-g strong block is independent in this benchmark, so sign lift makes it a common factor *exactly*. At g=.02, A ratio 1.000000109 (ordinary float, high precision check still needed). This removal is a calibration, not proof of a common factor in the interacting field. finite_parity.py: separate exact-rational 6-state nonproduct hidden chain with both symmetric and skew drive, 7776 paths, sign symmetry, nonzero even directional signal. It verifies reference signed-residual identity against true exact J, retaining all higher coefficients. Inspect results; use true denominator. No fits or fresh physical data.
