# First gate: genuine joint high-block input–output stability, bypassing pointwise shell multiplier

2026-12-30. Original zero-field physical fixed drive a=.18 sqrt(3), tau>=-.234 (tau<=0). No new trajectories, no altered dynamics. This is a uniform **time-integrated** stability theorem for the full simultaneous high-band tangent and finite secants, not a claim of instantaneous Euclidean contraction or a gate pass. It closes the previously open joint retarded operator control by a different route than the pointwise inverse multiplier of 6b52802.

## 1. Exact adjoint derivative energy and a product bound

Let K=-Delta be the physical Fourier multiplier, 0<=K<=1. Let H contain *all* retained real Fourier modes of physical radius >=beta, with beta>sqrt(.234/9). Write C=9K_H+tau I, D_C(t)=C+P_H M_{psi(t)^2}P_H/6, A_a(t)v=2a P_H(Dpsi(t) dot Dv). The true full background psi(t) lies in the **original full** cutoff. This proof works pathwise for any bounded measurable background on any finite time interval; localization handles the actual continuous stationary paths. Norms and inner products below include time integration (arbitrary total normalization), spatial integration. T_C is the zero-initial retarded inverse of partial_t+D_C. Its zero-terminal adjoint solves

    -partial_t chi + D_C chi = C^(1/2) h.

For arbitrary h define X=C^(1/2)chi, P0=||psi chi||², d0=||chi(0)||²/2 (use the same time normalization). Basic exact energy gives

    ||X||² + P0/6 + d0 = <X,h>,
    P0/6 <= ||h||²/4.

Test the same adjoint equation by Kchi, dK=||Dchi(0)||²/2<=d0. The orthogonal projection drops inside this pairing. Exact spatial IBP is
    <Kchi,psi² chi> = ||D(psi chi)||² - ||chi Dpsi||².
The physical Fourier support of the product psi chi is contained in the radius-2 ball, so ||D(psi chi)||²<=4P0. Consequently

    ||chi Dpsi||²
      = ||D(psi chi)||² + 6 dK + 6 <KX,X-h>.

This identity is why a generic weighted multiplier inequality for arbitrary v is unnecessary here: chi solves the actual-background conservative adjoint problem. For beta² I<=K_H<=I,

    <KX,X-h>
      = <K(X-h/2),X-h/2> - <Kh,h>/4
      <= ||X-h/2||² - beta²||h||²/4
      = (1-beta²)||h||²/4 - P0/6 - d0.

Combining the two exact energies,

    ||chi Dpsi||² <= 3 P0 + (3/2)(1-beta²)||h||²
                  <= (6 - 3 beta²/2)||h||².

No control of a pointwise maximum, no near-eigenshell condition, no independence of radial shells, no field moment closure.

## 2. Small-gain bound for whole joint high union

By adjoint duality and ||Dv||<=||C^(1/2)v||/sqrt(9+tau/beta²),

    ||C^(1/2) T_C A_a C^(-1/2)||_{L2_time -> L2_time} <= rho,
    rho² = 4 a² (6 - 3 beta²/2)/(9+tau/beta²).

This follows from <chi,A_a v>=2a<chi Dpsi,Dv>. Thus for every finite interval and any source F, the actual joint high response w=T_C(F+A_a w) has

    ||C^(1/2) w|| <= (1-rho)^(-1)||C^(-1/2)F||,

provided rho<1 (the conservative normalized T_C has norm <=1 by its usual energy identity). A Neumann inverse on time L2 is valid here and controls all repeated active/conservative inter-mode couplings. It is not a pointwise Jacobian inequality. Exact arithmetic in gain.py shows rho<1 already for beta>=.19: the high block covers >99.3% of the asymptotic 3D ball. For beta=.25, rho<.662; for beta=.6, rho<.505. The squared upper can be bounded at beta lower endpoint because numerator decreases and denominator increases. The estimates hold without inserting tau calibration or actual moment assumptions beyond the original mass window.

For homogeneous high tangent initial value w0 the same identity treats the conservative homogeneous solution as a known source: ||C^(1/2)w||_{L2_time} <= ||w0||/[sqrt(2)(1-rho)]. For gamma>0 multiply w by exp(gamma t), so replace C by C-gamma I, tau by tau-gamma. The proof is unchanged. For beta>=.25, gamma=.10 works uniformly at tau>=-.234; for beta>=.20, gamma=.01 works. This gives an exponentially weighted time-integrated memory bound with fixed physical time, **not** an asserted uniform pointwise propagator rate. In particular previous same-history proofs requiring pointwise contraction cannot automatically be reused without verifying their norm hypotheses.

## 3. Also true same-complement nonlinear finite differences

For two actual high paths sharing the entire prescribed complement and same high noise, subtract their equations. Along psi_s=(1-s)psi_0+s psi_1, the exact secant uses
    D_C=C+P_H M_{integral_0^1 psi_s² ds}P_H/6,
    A_a v=2aP_H D[(psi_0+psi_1)/2] dot Dv.
All preceding identities hold with P0 and product/gradient squared norms averaged over s. Product bandwidth remains <=2. Jensen bounds the gradient of the average in the active term by that average of squares. Therefore the *same* gain bound applies to the full nonlinear finite difference (conditional prescribed complement), with constants independent of R, actual fields, and path length. There is no inferred independence of full conditional histories.

## 4. Joint conservative tangent plus actual active force output

Also tighten the direct signed comparison of 8d22a88 by including the active q-force output on the *joint conservative* response. In notation there, B=fP_H psi²/6, D_a=2af P_H Kpsi, w_C=-T_C B, B_base=<-B+D_a,w_C>. For one field put u=P_H psi²,x=P_H psi, Z=integral psi², U=<u,C^-1u>. Complete C energy with shift a f C^-1 Kx and use Cauchy against psi, then scalar Schur minimization as before:

    Lambda-B_base >= tau - a² E_w<Kx,C^-1Kx>
       + (z + a E_w<u,C^-1Kx>)²/(6z+E_w U).

This is a weighted Cauchy inequality across time/field after the pointwise minimization. The original fixed-drive weighted regular-slice identity of 272f6906 gives lim E_w<psi²_nonzero,psi_nonzero>=18aG-6m Lambda, and the two squared norms are <=Y and z-m². If L=1/(9+tau/beta²), operator 0<=P_H C^-1 K P_H<=L I on the entire nonzero space. The positive-contraction disk inequality gives
    E_w<u,C^-1Kx> >= L/2 (18aG-6m Lambda - sqrt(Y(z-m²)))
                   >= L/2 (18aG - sqrt(z(36Lambda²+Y))).
Also E_w<Kx,C^-1Kx><=LG, E_w U<=Y/(9beta²+tau). This pays the actual active output without any thin-shell assumption or mean sign hypothesis. Use only the nonpositive part of the cross lower bound for safety.

A scalar multiplier improves this lower bound: in the conservative energy identity <B,w_C>+<w_C,D_C w_C>+endpoint=0, subtract eta>0 times this zero from B_base, then maximize over w_C. It yields upper (4eta)^-1||D_C^-1/2(D_a-(1+eta)B)||². Equivalently lower k M_s-(k-1)Lambda where k=(1+eta)^2/(4eta), s=2/(1+eta), and M_s is the above energy lower with D_a multiplied by s. optimized.py uses fixed rational eta list and the same 7400 weighted moment rectangles and exact outward roots. Strict resulting lower Lambda-B_base: beta=.60 >.00517, .65 >.01424, .70 >.02177, .80 >.03338. Smaller cutoffs remain inconclusive. Unoptimized proof and both certificates retained. Active input remains exactly
    B_dir-B_base = <T_C* (-B+D_a), A_a w>,
with joint w now known to have the uniform time-integrated bound in Sec.2. The remaining task is a sufficiently sharp *signed* bound on this residual and transfer from joint prescribed-complement response to true conditional low-history feedback. A norm stability result alone is not a sign or criticality result.

## 5. Scope and status

The simultaneous high-union integrated stability obstruction is removed, including finite differences and decay in history-L2. Stronger joint signed estimates and the genuine full conditional feedback are required for the first gate. Fixed-box IA<IB previously verified conditionally; true critical family, exponent and Jp dominance still unresolved. Gate D OPEN, no integration, no confirmation opening, solo analysis.
