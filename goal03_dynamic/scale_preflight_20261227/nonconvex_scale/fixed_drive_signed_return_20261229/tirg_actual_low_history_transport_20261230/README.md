# First gate: rank-free low-history-to-high response gain and a necessary critical transport cost

2026-12-30. Original fixed physical drive zero-external-field M1. Pure analytical extension of 9170d4f. This controls arbitrary DIFFERENT prescribed low histories with the same high noise and turns the required low-history memory into a concrete conditional path transport lower bound. It is not a uniform upper bound on the actual low history law and does not pass Gate D.

## 1. Retain both quartic and gradient product in the common adjoint metric

Let H be the complete upper union (or any K-invariant subset) with physical radii >=beta, K=-Delta, C=9K+tau, s=.24, G=I-sK_H, M=G^-1. For two high paths with DIFFERENT complete prescribed low histories, write their whole-field difference l+d (l in L, d in H), and secant fields psi_u, 0<=u<=1. W=integral_u psi_u², barpsi=integral_u psi_u. Same high additive noises cancel. Exact secant high difference:
    dot d = A_H d + F_l,
    A_H=-C-P_H W P_H/6+2aP_H Dbarpsi dot D,
    F_l=P_H[-W l/6+2a Dbarpsi dot Dl].
Mass and kinetic cross terms vanish by orthogonal invariant splitting.

Set v=M d, P_v=integral_u||psi_u v||², Q_v=integral_u||v Dpsi_u||². The actual adjoint metric identity from 826822c with segment average gives
    <Md,A_H d>=<Gv,A_H* v>
      <= -<Gv,Cv>-(1-4s)P_v/6-s Q_v/6
         +2a<v Dbarpsi,DGv>.
Here Jensen controls norm of v Dbarpsi by sqrt Q_v; original product bandwidth <=2. Instead of using all gradient product damping spend only fraction 0<sigma<1:
    2a<v Dbarpsi,DGv> <= sigma s Q_v/6 + 6a²/(sigma s)||DGv||².
Hence
    <Md,A_H d> <= -kappa ||M^.5 d||² - c_P P_v-c_Q Q_v,
    c_P=(1-4s)/6, c_Q=(1-sigma)s/6,
    kappa=9beta²-.234-(6a²/(sigma s))beta²(1-s beta²),
provided increasing spectral coefficient (9-6a²/(sigma s)>0) and positive margin. All are deterministic in ANY full actual/controlled backgrounds.
For beta>=.75, choose sigma=.8: c_P=1/150, c_Q=.008, kappa>=3.35056640625>3.35. For beta>=.19 choose sigma=.99, still strictly positive kappa (direct rational check), with smaller gradient reserve. Full same-complement high metric stability from preceding work is thus strengthened by retaining BOTH products. No shell diagonalization.

## 2. Arbitrary low path forcing without a low-rank or supremum loss

Define P_l=integral_u||psi_u l||². By Cauchy/Jensen the low forcing term satisfies
    <Md,F_l> <= (1/6)sqrt(P_v P_l)+2a sqrt(Q_v)||Dl||
      <= (c_P/2)P_v+(c_Q/2)Q_v+P_l/(72c_P)+(2a²/c_Q)||Dl||².
Therefore, E_M=||M^.5d||²:
    dot E_M +2kappa E_M+c_P P_v+c_Q Q_v
       <= P_l/(36c_P)+(4a²/c_Q)||Dl||².
This exact nonlinear secant estimate holds for DIFFERENT prescribed low paths, not simply shifting q or holding low complement fixed. In particular for beta=.75 the constants on the right are 25/6 and 48.6. No R factor, no rank, no L-infinity of l or psi. It applies for high state differences with arbitrary initial high values and the same high driving noise.

For q-force output with q reset the same in both paths, l has zero constant part. Exact difference (sign convention immaterial for its bound) is
    Delta b_q = -(1/6)<W,l+d>+2a<Dbarpsi,D(l+d)>.
Inserting d=Gv, the potentially troublesome W d term is controlled by retained products WITHOUT estimating psi K v in norm. Spatial IBP:
    <psi_u²,Gv>=<psi_u²,v>-s<K(psi_u²),v>,
    K(psi_u²)=2 psi_u Kpsi_u-2|Dpsi_u|².
Therefore with Zbar=integral_u ||psi_u||², Gbar=integral_u||Dpsi_u||², G2bar=integral_u||Kpsi_u||²,
    |<W,d>| <= sqrt(P_v Zbar)+2s sqrt(P_v G2bar)+2s sqrt(Q_v Gbar).
Likewise |<W,l>|<=sqrt(P_l Zbar), |<Dbarpsi,D(l+d)>|<=sqrt(Gbar)(||Dl||+||d||) since cutoff <=1. Thus the average expected absolute force difference is controlled by the energy and its two retained products using Cauchy across field/time/segment. If both reset paths have bounded expected average Z,G,G2,Q (as proved for the actual reset marginals in 9170d4f), this yields
    E avg |Delta b_q|
      <= C sqrt( E avg(P_l+||Dl||²) + E E_M(d_initial)/T )
for same interval length T. A late output interval [a,b] with b/(b-a) bounded can use the full [0,b] input energy, with only that bounded ratio in C. If the q values differ, add |tau| avg |l_0|; other terms are unchanged. This is a rigorous rank-free route; no difficult product inverse multiplier or pointwise force Lipschitz assumption is made. It also strengthens the control of high finite secants against soft external histories.

By spatial and time/probability Holder, for low paths supported below beta<=1,
    E avg P_l <= (E avg integral_u ||psi_u||_4^4)^.5 (E avg ||l||_4^4)^.5,
    E avg ||Dl||² <= (E avg ||l||_4^4)^.5.
If initial high states agree and q is reset identically, 
    |E avg(b_q^1-b_q^2)| <= C (E avg ||l||_4^4)^.25.
The field moment factor in C depends only on the two fixed reset marginals. The secant field Q is bounded by their average Q by convexity. Thus this bound holds for ANY coupling of those marginals with common high innovations.

## 3. Necessary critical conditional low-history transport

Use the regular slow critical candidate with nondegenerate standardized scaling and positive/negative normalized initial q gates h_+,h_- of 9170d4f. To erase the old high state take the additional quantitative slow-window hypothesis there: choose a_R,b_R with late length b-a comparable to b and diverging, eps_R(b)->0 and exp(-kappa_H a)/sqrt(S)->0. For example a,b comparable logarithmic windows under conventional polynomial clock. This is not inferred from just fixed-time slowness. Fix H radii>=.75 and reset q to common m_R, start high from deterministic zero at time 0 and use shared actual Brownian high innovations W_H, other complement non-q paths Y actual. The late reset-force mean on these two normalized q slices differs by >= c sqrt(S) eventually (9170d4f, including nonlinear finite shift). Actual reset Q local-cell moments are uniform and this determines all constants for Sec.2. No integration is performed.

The crucial conditioning order: W_H is fresh high Brownian noise starting at 0, independent of initial q, although endogenous Y is correlated with both. Let mu_w be the actual law of Y paths on [0,b] conditional on W_H=w, and mu_w^+,mu_w^- the corresponding normalized initial-gate tilted laws. If 0<=h_±<=1 and E h_±>=p0, independence of high innovations and initial q gives
    d mu_w^± / d mu_w (Y)
        = E[h_±(Z_initial)|Y,W_H=w]/E h_±
        <=1/p0
for a.e. w. We never assume Y independent of W_H or pi high noise conditionally independent of Y.

Use a coupling of the two conditional Y laws for each common w, reset high states identically zero, then Sec.2 applies to their difference. In the normalized physical path metric
    d4(Y1,Y2)=(b^-1 integral_0^b ||Y1(t)-Y2(t)||_4^4 dt)^.25,
the averaged force separation and the rank-free bound give
    E_w W_4(mu_w^+,mu_w^-)^4 >= c' S².
Here W_4 is the fourth-Wasserstein cost in metric d4, and measurable near-optimal couplings suffice; finite R paths are in separable path spaces with finite moments. Initial high erasure and the log-window condition are as above. By W4 triangle and Minkowski, at least one gated conditional distribution must differ from its actual reference mu_w by the same order:
    max_{±}(E_w W_4(mu_w^±,mu_w)^4)^.25 >= c'' sqrt(S).
Equivalently define bounded-tilt transport modulus
    K_p0(mu)=sup_{nu<<mu, dnu/dmu<=1/p0} W_4(nu,mu)^2.
Any such candidate needs E_w K_p0(mu_w)^2 >= c''^4 S² (where general nonmeasurable supremum can be avoided by simply using the two displayed concrete tilts). This is an explicit required distributional low-history change, after the direct q variation and high initial state have both been removed. No confusion with an unconditional covariance, since the coupling keeps exactly the same high innovations.

## 4. Transport/concentration criterion that WOULD exclude regular criticality

A useful sufficient condition would be a uniform bounded-tilt low history coupling modulus o(S) in squared d4 cost (in the averaged norm above). For example a conditional Gaussian-Lipschitz representation of mu_w at physical scale sqrt(q0), q0=2/V, would be incompatible with chi=V S diverging. To make this precise, the Gaussian bounded-tilt W4 lemma needed here is dimension independent and stronger than merely quoting a T2 inequality:

Let nu=f gamma with 0<=f<=M, gamma standard Gaussian. Realise gamma as endpoint Brownian, tilt by f(B_1); Follmer drift v_t=grad log(P_{1-t} f)(B_t) gives B_t=tilde W_t+integral v dt under nu, tilde W standard Brownian. Its action A=int||v||² obeys log f(B_1)=int v d tilde W+A/2. By the nonnegative exponential local martingale, for 0<lambda<1,
    E_nu exp(lambda(1-lambda) A/2) <= M^lambda,
since log f<=log M. Bounded smooth positive approximations and localisation justify general bounded f; the uniform tail bound passes to weak limits. Coupling Gaussian endpoint tilde W_1 with nu endpoint B_1 gives
    W4(nu,gamma)^4 <= E A² <=128 sqrt(M)
by lambda=1/2. The crude constant suffices. For an L-Lipschitz image F of gamma (for d4), bounded tilt of its image lifts by f(F), so its W4 to the original image is <=C(M)L. Finite-dimensional Gaussian path approximations with uniform CM Lipschitz constants give the analogous path-space criterion (or use the finite-grid formulation). Consequently, if the actual conditional low-history law had such representations with averaged fourth Lipschitz scale o(S²), it could not support the proved gate separation. In particular averaged scale O(q0²) gives a contradiction. This states a sharp possible no-go target, NOT an assertion of the missing representation.

There is an actual related bound for fresh noise **given the entire initial full state**. Condition on high Brownian path and fixed initial full state. In the original full dynamics L-noise innovation is independent Gaussian. Its Cameron-Martin perturbation h produces full difference with same initial and high noise; the global finite-time metric growth 015f62c bounds sup ||d||_2 <= C_T sqrt(q0)||h||_L2. The projected low path has ||P_L d||_4 <= (rank L)^(1/4)*C||d||_2 by Fourier eval and L2-Linfinity interpolation. Thus on FIXED T the conditional fresh low-history map has CM-to-d4 Lipschitz <= C_T V^(-1/4) at most, even though it may contain critical modes (there is no long-time mixing assumption). The bounded-tilt lemma yields W4^4 <= C_{T,M}/V for tilts of those fresh innovations at fixed high noise and initial state. This is o(S²) if chi>>sqrt(V), as in conventional 3D critical scaling with eta<.5. It does not apply directly to initial-q label tilts, which alter the initial-state mixture, or unjustifiably extend C_T to logarithmic windows. It further isolates why new physical noise alone cannot supply the transport on the usual critical amplitude scale; old initial correlations and the ensuing endogenous low path remain to be controlled.

## 5. Status

The required critical memory is now constrained by a specific actual low-history conditional transport cost, under the explicit slow-window condition for erasing high initial state. The full joint high response has a rigorous rank-free input/force gain with respect to low paths. The key unknown is an ACTUAL sufficient upper bound on the bounded-tilt transport of the remaining low histories including initial state, or another proof of the original critical point/no-go. No conclusion about critical family, physical clock, theta or Jp dominance. Gate D OPEN. No new integration, confirmation or collaborator action.
