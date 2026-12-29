# Actual A-exclusive conditional replica bound, including original full-film rare-mark weights

Companion to DIRECT_SHARED_COVARIANCE.md and the exact conditional Gaussian bridge. It is a true-noisy-density estimate, not an independent physical path restart. Uses matched original common film S and the same exclusive A latent detector vector X and readout Y=X+N, N~N(0,Sigma) independent conditional on latent path/S. Let G=sigma X_q^phys be the actual hidden marked row (q=±c_B), k_s(x)=E[G|S=s,X=x], r(s,Y)=E[G|S,Y]-E[G|S]. Vector G is allowed. All conditional distributions below are those of the original stationary physical sign-arm mixture and its actual shared noisy readout.

## 1. Exact antisymmetrization

Fix S=s. X,X' are mathematical independent replicas of the same actual conditional latent X law, with detector densities g_x,g_x'. Let p_s(y)=E[g_X(y)] be its actual conditional A readout density (strictly positive). Then

p_s(y) r(s,y) = (1/2) E[ (k(X)-k(X'))(g_X(y)-g_X'(y)) |s ].

Cauchy using weight g_X+g_X', whose expectation=2p_s, gives the pointwise estimate

p_s(y) |r(s,y)|² <= (1/2) E[ |k-k'|² (g_X-g_X')²/(g_X+g_X') |s ].

No pointwise lower p_s, no independent product film baseline. Integrate actual original readout y. With d²=(X-X')^T Sigma^-1(X-X'), the triangular discrimination T(d)=integral(g-g')²/(g+g') <= min(2,4(1-e^{-d²/8})) <= min(2,d²/2). The middle bound uses (u-v)²/(u+v)<=2(sqrt u-sqrt v)² and the exact equal-covariance Gaussian affinity e^{-d²/8}. Thus

E[|r|²|s] <= E[|k-k'|² min(1,d²/4)|s].                    (1)

Also conditional expectation contraction gives the separate cap Var(k|s)=(1/2)E|k-k'|². If a true conditional Lipschitz L(s) controls k in actual whitened coordinates, (1) <= L(s)² E[d⁴|s]/4. These are conditional sources to be proved, not asserted for the real M1. No latent X in (1) is assumed to be observed by the instrument; the replicas are only integrals.

## 2. Weighted extension for the actual B direction mark, no fake common-film weight

Let 0<=psi(s,y)<=1 be **any** observable original A-film weight. Multiplying the pointwise inequality before integrating proves

E[psi(S,Y)|r(S,Y)|²|s]
 <= (1/2) E[ |k-k'|² T_psi(X,X') |s ],
T_psi(x,x')=integral psi(s,y)(g_x-g_x')²/(g_x+g_x')dy.       (2)

This is also valid for an original full A/B observable weight W (0<=W<=1) that is not A-measurable, by taking psi=E[W|Y_A] under the true joint noise coupling. This tower is exact because r is A-observable. In particular W=W_B², where W_B=original B sign/playback posterior; E psi=J_B². Do not replace psi by E[W|S] unless that conditional equality is proved.

For u_x=E_{g_x} psi(s,Y) in [0,1], define
C(d,u)=u min(1, 2 d²[log(1/u)+(log2)/2]+d⁴/8), C(d,0)=0.
Then

T_psi(x,x')<=C(d,u_x)+C(d,u_x').                           (3)

Proof: (g-g')²/(g+g')=(g+g') tanh²(L(y)/2), L=log(g/g'). Under g_x, L=d Z+d²/2 up to the sign convention and Z~N(0,1) (under the other law opposite mean). Since tanh²(L/2)<=min(1,L²/4), use L²≤2d² Z²+d⁴/2 and the Gaussian entropy bound E[psi Z²]<=4u_x(log(1/u_x)+(log2)/2), from E exp(Z²/4)=sqrt(2) and density psi/u_x<=1/u_x. This gives (3), including d=0 where zero. No independence assumed between psi, k, X or X'; the pair weight is retained.

Combining (2),(3) and pair symmetry yields the stronger joint conditional target

E[W |r|²] <= E[ |k(X)-k(X')|² C(d,u_X) ],                (4)

where the outside expectation is over original S and true same-S analytic replicas. u_X is the actual detector-smoothed conditional A-projection of W, with E u_X=E W (J_B² for W_B²). This avoids cross-dividing by an original posterior density or substituting a hidden p_B. The joint dependence of u_X, d and Δk remains.

One sufficient physical scaling regime: if every fixed-order L^p norm of the actual regression difference Δk is at most p_B xi^{o(1)} and p_B,J_B have independently finite-power lower bounds, then even C<=u_X gives by Holder E[Δk² u_X]<=p_B² J_B^{2(1-1/p)} xi^{o(1)} and taking arbitrarily large fixed p gives p_B² J_B² xi^{o(1)}. This is a genuine conditional regression requirement, not automatic from k's raw field moments or Gaussian smoothing. Alternatively directly certify the weighted pair moment in (4), which can exploit small actual whitened spread via the d factors. If whitened spread does not shrink or hidden regression increments are not marked-small, (4) exposes rather than hides the missing physical step.

## 3. Frozen witness parity reduction for B06

In the actual equal four-arm mixture, the drive inversion R and time playback T commute as orthogonal transformations of the original B movie. For any square-integrable original movie test f define f_sigma=(I-R)(I+T)f/4 and f_sigmaeps=(I-R)(I-T)f/4 (composition operators on test functions). These are orthogonal L² projections. They preserve respectively E[sigma f] and E[sigma epsilon f], reduce second moment, and make the other mark overlap vanish identically. Thus a frozen finite original-film test bank can be projected before independently certifying signed moments, without changing observation budget. A non-reversal-invariant prefix must be transformed along with the other film factors; no assumption that it is individually invariant. A lower estimate dist(0, certified signed numerator interval)^2/(certified upper second moment) applies, separate from critical-scale extrapolation or any upper estimate.

This is a handoff to existing B02/B03/B04/B06 work: first price one actual named prefix and q exposure's joint regression pair term (4), not an unrelated reciprocal density or substituted independent movie. The unmarked even J² proxy term has no p_B guarantee and must stay separate. No physical data or confirmation, no gate change.
