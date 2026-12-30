# First gate: fresh posterior feedback vanishes on short windows; actual zero-mode force filter bound

2026-12-30. Original continuous fixed-drive zero-field M1. Pure analysis. No new physical integrations or confirmation data. Extends feb07e5 and 015f62c with quantitative, actual stationary bounds. The result separates newly generated hidden/posterior noise from the indispensable old-state/observed-history mixture even when ALL nonzero modes respond. It does not assume those hidden modes contract on long times.

## 1. Uniform short-window actual posterior concentration

Observe only q (or any fixed rank r of real Fourier coordinates), and condition on the initial full state/past plus its actual observed trajectory during [-T,0], with 0<T<=1. Denote this full information by G_T. H is the entire nonobserved complement; no restriction on its lowest physical radius. Use the global finite-time common metric bound U(t,s)<=(.76)^(-1/2) exp(.234(t-s)) from 015f62c, including exact same-complement finite secants.

In the high Brownian innovation conditional likelihood, the relative Gaussian score at t is the actual adapted martingale J(t)=int_t^0 U(s,t)* D_L(s)* dW_L(s), D_L=P_L Db P_H. The actual HS bound <= C r (Q+G+G2), all fixed moments, is from feb07e5 and 015f62c. On short windows BDG and Minkowski give the explicit lengths
    [||J(t)||]_p <= C_p sqrt(r(0-t)),
    [||J||_time L2]_p <= C_p T sqrt(r).
For each fixed observed history and initial state the high endpoint or sup path map is Cameron-Martin Lipschitz <=C sqrt(q0 T), q0=2/V, by finite-time growth and Cauchy in time (uniform T<=1). Reference Gaussian OU relative-score moment lemma of 015f62c therefore yields, for every normalized Lipschitz path/endpoint scalar,
    [F-E(F|G_T)]_p <= C_p sqrt(q0 T)(1+T sqrt r).
This is for the true conditional law, not a clamped substitute. It also holds for an endpoint at any intermediate time inside the interval, still conditioning on the entire observation interval through time 0: simply evaluate the high path at that time, and retain the same full posterior score. For fixed r, constants are uniform R and T<=1.

Apply the same dyadic Lipschitz-extension argument of 015f62c to b_q (or a fixed real modal force), using actual all-order spatial L4 moments. For example Db_q=-tau e0-P psi²/6+2a Kpsi is uniformly Lipschitz bounded on each convex spatial L4 ball by C(1+M²). Two conditionally independent actual posterior draws given G_T keep actual marginal moment tails; sum the dyadic level Holder inequalities using higher fixed p. Thus for q-only observation r=1,
    sup_{-T<=s<=0} E Var(b_q(s)|G_T) <= C q0 T.
No hidden-rank factor appears. This is only a finite-window bound WITH initial full state/past; the old initial-state mixture is not removed.

## 2. Exact short-window score covariance: fresh posterior part O(T), old mixture pays the bare margin

For q-only observation H=all nonzero modes, take deterministic differentiable monotone theta from 0 at -T to 1 at 0 (integral |theta'|=1). In the exact causal shift of feb07e5/fifteenth phase, l=theta e0, w follows the actual same-complement high tangent, v=l+w. S_l=q0^-1/2 integral (theta'-Db_q v)dW_q is the positive pushforward score and S_obs=-S_l; true marginal derivative is
    g'(q)=E[Db_q v_0|q]+Cov(b_q(0),S_obs|q).
All derivative quantities here are actual along the full stationary path.

Critically the large ramp derivative score does not cause a large posterior variance. Split
    S_l = S_theta - S_b,
    S_theta=q0^-1/2 integral theta' dW_q
           =q0^-1 integral theta' dq - q0^-1 integral theta' b_q(s)ds.
The first term on the right is G_T-measurable, including the scalar q path. Thus short-window actual posterior concentration and conditional Cauchy in time imply
    E Var(S_theta|G_T)
      <= q0^-2 (integral |theta'|)^2 sup_s E Var(b_q(s)|G_T)
      <= C T/q0.
For S_b=q0^-1/2 integral Db_q v dW_q (actual adapted stochastic integral), the finite-time whole-hidden growth bound and source force -P_H psi² theta/6 imply [||w_s||]_p<=C_p T for each fixed p; the actual Db_q norm has all fixed moments by Q,K cutoff. Therefore
    E S_b² <= C T/q0.
It follows I_post(T)=E Var(S_obs|G_T)/V<=C T, since V q0=2, despite the unconditional ramp score cost growing like 1/T. D_post(T)=V E Var(b_q(0)|G_T)<=C T as well. Hence
    |R_post(T)|:=|E Cov(b_q(0),S_obs|G_T)| <= C T.

This estimate does not require the hidden full union to contract over long times, nor the entire low history posterior to be Gaussian; it uses actual conditional force moments and the EXACT cancellation of the measurable observed increment in the score.

For the direct endpoint derivative the same finite-time estimate gives
    E Db_q v_0 = -Lambda+O(T), Lambda=tau+z/6,
uniform R because <Db_q,e0>=-(tau+integral psi²/6) and [||w||]_2=O(T). Total covariance conditioning on q and G_T:
    E g'(q)=E Db_q v_0 + R_post(T)+R_mix(T),
    R_mix(T)=E Cov(E[b_q(0)|G_T], E[S_obs|G_T] | q_0terminal).
The actual scalar stationary marginal identity E g'=-I_m/V=-u holds. Combining,
    R_mix(T)=Lambda-u+O(T), uniformly in large R and 0<T<=1.
If the original model has a regular slow critical candidate (272f, u->0) in tau>=-.234, its actual eventual Lambda>=.095. Therefore
    liminf_{T downarrow 0} liminf_{R along candidate} R_mix(T) >= .095.
In contrast R_post(T) tends uniformly to zero. This result applies with ALL nonzero modes responding; no thin-shell or high-band selection. It rules out fresh high-posterior reweighting as an O(1) compensation mechanism on a sufficiently short physical observation window. The compensation necessarily remains in the mixture of actual initial hidden states and low histories. It is a sharper separation than the earlier >.001 high-only covariance debt. The old-state score can be large; there is explicitly no upper bound on R_mix and no claimed criticality/no-go.

## 3. Actual force regularity from projected cubic Lyapunov bounds

We also bound the uncertainty conditioning on the full actual past q history WITHOUT fixing the hidden initial state. This uses actual drift regularity, not new measurements.

Notation Q=integral psi^4, M3=integral psi^3, G=integral |Dpsi|², G2=integral (Delta psi)^2, Agrad=integral psi² |Dpsi|², G1=integral psi |Dpsi|², Cgrad=integral(-Delta psi)|Dpsi|², P3=||P psi³||². n=N/V and n2=V^-1 sum_k kappa_k² are bounded. Recall original b_q=-tau q-M3/18+aG. Exact Galerkin Ito identities are
    L M3 = -54 G1-3 tau M3-(1/6)<P psi²,P psi³>
            +3a<P psi²,P |Dpsi|²>+6n q,
    L G = -18 G2-2tau G-Agrad/3+2a Cgrad+2n2.
These follow by derivative of the polynomials and projection orthogonality; the cubic projection is NOT dropped against an unprojected test. Actual cutoff plus smooth larger-ball multiplier bounds give G2<=integral psi², ||Dpsi||_4<=C||psi||_4 and hence Agrad<=C Q, |G1|+|Cgrad|<=C Q^(3/4), and |<P psi²,P |Dpsi|²>|<=C Q.

The remaining cubic pair is <=sqrt(Q P3). The earlier actual quartic Lyapunov inequality used in original ROUND2 is LQ<=C(1+Q)-c P3, carré-du-champ Gamma(Q)=16 q0 P3. Apply the stationary generator to (1+Q)^2 (increasing concave cutoffs then Fatou). For sufficiently large R the q0 term is absorbed, giving E[(1+Q)P3]<=C E(1+Q)^2<=C using actual all-order Q moments. Thus the cubic pair has uniformly bounded L2 norm. All other polynomial terms above are bounded in actual L2 as well. Consequently
    E |L b_q|² <= C,   E ||grad b_q||² <= C
uniformly along the fixed original mass window. The second inequality follows directly from grad b_q=-tau e0-P psi²/6+2a Kpsi. No unprojected sixth spatial moment or Gaussian field is assumed.

Ito for b_q and stationarity now imply
    E|b_q(t)-b_q(t-h)|² <= C (h²+q0 h), 0<h<=1.
The observer may estimate current force by the actual recent increment b_est=(q_t-q_{t-h})/h, which is measurable in q's actual past. Its error by Cauchy time averaging and the Brownian increment variance is
    E|b_q(t)-b_est|² <= C(h²+q0 h+q0/h).
Choose h=q0^(1/3). With F_t^q the full actual observed q past, pi_t=E[.|F_t^q],
    E Var(b_q(t)|F_t^q) <= C q0^(2/3).
No hidden initial state conditioning is used. This is weaker than O(q0) but genuinely removes all prior hidden state information. In particular for a conventional slow critical variance S=chi/V with chi>>V^(1/3) (e.g. chi ~ R^(2-eta), eta<1), 
    [b_q-pi_t b_q]_2 / sqrt(S) -> 0.
At the critical amplitude scale the force is therefore predictable from the actual q history, even though it need not be determined by q(t) alone. This is not a bound on D=V E Var(b_q|q(t)); the martingale-memory component pi_t b_q-E[b_q|q(t)] remains essential.

## 4. Exact filter force-variance balance and an improved explicit target

For clarity the Kushner-Stratonovich identity with shared observed Brownian noise includes the cross term; it cannot be replaced by a filter with independent noise. Since the observation q has additive noise sqrt(q0) and shares that component with the signal, for a smooth field observable F,
    d pi_t F = pi_t L F dt
            + q0^(-1/2)[Cov_pi(F,b_q)+q0 pi_t partial_q F] dI_t,
where I_t=(dq-pi_t b_q dt)/sqrt(q0) is the actual q innovation Brownian motion. Derive by applying Ito to the signal and identifying its covariation with observation after subtracting the predictable drift (localize polynomial F, use the actual moment bounds). With F=b_q, let p=Var_pi(b_q) and Lambda_hat=pi(tau+integral psi²/6). Then
    d pi b_q = pi L b_q dt + q0^(-1/2)(p-q0 Lambda_hat)dI.
Stationarity of pi b_q squared and of b_q squared yields the exact balance
    q0^-1 E(p-q0 Lambda_hat)^2
       = 2 E Cov_pi(b_q,Lb_q)+q0 E||grad b_q||².
The uniform L2 Lb_q bound above and E Lambda_hat²<=C imply
    (E p)^2 <= E p² <= C q0 sqrt(E p)+C q0²,
and hence E p²<=C q0^(4/3), agreeing with the increment estimator rate. This also controls the actual force innovation coefficient in L2 by O(q0^(1/6)). More importantly it identifies a concrete possible improvement: if one proves the ACTUAL conditional covariance E Cov_pi(b_q,Lb_q)<=C E p + C q0 (or a negative dissipation sign), the same quadratic immediately yields E p=O(q0), not merely q0^(2/3). A mere uniform L2 bound on Lb_q is insufficient. No sign of this covariance has been assumed.

## 5. What is still missing

These bounds prove short-window fresh-posterior contribution to the critical q feedback tends to zero and force prediction from observed q history at the usual critical fluctuation scale. The required order-one feedback must reside in the genuinely endogenous old-state/slow-history mixture. The actual upper on that mixture, or a rigorous critical no-go, remains missing. No critical point/exponents, detection bound or strong Jp dominance inferred. Gate D OPEN, conditional finite-box IA<IB previously verified remains a separate result.
