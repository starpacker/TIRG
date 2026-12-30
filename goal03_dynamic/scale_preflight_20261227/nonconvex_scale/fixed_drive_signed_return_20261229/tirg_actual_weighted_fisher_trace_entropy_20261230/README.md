# Exact actual Fisher trace budget on regular critical slices, via entropy transport

2026-12-30. Original fixed physical drive, zero field and true stationary nonreversible M1, no changes to protocol, no physical integrations/confirmation/collaboration. **New first-gate analytic improvement:** the prior directional score floors treated every physical Fourier coordinate's Fisher upper as an independent budget. The exact total Fisher budget can be transferred to the actual weighted slow critical slices, not just the unconditional stationary law. This supplies an additional genuine shared constraint on the hidden feedback certificate. It does not yet give the missing actual upper on low-history feedback or prove criticality/no-go.

## 1. Unconditional exact score trace

Use V=R³, q0=2/V, original b=-9K psi-tau psi-P psi³/18+a P|Dpsi|² in real orthonormal retained Fourier coordinates, N=rank P, n=N/V, n2=Tr K/V, Z_field=<psi²>. Stationary smooth positive density rho, s=grad log rho, j=b-s/V. The divergence of the active gradient forcing is exactly zero: sum_i <e_i,2a Dpsi dot D e_i>=a <Dpsi,D(sum_i e_i²)>=0, since the sum of paired basis squares is N at every spatial point. Therefore
  div b=-9 Tr K-N tau-N Z_field/6.
The actual stationary absolute entropy balance gives
  E||s||²/V²=9 n2+n (tau+E Z_field/6).
This uses the full nonreversible invariant density; no detailed balance and no Gaussian field approximation.

The difficulty is that the critical feedback certificate 272f6906 uses a bounded weight concentrating a *true actual regular slow q slice*. That reweighted density is not stationary in general, so one cannot simply apply the unconditional trace identity to it. The following proves the required transfer.

## 2. Dimension-normalized log-density bounds (rather than V log V)

For actual retained Fourier coordinates the archived finite-time directional path-score control (e349f1b, 015f62c, 272f6906) gives, for every fixed p, ||s_i/sqrt V||_(L^p(rho))<=C_p uniformly over normalized real Fourier directions and original bounded mass window. It follows by the tower property from the fixed-time adapted scalar shift Girsanov controls: the actual directional Db moments are uniform by global all-order Q/gradient moment bounds, so BDG controls every fixed score moment. Hence the full score in rescaled coordinates y=sqrt V psi has ||s_y||_(L^p; spatial L2)<=C_p sqrt V. The actual global moment bounds similarly give ||y||_(L^p; spatial L2)<=C_p sqrt V. No independent modes.

Write rho_y for density in y units, gamma_N standard Gaussian on R^N, f=rho_y/gamma_N, Lr=log f. The relative score under rho_y is grad Lr=s_y+y, with all fixed p norms O(sqrt V). The following elementary quantitative Gaussian logarithmic-Sobolev consequence controls the *log density itself*:
 for p>=1, **E_(f gamma) |log f|^p <= C_p(1+E_(f gamma)||grad log f||^(2p)).**
Constants are dimension free. To verify it, take U_m=min((log f)_+,m), g=f(1+U_m)^(p-1). Gaussian LSI for nonnormalized g reads
 Ent_gamma(g)<=.5 integral ||grad g||²/g dgamma
             <=(p²/2) E_f[(1+U_m)^(p-1)||grad Lr||²].
Let A=E_f(1+U_m)^p>=1. E_gamma g<=A^((p-1)/p). The g log g integral is at least A-A^((p-1)/p)-1/e: on log f>=0 use log f>=U_m and the extra log(1+U_m) nonnegative; on log f<0 use f |log f|<=1/e pointwise. Consequently Ent_gamma(g)>=A-A^((p-1)/p)[1+((p-1)/p) log A]-1/e>=A/2-C_p. Holder bounds RHS by C_p A^((p-1)/p) (E_f||grad Lr||^(2p))^(1/p). Young and monotone m->infinity prove positive log-moment bound. Negative log tail P_f(log f<-s)<=e^-s gives all fixed negative moments. Use Lipschitz smooth rounding of U_m, probability-density cutoffs for LSI if needed; the bound passes by monotone convergence. No log-concavity of actual f required.

Since N~nV, log gamma_N(y) has probability Lp norm O(V). The actual density in original psi coordinates satisfies
 **|| log rho(psi) -(N/2) log V ||_(L^p(rho)) <= C_p V.**
It is essential to subtract the deterministic coordinate-Jacobian constant. This gives the missing uniform integrability of absolute entropy per volume; a raw Lebesgue-density bound O(V log V) would not suffice for arbitrarily slow TV convergence of a critical slice. Only the original actual moment and score inputs were used.

## 3. Weighted trace transfer from true slow label, with no mixing or conditional Gibbs substitution

Take a proposed actual regular slow q candidate S=Var(q)->0, chi=V S->infinity and Zcrit=(q-Eq)/sqrt S. Assume true microscopic normalized slowness ||Zcrit(t)-Zcrit(0)||_2->0 for each fixed physical t. Let a(Zcrit) be fixed bounded nonnegative Lipschitz gate of positive mass p_a>=p0, and r_0=a(Zcrit)/p_a. E_a denotes expectation in actual initial tilted density rho r_0. This is the same slow-slice setup as 272f, not an artificial clamped law.

Propagate the tilted initial density under the actual complete dynamical semigroup; write rho_t=r_t rho. Conditional stationarity gives r_t(X_t)=E[r_0(X0)|X_t]. Thus r_t and r_0 are bounded uniformly by ||a||_infty/p0, and
 ||r_t-r_0||_(L1(rho))<=E|r_0(X0)-r_0(X_t)|->0,
also L² convergence by boundedness, for every fixed t. There is no assumed interventional dynamics of q. The relative entropy budget of this actual tilt is O(1) uniformly:
 D(r_0 rho||rho)<=log(||a||_infty/p0),
 (1/V) integral_0^T E_(rho_t)||grad log r_t||² dt <=D(r_0 rho||rho).
This follows from the exact relative entropy dissipation identity for an invariant reference under the same nonreversible diffusion; the stationary divergence-free current term cancels. For gates with zeros, start from (r_0+epsilon)/(1+epsilon), use contraction and monotone entropy/weak approximation and take epsilon down; alternatively work at t>0 where elliptic densities positive. No new physical trajectory is generated.

Let Ent(p)=integral p log p denote absolute entropy (negative differential entropy). Section 2 bounds
 [Ent(r_T rho)-Ent(r_0 rho)]/V
  =E_rho[(r_T-r_0)(log rho-(N/2)log V)/V]
   +[E r_T log r_T-E r_0 log r_0]/V ->0
for each fixed T by L² convergence and dimension-normalized log moment, since the last term bounded. It is this step that would be unjustified without section 2.

Now integrate the true absolute entropy balance over [0,T] and divide by V:
 [Ent(r_T rho)-Ent(r_0 rho)]/V
 = - integral_0^T [ E_(rho_t) div b /V + E_(rho_t)||s+grad log r_t||²/V² ] dt.
Relative entropy budget gives integrated second-score term <=O(1/V) after division by V²; its cross with s also vanishes by Cauchy and actual E||s||²/V²=O(1). Bounded r_t and prior L4 score norm show ||s||²/V² has uniform probability L² moment. Therefore L² convergence of r_t to r_0, dominated convergence in the fixed time integral, and the same moment bound for div b/V justify replacing r_t by r_0. The resulting integrand is constant in t. At fixed T>0 conclude the exact asymptotic trace transfer:
 **E_a ||s||² / V² = 9 n2 + n (tau+E_a Z_field/6) + o(1).**
It holds on every positive-mass bounded Lipschitz normalized q slice of a true slow candidate. The score is the original full stationary score, not the derivative of the reweighted density. No reversibility, no critical finite-dimensional conditional stationary law, no external conjugate field, and no assumption of independent histories. This proves the weighted trace identity that the earlier local path score budgets did not provide.

All entropy identities are finite-dimensional with smooth positive densities and stationary polynomial moment/score integrability; spatial and density truncations give the usual integration by parts, with the relative-dissipation bound controlling the additional tilted score.

## 4. New shared Fisher allocation constraint usable in existing explicit certificates

For each original real Fourier direction let i_k=E_a s_k²/V, and c_k be its existing actual directional upper from 272f (including the exact weighted stationary moment inputs). For nonzero modes score IBP is unchanged by the q gate, so J=(1/V) sum_{k!=0} 1/i_k and g=(1/V) sum_{k!=0} kappa_k²/i_k are the same score-projection powers used in the actual joint mean/radial certificates. The new result says their Fisher allocations must simultaneously satisfy
  0<i_k<=c_k,  (1/V) sum_{k!=0} i_k <= 9 n2+n Lambda_a+o(1),
Lambda_a=tau+E_a Z_field/6. Dropping the positive zero-coordinate budget is safe. Hence the earlier independent saturation of all mode upper bounds is in general infeasible.

For w_k>=0 consider any lambda>=0. Convex one-variable minimization gives exact deterministic lower
 (1/V)sum w_k/i_k >= (1/V)sum F(w_k,c_k,lambda)-lambda(9 n2+n Lambda_a+o(1)),
 F(w,c,lambda)=min_{0<x<=c}(w/x+lambda x)
              =w/c+lambda c if lambda c²<=w, otherwise 2 sqrt(w lambda).
At lambda=0 the original independent score floor is recovered. Choose nonnegative rational trial lambda and maximize the lower. J uses w=1, g uses w=kappa²; joint weights w=alpha+beta kappa² are possible and may improve the same-residual mean/radial certificate. The optimal allocation for positive weights is min(c,sqrt(w/lambda)), not assigning every i_k its individual cap. Use the same geometric Riemann cell lower weights (F increases in w and decreases with the upper cap c), outward cap and inward square-root rounding, and upper total budget 9*2.514+4.189*Lambda_upper. This works both unweighted and under every actual regular slow slice by section 3.

A small exact illustration at the previously limiting approximate rectangle Lambda_a<=.0975, Y<=9.853, G<=.526: the rational cell and dual checks in trace_example.js (1024 cells) give for J lambda=.014:
 naive J>=1.107841848686, trace constrained J>=1.109195203891;
for g lambda=.013:
 naive g>=.447211630782, trace constrained g>=.448538232278.
These are lower bounds for that specified moment rectangle only, not re-certified Lambda or D_force thresholds. The improvements here are modest; a global interval exclusion must be independently rerun before changing any actual claimed floors.

## 5. Exact macroscopic weighted EPR balance

One consistency check and additional physical implication: weighted score IBP gives E_a b dot s/V = -E_a div b/V + o(1), since derivative of the q gate is O(1/sqrt S), actual b_q moment bounded and V sqrt S ->infinity. Thus section 3 also gives E_a j dot s/V=o(1). The true current energy per volume in that slow slice obeys
 **E_a||j||²=E_a||b||²−(9n2+n Lambda_a)+o(1).**
The error is macroscopic o(1), not controlled at a critical singular scaling power. It is not a background subtraction or an inference of positive singular EPR.

## Scope

This closes the previously missing exact common total-score budget for actual regular slow critical slices. The improved joint constraints may sharpen the conditional-force lower and signed direct response, but no actual uniform upper on D_force or low-history/semigroup action is obtained here. No actual critical exponents or Gate D PASS. Next: rerun the interval certificates with the trace allocation (including joint objectives) and, more importantly, use true conditional/low response bounds to confront the necessary force floor. No extra integration, collaborators or confirmation.
