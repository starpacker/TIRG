# Actual full-movie Markov bridge: moving metric Schur, exact hidden self-return ordering obstacle

Original M1 fixed drive, original actual Y^B or common Y detector, fixed arm labels σ,ε and fixed y. Conditional state μ_t(dx) ∝ρ_σ F_-(t,x)F_+(t,x)dx on each open interframe interval, true past/future messages, no clamped dynamics or new sample. Based on independent agent marked bridge audit. This is actual time-dependent conditional law, NOT stationary L²ρ. Engineering D=1.

## 1. True conditional current and compatible derivative

Forward and reverse conditional drift (reverse viewed in decreasing playback time):
 b_+(t)=b^{σ,ε}+2∇log F_+,
 b_-(t)=b^{σ,−ε}+2∇log F_-.
Hence
 J_t=(b_+−b_-)/2=ε v_σ+∇log F_+−∇log F_-,
 (b_++b_-)/2=∇log μ_t.
Continuity **∂_t μ_t=−div(μ_t J_t)**; instantaneous symmetric generator S_t=Δ+∇log μ_t·∇ ≤0, and T_t=J_t·∇. True forward/reverse generators S_t±T_t.

Since μ_t moving, T_t+T_t^{†,μ_t}=∂_t log μ_t, NOT skew. Define covariant material derivative 𝒟=∂_t+T_t. Then
 **d/dt〈f,g〉_{μ_t}=〈𝒟 f,g〉+〈f,𝒟 g〉**
using continuity. This exactly restores metric compatibility, not a missing sign from stationary adjoint formula. Previous centered marked bridge mean derivative is E[J_t·∇z]. Conditional density continuous across original exposures (all reads already conditioned), use intervalwise formula and correct endpoint limits.

## 2. Moving visible projection and actual low/hidden couplings

Let P_t=E_{μ_t}[·|S_b,S_c] (or same instantaneous visible coordinates), Q_t=I−P_t. For fixed f,
 (∂_t P_t)f=Cov_{μ_t}(f,∂_t log μ_t |S).
Set C_t=[𝒟,P_t]. By differentiating orthogonality and P²=P under metric-compatible derivative, C selfadjoint, P C P=Q C Q=0. For fixed visible f, P_t f=f at all times, so
 **Q_t C_t P_t f=Q_t T_t P_t f.**
The actual coupling is stationary current plus difference of true message gradients, not just bare active triad. This is the exact moving-projection feedback.

Define skew off-diagonal K_t=[P_t,C_t]. Algebra [[P,C],P]=−C gives ∇_t=𝒟+K_t metric-compatible and [∇_t,P_t]=0, i.e. parallel frame preserving visible/hidden split. On smooth finite-dimensional moving Galerkin form this is ordinary compatible orthogonal connection, exact; for full Hilbert use as differential/form identity, no assertion global propagator exists without domain checks.

Conditional backward prediction equation for forward terminal f is (∂+L_+)f=0, equivalently
 **∇_t f+(S_t−K_t)f=0.**
Reverse from past evolves (∂−L_-)f=0, equivalently ∇_t f−(S_t+K_t)f=0. In compatible frame these instantaneous generators adjoint to each other. Offdiagonal forward/reverse columns on visible f:
 Q(S−K)P f=Q S P f+Q T P f,
 Q(S+K)P f=Q S P f−Q T P f.
Thus bare sum-leg directional drift, if isolated in QTP, still appears opposite signs, but score/message/low residual columns are true moving quantities and not rank-one. This is more precise than incorrectly using stationary QLQ† under conditional μ.

## 3. Exact obstruction inside hidden return: ordered symmetric operators, not a static gap

In compatible frame K has no QQ block, so projected hidden instantaneous operator is Q S_t Q, selfadjoint nonpositive at each instant. The hidden *propagator* is still non-selfadjoint in general because S_t varies in transported frame. Bare sum-leg return between two cuts with input B_r,B_s therefore has two distinct possible antisymmetry sources:
 (i) time ordering of symmetric hidden generators (noncommutativity),
 (ii) cut-dependent input directions B_r≠B_s (actual message and low feedback).
Linear same scalar rank-one diagonal still cancels if both test columns exactly proportional at both cuts. Nonlinear reached factors need not.

For bounded finite Galerkin symmetric dissipative A_t=Q S_t Q in fixed compatible frame, exact chronological product U(t,s) vs its adjoint reverse-ordered. Adjacent swaps and identity for commutator of contraction exponentials give
 **||U(t,s)−U(t,s)†|| ≤ ∫_s^t ∫_s^u ||[A_u,A_v]|| dv du**
when continuous bounded A_t, as Riemann product limit. For discrete factors e^{δA_j}, sum ≤Σ_{j>k}δ_j δ_k||[A_j,A_k]||. Proof each adjacent swap uses double Duhamel for [e^{δX},e^{δY}]; contraction of surrounding factors. Thus commuting symmetric hidden generators would erase this source, but actual posterior measure/message gradients and material transport change A_t. No uniform commutator estimate is proved. For full unbounded generators only domain-qualified forms/approximants, do not claim bound without uniform operator control.

This identifies the actual bridge counterpart of stationary extra-current insertion and exposes precise low feedback debt instead of giving a spurious stationary Q spectral gap. Need critical relative estimate for this signed ordering/cut mismatch and mixed physical residual, along with actual hidden mark covariance. No new integration, no Gate D pass.

## 4. Actual deformation of the conditional Dirichlet form

For smooth real f,g on an open frame interval, define E_t(f,g)=E_{μ_t}∇f·∇g. The material derivative and continuity give exactly
 d_t E_t(f,g)−E_t(𝒟 f,g)−E_t(f,𝒟 g)
 =−E_{μ_t}[∇fᵀ(DJ_t+DJ_tᵀ)∇g].
Indeed 𝒟∇f=∇𝒟f−(DJ_t)^T∇f. Equivalently the commutator in compatible metric
 **〈f,[𝒟,S_t]g〉=E_{μ_t}∇fᵀ(DJ_t+DJ_tᵀ)∇g.**
With ∇_t=𝒟+K_t, hidden Q derivative in compatible frame is Q([𝒟,S_t]+[K_t,S_t])Q. Thus time variation of symmetric hidden generator is entirely actual current/message strain plus moving-projection commutator. In M1 antisymmetric derivative of physical drift has explicit b±c curl, but here **symmetric strain** includes full stationary log score and Hess(log F_+−log F_-), not directly killed by the curl structure. No uniform bound supplied. This is an explicit form target for time-ordering rather than arbitrary operator norm.

## 5. Cross-cut rank-one cancellation survives moving metric for raw linear endpoint powers

Even without equal conditional densities at cuts r,s, if bare sum-leg columns B_t f=a_f H_t,B_t g=a_g H_t with coefficients fixed scalars (linear powers a_b=8,a_c=5), pure return from r to s is a_f a_g times same scalar kernel 〈H_r,U_Q(r,s)H_s〉 in compatible metrics. Interchange f,g cancels exactly for *any* conditional propagator, time ordering or changing H_t; no need Q selfadjoint. More generally if coefficients vary deterministically with cut, residual exterior coefficient a_f(r)a_g(s)−a_g(r)a_f(s) times that scalar kernel. Actual movie likelihood or reached nonlinear test creates state-dependent directional derivatives (not fixed scalars), so this does not cancel the entire K_t. It does show no extra failure merely from moving metric for raw bare linear columns: non-proportional reached feedback, not bare time-dependent hidden propagation alone, is the needed bound. All conditions explicit.
