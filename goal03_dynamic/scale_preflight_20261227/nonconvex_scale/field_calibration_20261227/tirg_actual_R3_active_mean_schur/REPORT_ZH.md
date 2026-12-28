# True actual R3 active-score magnetization sign and field compensation via Witten Schur (no integrations)

Original real finite Galerkin R3, r=u=D=1,H=0,N123, true quartic passive μ. Active tangent either V_J=−2P(φKφ) or V_β=V_J+Vλ=−Pβ (β=9|∇φ|²); for original parameterization λ=J=−g simply reverse all first-order signs. This certifies actual nonconservative weak stationary mean response, not a Gaussian approximation or physical assumption of zero-mode comparison principle. No data acquisition. Coordinate physical field compensation H' below is derivative of hypothetical exact M=0 field matching at passive base; not changing frozen actual independent finite-drive parameters.

## 1. Exact actual Witten Schur for physical magnetization and field calibration

Let A=−L, vector A1=−L+Hess U, true Witten identity ∇A⁻¹X0=A1⁻¹e0. Centered stationary active score s_V solves Ls_V=div_μ V; mean response M=〈s_V,X0〉=〈V,∇A⁻¹X0〉=〈V,A1⁻¹ e0〉 at D=1. Define constant Hilbert vector e=(e0 constant direction), ||e||=1, P its rank-one projection in L²(μ;vectors), Q=1−P. This is **not** projection removing all zero-component functions. A1≥1. Write q=Q A1 e=(1/2)P_Rφ²−its mean constant zero component, and A_Q=Q A1 Q. Exact Schur solve
 A1⁻¹e = χ0 (e−A_Q⁻¹ q),  χ0=〈e,A1⁻¹e〉=Var X0 (Dirichlet identity).
With γ=−〈V,e〉 (γ_J=2EZK, γ_β=EZK), let Ṽ=Q V. Thus
 **M/χ0=−γ−〈Ṽ,A_Q⁻¹q〉.**
Physical uniform field tangent H′e0 adds +H′χ0 to M, so exact first-order M=0 field compensation is
 **H′=−M/χ0=γ+〈Ṽ,A_Q⁻¹q〉.**
Independent physical susceptibility χ0 actual, no choice of H' by camera arrow.

## 2. True weighted Fourier BL bound, no arbitrary full field score norm

Let a_i=K_i+1. Actual vector Dirichlet A_Q≥W with diagonal weight W_0=2 and W_i=a_i for i≠0: zero component in Q has mean0, scalar passive Poincare gap≥1 and a0=1; other components have nonnegative scalar energy and ai≥10. Quartic Hessian PSD. Hence
 |〈Ṽ,A_Q⁻¹q〉|≤(〈Ṽ,W⁻¹Ṽ〉〈q,W⁻¹q〉)^½.
Use true full Gibbs strong convex BL (Hess U≥diag a) on each complex Fourier component (unitary complex extension of real basis). For quadratic form F_i=Σ_{p+k=i} c(p,k)X_p X_k with symmetric real coefficient at exact cutoff, derivative and actual BL variance E|X_p|²≤1/a_p give
 **Varμ F_i≤4 Σ_{p+k=i, both retained} c(p,k)²/(a_p a_k).**
All actual means zero for i≠0 by translation. For V_J choose c=−(K_p+K_k), and V_β c=9 p·k. For q_i=(1/2)(Pφ²)_i centered use c=1/2. Then actual weighted component second moments satisfy
 S_V=4 Σ_{p,k,p+k retained} c(p,k)²/(W_{p+k} a_p a_k),
 S_q=Σ_{p,k,p+k retained}1/(W_{p+k} a_p a_k).
This uses exact retained Fourier mask and BL; no guess at actual low score distribution. Rational enumeration script independently reproducible:
 S_J<5557, S_β<649, S_q<1.047, giving cross errors <76.3 (J) and <26.1 (β).
Actual EZK lower from previous independent per-mode inverse Fisher with tightened EZ upper is >113.3820, upper <118.8323. So γ_J>226.7640, γ_β>113.3820. In particular
 **H′_J>150.4640, H′_β>87.2820** (conservative signs for stated negative-force tangents V_J,V_β),
 both strictly positive. Using actual χ0>0.3408173 then **M_J<−51.27, M_β<−29.74**. This is actual strict sign on weak *nonconservative* physical mean response, beyond previous conservative probes. For actual sign convention V→−V all signs reverse. The exact H' predicted is infinitesimal g derivative, NOT the already independently frozen finite-drive H.

## 3. Consequence for actual field-calibrated mixed mass→uniform spin curvature

For uniform mass probe C0=Z/2 and spin X0, no sharp cutoff edge. Under this explicitly defined first-order M=0 physical compensation, earlier exact local mixed curvature gives p'(0)=0,
 **p''(0)=3H′−γ** (γ=(2a−b)EZK).
Thus p''(0)≥2γ−3error; true actual R3 conservative lower:
 J: p''(0)>224.6; β: p''(0)>148.4 (sign reverses for opposite tangent).
This is actual nonconservative mixed response curvature after a physical calibration, not simply diagonal field or cubic gradient. It does NOT yet imply p_h positive at original h=.004: third and higher propagation remainder must be controlled. For measured nonzero charge i there are additional actual −2K_i EZ and sharp score edge terms (J), β independent kinetic bulk but boundary terms remain; no sign claimed. No critical R-uniform bound or camera time-arrow Jp dominance. Exact rational verify.py provided. No new sampling; Gate D unchanged.
