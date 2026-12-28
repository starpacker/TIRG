# True R3 independent physical field/mass normalization at actual finite frame gap

Actual original passive R3 r=u=D=1,H=0,N=123, original h=.004, true quartic Gibbs. User previously approved independent physical conjugate field and mass calibration; we derive mathematical bounds with no new physical integrations. These are true *diagonal physical passive step responses*, NOT the mixed time-arrow coefficient Jp or its normalization by fiat.

## 1. Exact finite-time physical probe response Gram

Let potential tilt −p H_i (physical drift +p ∇H_i), initial distribution kept original passive μ, propagate perturbed generator for time h. At p=0 derivative of observable H_j:
 R_{ij}(h)=∫₀ʰ〈∇H_i·∇P_t H_j〉dt
 =D⁻¹〈H_i,(I−P_h)H_j〉.
This is actual finite-time response with fixed initial law, not static stationary re-equilibration; D=1 here. Symmetric positive on centered nonconstant independent probes.

Let E=〈H_i,A H_j〉, K=〈A H_i,A H_j〉, A=−L; D_h=〈H_i,(I−e^{-hA})H_j〉. Scalar spectral inequality hλ/(1+hλ)≤1−exp(−hλ)≤hλ. Since A^{1/2}H columns form finite probe set, compression Cauchy/variational lower for (I+hA)^-1 gives matrix inequalities
 **h E(E+hK)⁻¹ E ≤ D_h ≤ h E**
(on independent energy span; use pseudoinverse for constants). For one H, **D_h(H)≥h E_H²/(E_H+hK_H)**. This needs only true static generator moments, not lag integration. Full field/mass cross response zero at H=0 by parity (not arbitrary driven system).

## 2. True actual R3 static moment bounds for physical H=X0 and H=−Z/2

Recall exact BL trace upper z_+=Σ_{retained}(K_k+1)^-1=4.1677953822237…, c_+=1+z_+/2≈3.0838976911. Inverse Fisher Gibbs IBP for each real Fourier coordinate X_i:
 E X_i² ≥1/E U_ii=1/(K_i+r+u EZ/2)≥1/(K_i+c_+),
 since translation invariance Eφ(s)^2=EZ, normal basis, and mean0 by field parity. Hence z_−=Σ 1/(K_i+c_+)≥3.2455562410. Full radial identity
 N=E〈X,(K+1)X〉+E Q4/6
 gives upper q4_+=6[N−Σ(K_i+1)/(K_i+c_+)]≤40.580442943. All values conservative via exact rational arithmetic (script).

Field physical H0=X0: E_H=1, K_H=E G0²=1+EZ/2≤c_+. Thus actual one-frame field step self-response
 **0.00395125888 ≤ R_field(h) ≤ 0.004**.
This is a physical derivative of mean X0 to a switched-on independent uniform drift +H e0, not a guessed Gaussian coefficient.

Mass physical H_r=−Z/2, perturbation +p∇H_r=−pX (same sign as increasing r). E_H=EZ∈[z_−,z_+]. Actual passive scalar Bochner:
 K_H=E(L H)^2=N+E X·Hess U X
     =N+E〈X,(K+1)X〉+(u/2) E Q4
     =2N+(u/3) E Q4 ≤259.526814315.
Hence **0.00983609970 ≤ R_mass(h) ≤ 0.01667118153** for response of H_r itself (mean Z response has sign/factor −2). Cross field–mass step exactly zero at passive parity point. No Gaussian moment used, no active/static mixed protocol.

## 3. Scope

These provide actual finite-R diagonal dynamic physical normalization and an exact matrix extension for independent finite probes; they cannot be substituted for the real mixed mass-to-spin/field–Jp response, which involves odd reached score/current and may be much smaller or cancel. In particular camera b,c response to total mass is off-diagonal and requires actual cross spectral couplings; a positive total-mass own response does not lower bound it. Need physical p direction independently fixed, actual cross rows/generator moments and critical scaling. User's original time-arrow Gate D unchanged; no data acquisition.

Exact arithmetic verification script included.

## 4. NEW actual b,c cross-mass one-frame sign via cubic spectral remainder

Here pay a genuine off-diagonal passive response, not only diagonal normalization. Let H=−Z/2 (physical mass increase), f=S_i=(q_cos²+q_sin²)/2 for actual b (K=18) or c (K=45). Set a=K+1. Strong convex BL gives E S_i≤1/a; inverse Fisher gives p_i=E S_i≥1/(K+c_+) as above. Actual
 〈H,A f〉=〈∇H,∇f〉=−2p_i.
Also A f=−2+Q2+Q4i, Q2=a||q||², Q4i=(u/6)∫φ³ e_q, homogeneous degree2/4 respectively. E A f=0 implies E Q2+E Q4i=2. Then exact
 〈H,A² f〉=−E X·∇(A f)=−[2 E Q2+4 E Q4i]=−(8−4a p_i).
Spectral Taylor to second order:
 D_h(H,f)=h〈H,A f〉−h²〈H,A²f〉/2+R_3,
 |R_3|≤h³ ||A^{3/2}H|| ||A^{3/2}f||/6.
This is valid for signed cross via positive spectral theorem and Cauchy, not treating a signed measure as positive.

True moment bounds for third-order norm:
 ∇A H=−2(K+1)X−(2/3)Pφ³. Strong convex BL E||(K+1)X||²≤Σ(K_i+1)=6495. Gibbs IBP with Pφ³ as earlier gives E||Pφ³||²≤18N z_+ (nonnegative kinetic and r terms). Hence ||A^{3/2}H||=||∇ A H||≤2√6495+(2/3)√(18N z_+)<226.
For S_i, ∇A f=P_i G+Hess U q. True Gibbs Fisher E||P_i G||²=2a+EZ≤2a+z_+. Also ||a q||₂≤√(2a), and quartic Bq energy ≤E[S_i Q4] because |e_q|²≤4 S_i. Weighted actual radial IBP for W=S_i degree2:
 E[W X·G]=(N+2) EW, thus E[S_i Q4]≤6(N+2) E S_i≤6(N+2)/a.
Consequently
 ||A^{3/2} f||≤√(2a+z_+)+√(2a)+√(6(N+2)/a),
 <19 for b, <24 for c.

Combining actual exact homogeneous cross term and conservative rational norm upper:
 **D_h(H,S_i) ≤−2h p_min + (h²/2)(8−4a p_min)+(h³/6) L_H L_i.**
The sign is strictly negative for BOTH original measured modes at original h=.004:
 **R_{mass→S_b}(h)<−0.0002980, R_{mass→S_c}(h)<−0.0000750.**
D=1 (same as D_h). Verified rational bounds in script. These are actual true nonGaussian finite-R independent passive physical uniform mass step responses to nonzero measured powers. No borrowed Gaussian moments, no original active data, no fresh simulations. They do NOT bound mixed Jp time-arrow, field→even power at zero parity point is zero, and actual R3 bound cannot imply critical uniform scale law. This provides a real finite-time cross-response normalization for the physical mass arm, not a Gate D pass. Exact signed row still requires mixed current/field derivative rather than product of static slopes.
