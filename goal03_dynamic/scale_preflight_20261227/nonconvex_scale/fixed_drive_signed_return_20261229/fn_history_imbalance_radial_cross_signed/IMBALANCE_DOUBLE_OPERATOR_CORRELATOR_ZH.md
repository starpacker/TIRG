# Actual double-operator audit and stronger exact W-eliminated signed correlator

Companion to REPORT_ZH.md and root tirg_actual_imbalance_double_operator. Same original M1 fixed drive, true sharp cutoff, h=.004; no new simulation.

## 1. Audit root physical bare kinetic cancellation

Given exact block B=L+63+M_μ (μ common actual multiplicative mass),
 BD=27W+108σg ZΣ+R_D,
 BW=27D+252σg ZΣ+216σg ZΔ+R_W,
 BZΣ=−(63+μ/2) ZΣ−54 ZΔ+RΣ.
Then B² D−729D=−54σg μ ZΣ+108σg RΣ+27 R_W+B R_D, since 27·252=108·63, 27·216=108·54. Correct even random μ; same operator composed twice, no commuting μ with L. Factor (B−27)(B+27) exact. Constant bare μ=0 transfer row e_D^T(sI−A_x)^−1 C =108σg [(s+126),54]/[(s+63)²−729]; inverse z-column =[-54,s+126]^T /[(s+126)²−2916]. Dot exactly zero, for prescribed Δ source all times. A constant μ shifts entries to s+126+μ and s+126+3μ/2, giving numerator 2916σg μ. Direct forcing in Δ has −108σg S_bS_c; opposite naked transfer coefficients magnitude 629856g². All root algebra correct. This is bare explicit block cancellation only; R_W and B R_D include actual feedback and no sign/gap implied.

## 2. Eliminate W in the actual measured signed correlator at full finite h

Even stronger for two-point scalar F, no need propagate W as separate endpoint at all. Define full active imbalance force F_D=F·∇D (physical +g magnitude, so actual arm σ has σF_D), with direct displayed triangle part 108g ZΣ and all other active triangles retained. Let R_D^0 be actual even passive residual in imbalance, defined exactly by

 Lσ D=−(63+μ) D+27 W+σ F_D+R_D^0.

This R_D^0 has no direct passive mixed A_± cross charge, by prior exact imbalance result; contains all other true passive terms and diffusion. μ chosen any identical inversion-even mass as previous root. Then W=(Lσ D+(63+μ)D−σ F_D−R_D^0)/27. Define C^σ_{D,H}(h)=〈D,Pσ_h H〉−〈H,Pσ_h D〉 under actual ρσ. Substitution at both endpoints (algebra before propagation) gives

 F_bc(h)=(1/54)[C^σ_{D,LσD}+C^σ_{D,μD}−σ C^σ_{D,F_D}−C^σ_{D,R_D^0}].
 C^σ_{D,LσD}=〈D,Lσ Pσ D〉−〈Lσ D,Pσ D〉=−2〈Tσ D,Pσ D〉.

Thus complete exact correlator

 **F_bc(h)=−(1/27)〈Tσ D,Pσ_h D〉 +(1/54) C^σ_{D,μD}−(σ/54) C^σ_{D,F_D}−(1/54) C^σ_{D,R_D^0}.** (1)

In particular if using displayed source split, active term −2σg C_{D,ZΣ}−C_{D,R_D}/54. This removes explicit R_W/A_± radial forcing completely from scalar endpoint source representation, while the actual full Pσ retains all true feedback (including A). If μ constant its signed C term identically zero; random μ remains precisely same mass-dependent mismatch physical debt, not bare kinetic cancellation assumed dynamic.

Since actual Tσ=σ F·∇−∇ℓσ·∇ with ℓσ=log(ρσ/μ_passive), COMBINE the active term in TD with C_{D,F_D} before any absolute estimate:

 **54 F_bc(h)=−σ [〈D,Pσ_h F_D〉+〈F_D,Pσ_h D〉]
 +2〈Γ(ℓσ,D),Pσ_h D〉 + C^σ_{D,μD}− C^σ_{D,R_D^0}.** (2)

So explicit active endpoint response is a SYMMETRIC correlation between inversion-even D and odd F_D, retaining jointly paired ZΣ, not independent sum/diff unsigned legs. The remaining passive correlations are antisymmetric between even functions. No W source or independent passive cross-charge A term appears. Hidden A still modifies Pσ on every reached arm, including D's true full evolution. No claim autonomous D closure from operator polynomial.

## 3. Actual parity price of eliminated correlator, exact current+stationary density adjustment

Use same ρ_s,d_par,G notation prior report. D even, F_D odd under global inversion. Average σ in (2); all F_bc same. For active symmetric signed term define
 S_h=(1/2)Σσ σ[〈D,Pσ F_D〉+〈F_D,Pσ D〉]ρσ.
By adjoint in own ρσ, second term =〈D,Pσ† F_D〉. With Δσ,h=Pσ†−P−σ (actual operator),
 **S_h=〈d_par, D(P_++P_−) F_D〉ρ_s +(1/2)Σσ σ〈D,Δσ,h F_D〉ρσ.**

Hence vanishes separately if d_par=0. Actual Δσ pair paid via previous exact Duhamel for arbitrary endpoint H:
 〈U,Δσ,h V〉ρσ=2∫_0^h〈d_par,F·Π_grad[(1+σd_par)Z]−σ divρ_s Z〉du,
 Z=(Pσ,h-u U)∇P−σ,u V.
Use U=D,V=F_D. Likewise averaged score term Q_h=(1/2)Σσ〈Γ(ℓσ,D),Pσ D〉 is exactly
 Q_h=(1/2)Σσ〈d_par,F·Π_grad((1+σd_par) Zσ)−σ divρ_s Zσ〉,
 Zσ=(Pσ_h D)∇D.
Both even antisymmetric residual terms in (2) use prior parity pair identity (4) for D,H (H=μD or R_D^0). Therefore **entire exact W-eliminated signed two-power observable has one actual d_par pairing** with explicit four residual classes: paired symmetric active F_D, score gradient of D, random common mass correlation, actual directional passive R_D^0. No explicit A_± anywhere in these bare sources. Compared with general full movie telescope, here the source reduction uses the special native kinetic/triad structure and exact physical imbalance.

All fixed h; domain smooth polynomial D,F_D,R_D and actual confining stationary moments. Weighted derivatives/propagation may require localized weak identities; no unproved uniform L² density ratios used. To prove critical p_B J_B one must control the actual correlations/propagators on this reduced source class, including hidden A feedback in Pσ, the random μD term and derivative B R_D from double operator if using higher-time constraints. No current actual R-uniform fee established. This result is not an extra measurement, not a passage of Gate D.
