# Actual finite-drive microscopic probability current on an original camera Fourier leg
2026-12-29. Original fixed physical drive, original continuous stationary M1; no new samples. Extends the zero-mode nonvanishing proof to a real Fourier coordinate present in the original camera. **This is a full-state microscopic current component, not its conditional projection through the camera or a movie KL bound.**

## 1. Exact finite-volume theorem, including original R3 visible a and b
Let e=√2 cos(k·r+θ) be a real orthonormal Fourier basis function with k≠0, and κ=|k|/R. Assume 2k remains in the original Fourier cutoff. θ can also realize a sine leg. Write ψ=x e+η with η orthogonal to e; η now includes the zero mode and all other real directions, in contrast to the earlier q-centered decomposition. Let Π_H be the orthogonal projection onto those original modes. D_sp is the scaled spatial derivative. The conservative potential is
 U=U₀(η)+xL₁(η)+x²L₂(η)+x³L₃(η)+x⁴L₄,
 L₁=∫ eη³/18, L₂=(9κ²+τ)/2+∫e²η²/12, L₃=∫e³η/18, L₄=∫e⁴/72.
The actual active drift is a Π|D_sp ψ|². Define
 J₀=∫ e|D_sp η|², J₁=2∫ e D_sp e·D_sp η,
 B_H0=Π_H|D_spη|², B_H1=2Π_H(D_sp e·D_spη), B_H2=Π_H |D_sp e|².
The active e-coordinate is J₀+xJ₁ (no x² term because ∫e|D_sp e|²=0 for this single real harmonic). Hidden active is B_H0+xB_H1+x²B_H2.

Let the actual positive smooth finite-R stationary law be ρ, drift b=−∇U+aB, probability velocity v=b−V⁻¹∇logρ. If v_x vanished identically, integration at fixed η would give
 logρ=−VU+aV(xJ₀+x²J₁/2)+ℓ(η).
Then the hidden probability velocity is w₀+a x U₁+a x² U₂ with
 U₁=B_H1−∇η J₀=Π_H(4 D_sp e·D_spη+2e D_sp²η),
 U₂=B_H2−∇η J₁/2=Π_H(2|D_sp e|²+e D_sp²e).
The stationary hidden divergence condition is P₀=divη v_H+v_H·∇ηlogρ=0, a polynomial in x of degree ≤5. At η=0, ∇ηL₁=∇ηL₂=∇ηJ₀=U₁=0, so its degree-four coefficient is uniquely
 a² V U₂·∇ηJ₁/2.
Set c₂=cos(2k·r+2θ). Directly U₂=κ²(1−3c₂), ∇ηJ₁=4κ² c₂ because 2k is retained. Hence the coefficient equals **−3 a² V κ⁴≠0** for fixed nonzero a. Contradiction.
Thus E v_x²>0 at every such finite R, under the original nonlinear stationary model and without weak-drive expansion. In the frozen R3 camera geometries both a=(1,0,0) and b=(−1,−1,0) meet the second-harmonic requirement (lengths 2 and √8≤3). For the long leg c, second harmonic enters as R grows. The theorem applies to each real phase separately. If the velocity square is not known finite, the nonvanishing still follows from smoothness. The scalar marginal still has zero mean flux E[v_x|x]=0; this microscopic result cannot establish noisy camera time-arrow detection.

## 2. Exact leading polynomial coefficient and its actual average
For a slice x=t define the nonstationary reference density
 ρ₀(x,η)=ρ(t,η) E_t(x,η),  E_t=exp(V∫_t^x b_x(y,η)dy).
It has zero velocity in the x direction and the same hidden polynomial as above (different w₀ depending on the slice). Write L^†ρ₀=−ρ₀ P₀. The degree-five coefficient vanishes identically: U₂ has harmonics 0,2k, whereas ∇η L₃=Π_H e³/18 contains at most the orthogonal third harmonic (the selected e component is removed); they are orthogonal. Thus P₀ has degree≤4, with slice-independent degree-four coefficient
 C₄(η)=−aV[U₂·∇ηL₂+U₁·∇ηL₃]+a²V U₂·∇ηJ₁/2
 =−aV[U₂·Π_H(e²η)/6+U₁·Π_H e³/18]−3a²V κ⁴ .
It is affine in η. Original translation symmetry gives Eη=m (spatial constant). Thus E U₁=0 and E[U₂·e²η]=m∫κ²(1−3c₂)(1+c₂)=−mκ²/2. Therefore
 **E C₄/(Vκ²)=a m/12−3a²κ²**.
No weighted conditional symmetry is used; the expectation is over the full actual field. On the positive-drive mass window τ∈[−.103,1], recent actual mean theorem gives m≥m₀>0 for all large R along each such family. At a fixed nonzero camera integer wavevector k and sufficiently large R, this coefficient has positive lower c>0. (At η=0 its sign is negative; the actual full-state mean changes it.) For negative drive, reflection gives the equivalent positive product a m.

Uniformly at fixed k, |C₄|/(Vκ²)≤C(1+||η||₂). For the U₁ term, integrate by parts against f=Π_H e³/18 to get ⟨U₁,f⟩=⟨η,2e D_sp²f−2f D_sp²e⟩; f has only the third harmonic if it is retained, so its rate is ≤9κ² and the bound follows. This avoids estimates of extensive hidden derivatives.

## 3. Polynomial lower in the actual positive-mean window, at every fixed camera wavevector
Use the exact signed slice averaging argument of 1d6be3316027758655f2998b5e6dd4e0396fc516 but with w=φ''''((x−t)/ℓ) (nonnegative smooth bump φ compact in (0,1); w has signed values). It annihilates degrees≤3, and ∫x⁴ w(x)dx=24ℓ⁵∫φ. Hold ζ_t(η) fixed at each slice, use f_t=w ζ_t/E_t. As L^†ρ₀=−ρ₀ P₀ and ∂x(ρ/ρ₀)=−V v_x ρ/ρ₀, Fubini yields with the same signed averaged kernel K
 **E[v_x K]=−(24ℓ⁵/V)(∫φ) E[χ₀(x) ζ_x(η) C₄(η)]**.
The comparison is an exact compact mathematical test; no detector can read it by assumption.

As in the zero-mode argument, stationarity gives E v_x²=E b_x²+I_x/V²+2E[∂x b_x]/V. Here E∂x b_x=−(9κ²+Λ)+a E J₁=−(9κ²+Λ); J₁ is supported on 2k and has zero expectation by translation. Its uniformly bounded value gives the dichotomy E v_x²≥1/V or VE b_x²≤C_b.
In the low-force branch choose ℓ=V⁻¹/², smooth compact χ₀(x), ζ_t=χ₁(∫η⁴/K₀)χ₂(V b_x(t,η)²/L₀²), each 1 in a fixed central window. Uniform moment bounds imply tail control of x and η; Markov with C_b controls the extra force cutoff. Since the affine C₄/(Vκ²) has uniformly bounded second moment, Cauchy bounds the contribution lost by these cutoffs. Choose their fixed bounds large enough to preserve at least half the positive mean in §2, i.e. E[χ₀ζ_x C₄]≥c Vκ². They are mathematical tests depending on actual coordinates, not filtered physical experiments.
On the cutoff support x,t bounded, ∫η⁴ bounded and |b_x(t)|≤C/√V. The true b_x derivative ∂x b_x=−(τ+9κ²+∫e²ψ²/6)+aJ₁ is O(1) on this cylinder, so comparison E_t ratios O(1) across ℓ. Deterministic derivative prices:
- ||∇η b_x||=O(1) from fixed e,D_sp e bounded and L4 cutoff; write the active derivative by integration by parts. |Δη b_x|=O(V) from original basis trace (the sum of hidden squares=N−e²≤N). ||b_H||=O(√V) by the finite Fourier and L4 bounds as before.
- Consequently ∇ηζ_t=O(√V), Δηζ_t=O(V^{3/2}), ∇ηlog E_t=O(√V), Δηlog E_t=O(V^{3/2}); ∂x log E_t=O(√V), ∂x² log E_t=O(V).
- w and scaled derivatives cost O(1), O(√V), O(V). Thus |Lf_t|≤CV, k_t≤CVℓ=C√V, and integration over t of length ℓ gives |K|≤C, exactly as in the zero-mode proof. Density derivatives are absent.
It follows E|v_x|≥c κ² V^-5/2 and hence E v_x²≥c κ⁴ V^-5. Combining the high-force branch,
 **E v_x²≥c_k R^-19** (fixed k≠0, κ=|k|/R, V=R³), uniformly at sufficiently large R in the cited positive-mean mass window under the actual moment/Fisher envelopes. The exponent is very conservative and is a microscopic velocity-square lower bound only. It covers the original real camera modes as components of the full stationary velocity, not their projected posteriors.

## Acceptance limit
A camera observes only a subset of modes with noisy finite-time readout. The current can disappear upon conditional averaging, and even nonzero instantaneous projected response can cancel at the original h=.004. Hence this is not a replacement for Agent3's weak-drive finite-frame theorem or for the finite nonzero drive remainder. It narrows the physical debt: no proof may assume the full-state velocity of visible modes identically zero; the actual conditional projection and transport still need to be controlled. Gate D OPEN.
