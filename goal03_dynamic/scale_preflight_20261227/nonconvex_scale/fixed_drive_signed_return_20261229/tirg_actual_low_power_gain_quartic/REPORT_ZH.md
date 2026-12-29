# Actual high-pair filter: absorb the low power drift and cancel the entire nonconstant low² high² bulk

Original M1, fixed physical sign σ, true stationary continuous active law, original high/low Fourier split. Full continuous low history is an analytical conditioning variable, not a new measured camera or a new protocol. This builds on the actual kinetic gain-square identity and collaborator's strict obstruction to inferring a directional sign from a boundary commutator. Here we instead use the *actual low observed drift* to cancel the problematic mixed quartic bulk exactly.

Notation H=φ_H, L=φ_L, φ=H+L, e=e_i a normalized fixed nonzero real sine/cosine, h=∫ eH², l=∫ eL². P_H,P_L orthogonal Galerkin subspaces, Q_j=1−P_j on ambient Fourier space. v_H=P_H(eH), v_L=P_L(eL), α=2v_L=∇_L l. β is the actual active gradient-product vertex. K*=9R² and R_K=∫e H KH−K*h; β_HH,i=(K*−K_i/2)h+R_K. In the same-sign full actual low-history filter π, α is known and predictable. Nothing is assumed Gaussian, reversible, or spatially homogeneous conditionally.

## 1. Actual gain cancels the troublesome quartic term, not by a sign assumption

Exact physical high generator (fixed nonzero charge diffusion trace zero):
  L_H h=−(2r+2K*)h−2R_K−(u/3)〈v_H,φ³〉+2σg〈v_H,β〉.
Actual low drift satisfies
  α·b_L=−2〈v_L,(K+r)L〉−(u/3)〈v_L,φ³〉+2σg〈v_L,β〉.
The first RHS is known at the low path. The true thermal drift difference has the following **bulk identity**:
  〈v_H−v_L,φ³〉
  = ∫e[H⁴+2LH³−2L³H−L⁴]
    −〈Q_H(eH)−Q_L(eL),φ³〉.
Indeed (H−L)(H+L)^3=H^4+2LH^3−2L^3H−L^4 identically. In particular **all L²H² terms, including every nonzero low transfer charge, cancel exactly** in the bulk. The pure L⁴ term is low-known and contributes zero conditional covariance. The projector defect is an actual fixed-shift boundary (and must still be paid); cannot infer its size solely from boundary rank. This avoids the full nonconstant low² fixed-charge covariance sign obstruction: it is not replaced by a commuting/positive approximation. Other H⁴, LH³, L³H and θ-related terms remain.

## 2. Combine with the actual kinetic gain, retaining positive coercivity on a certified typical region

For θ∈(0,1), κθ=2r+2(1−θ)K*+θK_i. Keep β_rest,i=β_i−β_HH,i and C_i=P_iφ³. From previous kinetic substitution,
  L_Hh=−κθ h+ζ·b_L+R'+known low,
  ζ=α−(2θ/(σg)) e_i^coord,
  R'=−2(1−θ)R_K−(u/3)〈v_H−v_L,φ³〉
       +2σg〈v_H−v_L,β〉−θu C_i/(3σg)+2θ β_rest,i.
The known low includes +2〈v_L,(K+r)L〉 and −2θ(K_i+r)X_i/(σg). All are exactly harmless for the conditional covariance with h. Here e_i^coord is the unit coordinate vector. π conditional gain C=Covπ(h,b_L), not an independently added measurement. Stationary true conditional Riccati yields
  **E[κθ Varπ h]+¼ E||C−2ζ||²
     = EΓ_H(h)+E||ζ||²+E Covπ(h,R').**
In particular α is legal even though random, since it is low-history measurable in the instantaneous covariance. No Itô derivative of α is needed (we are not evolving h−l). Gain price E||ζ||² ≤ 2 E||α||²+8θ²/g² = O(R) since ||e||∞²≤2 and actual E Z_L=O(R). This recovers physical fixed-charge cost, rather than summing all low innovation energies.

Remove exact scalar terms from R': C_i includes 3X0 h; v_L includes X0 e, whose β_HH,i contribution gives −2σg X0[(K*−K_i/2)h+R_K]. Then R'=−[θu X0/(σg)+2σg X0(K*−K_i/2)]h+R'', with −2σg X0 R_K retained in R''. Exact coercivity
  κ_new=κθ+θu X0/(σg)+2σg X0(K*−K_i/2).
Use actual r≥−R², u=R/3, g²=.0012/R and θ=1/16. κθ≥119R²/8. Since |X0|≤√Z_L and 0≤K*−K_i/2≤9R², on Z_L≤50R,
  κ_new/R² ≥119/8−√50 [(1/48)/√.0012+18√.0012] >6.
This does not assume magnetization sign or conditional Gaussianity. On Z_L>50R, π knows this event, Varπ h≤π h²≤2π Z² and |κ_new|+6R²≤C(R²+R^(3/2)√Z_L). Actual radial concentration P(Z/R≥z)≤65 exp[−.01 R³(z−40)] for z≥40 yields
  E[κ_new Varπ h]≥6R² E Varπ h−O(R⁴e^(−.1R³)),
up to R-uniform constants by integrating powers of the same actual radial tail. Thus the exact gain equation implies
  **6R² E Varπ h+¼E||C−2ζ||² ≤ O(R)+E Covπ(h,R'').**
Here EΓ_H(h)=O(R) as before. The low-square bulk has been removed without inventing a new conditional law or incurring a volume-scale gain fee. This is a fixed-charge estimate for any original finite real charge with K_i≤K*.

## 3. Precise remaining physical remainder

R'' preserves the following unpaid directions:
- kinetic (−2(1−θ)−2σg X0) R_K;
- pure high quartic H^4, and H^3 L and H L^3 with their exact signs, plus fixed-shift projector defect in the thermal bulk;
- nonconstant part of the θ-amplified low cubic C_i (with the X0 h scalar extracted), and β_rest,i. Some known low-only terms can be discarded inside covariance;
- actual active contrast 2σg〈v_H−v_L,β〉 with only the identified X0 β_HH scalar/kinetic removed. Nonconstant low transfer couplings and passive/active correlation are not set to zero.

The collaborator's Fourier example rules out a direct sign proof for the old L²H² contribution. This gain reduction instead removes that entire volume term, leaving mainly high self-cubic, odd high forcing/cross pieces and boundary. It does not establish a quantitative bound for all these remainders, nor does a proof at the true low-history filter automatically transfer to the actual noisy B cut. Need E Covπ(h,R'')≤O(R) or absorbable fractional 6R² Varπ term with O(R) residual. Original five-frame finite lag, critical scale matching and complete Jp dominance still open. No physical samples, no confirmation access, Gate D not passed.
