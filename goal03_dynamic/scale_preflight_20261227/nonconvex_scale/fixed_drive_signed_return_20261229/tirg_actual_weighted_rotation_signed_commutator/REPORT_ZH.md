# Actual half-density rotation commutator: stationary angular score enters signed propagation only with true current

Original activated M1 fixed arm, true stationary ρ, L=S+T with S=Δ+∇logρ·∇ symmetric and T=v·∇ skew. Ω is one selected real coordinate rotation (e.g. phase b/c, or general low plane), divergence-free Euclidean Killing field. Let q=Ω logρ actual angular stationary score and χ=Ω(logρ+H) relative score. Prior full-state Ward [Ω,L]=−∇ΩH_an·∇+σg[Ω,β] for forward, with radial mass and diffusion commutators canceled. Here an additional true stationary skew conjugation reduces the score derivative to a symmetric multiplication.

## 1. Exact weighted generator
Since Ω†=−Ω−M_q in L²(ρ), define R=Ω+(1/2)M_q, so R†=−R (densities/weighted domains via localization). Killing and product rule give
 [Ω,S]=∇q·∇,
 [M_q,S]=−M_{Sq}−2∇q·∇.
Thus
  **A=[R,S]=−(1/2)M_{S q}**, self-adjoint multiplication.
Also [M_q,T]=−M_{Tq}, hence
  **B=[R,T]=c_v·∇−(1/2)M_{Tq},   c_v=[Ω,v]=σg[Ω,β]−∇χ**,
and B skew because differentiated true current divergence gives divρ c_v=−Tq. No unverified reversible density or weak drive. The large passive angular gradient cancels from this differential commutator; q already contains physical nonradial score. The actual score multiplication Sq remains potentially large.

## 2. Exact signed finite-gap commutator has no standalone symmetric score insertion
For true P_h and stationary P_h†,
 [R,P_h−P_h†]
  = ∫₀ʰ [P_{h−t}(A+B)P_t−P_{h−t}†(A−B)P_t†]dt
  = ∫₀ʰ [(P_{h−t}−P_{h−t}†) A P_t
       +P_{h−t}† A(P_t−P_t†)
       +P_{h−t} B P_t+P_{h−t}† B P_t†]dt.
These are exact weak identities on true semigroup domains (or approximate smooth cutoffs and retain combined limits), since R unbounded. **Every multiplication by S q is accompanied by one true propagation difference P−P†**. That difference itself equals 2∫P† T P, so there is at least one actual current insertion. The remaining B terms are actual rotated current, including physical active Jacobian and relative angular score derivative. At reversible equilibrium T=B=0 and entire formula vanishes, despite possibly huge angular passive score q. This is stronger than taking unsigned separate ΩH or score gradient norms in two arms.

For radial endpoint power tests f,g on the selected modes, Ω f=Ω g=0. Then, writing D_h=P_h−P_h†, skewness of R gives
  〈f,[R,D_h]g〉=−½[〈q f,D_h g〉+〈f,D_h(q g)〉].
Thus the above exact commutator is a true signed angular-score insertion into radial power prediction pairs, not full hidden-space score norm. For individual reached radial ΩP_hD one also has
  ΩP_hD=½[P_h(qD)−q P_hD]+∫₀ʰ P_{h−t}(A+B)P_t D dt.
Both boundary terms and current-source term matter; no replacement by a single stationary derivative.

This true rotation relation allows one to combine symmetric torque score terms before absolute norms in signed propagation. However actual weighted Sq current pairings, c_v rotation and detector/low feedback still need relative p_B J_B bounds. It does not pay phase-area cross-weighting or full conditional movie KL. No physical integration, Gate D unchanged.
