# True positive normal-form ratio messages: exact weighted similarity contraction, no uncontrolled exponential mass multiplier

The collaborator's centered mass Feynman–Kac gauge removes μ in a weighted ODE but may produce a severe exponential scalar path weight. For original observable F(D,W), use the previous positive normal-form Ṽ=χ U+(1−χ)W+δ (δ>0, U=W+4σgZΣ), which is actually pointwise positive (≥W/2+δ). This gives a different exact, norm-controlled similarity. It does not approximate W or remove original ZΣ correction; rare endpoint correction previously exponentially bounded under stated bare envelope.

Let ρ actual stationary sign-arm law and P_t, P_t† actual full Markov semigroup. Define weighted measure dω=Ṽ² dρ (no need to normalize), and Q_t f=Ṽ^−1 P_t(Ṽ f). Then Q is a similarity transform, not stochastic kernel. For every 1≤p≤∞ (appropriate ess sup at ∞),
  **||Q_t f||_{L^p(Ṽ^p ρ)}=||P_t(Ṽ f)||_{L^pρ}≤||f||_{L^p(Ṽ^pρ)}.**
For p=2, true Q_t†_ω=Ṽ^−1 P_t† Ṽ, also contraction; no factor e^{|r|t}, no assumption common μ positive. This is actual Markov stationarity transferred exactly by multiplication (unitary from L²ω to L²ρ). In particular w_t=Q_t1=P_tṼ/Ṽ and w_t† similarly have bounded true weighted norm ≤||Ṽ||₂, though their pointwise unweighted inverse tails and angular derivatives still require care.

With a=D/Ṽ,
  **½ C_{D,Ṽ}(h)=½[〈a,Q_h1〉_ω−〈1,Q_h a〉_ω].**
The weighted generator
  L^Ṽ=Ṽ^−1 L(Ṽ⋅)=L+2Γ(log Ṽ,⋅)+M_{LṼ/Ṽ}
has exact symmetric/skew parts in weighted L²:
 S^Ṽ=Δ+∇log(ρ Ṽ²)·∇+M_{S Ṽ/Ṽ},
 T^Ṽ=T+M_{T Ṽ/Ṽ}.
T^Ṽ is skew (potential term required for weighted divergence), S^Ṽ symmetric. Weighted Dirichlet energy exactly
  **−〈f,S^Ṽ f〉_ω=Eρ |∇(Ṽ f)|² ≥0**
for true form domain. Consequently signed weighted propagator Q−Q† is actual current Duhamel with T^Ṽ, not an independent unstable freezing parameter. Any use of a positive potential scalar exponential for Q must respect this exact similarity.

## Actual energy available vs reached angular deficit
For w_t=Q_t1,
  ∫₀^∞ Eρ |∇(Ṽ w_t)|² dt = Varρ(Ṽ)/2,
the ordinary true stationary dissipation. This is a reached message energy in correct weighted coordinates without estimating e^{∫μ}. For angular a,
 Ṽ Γ(a,w_t)=Γ(a,P_t Ṽ)−w_t Γ(a,Ṽ).
Thus the exact angular ratio derivative can be split into one true Dirichlet reached gradient and the *actual same-state* quotient-gradient subtraction. Cannot claim ∫ Eω|∇w|²≤Var(Ṽ)/2: expanding energy gives a potential term −Eω[(S Ṽ/Ṽ)w²], not generally favorable. Need actual angular-weighted variance/inverse-moment and sign correlations; both terms should be combined with opposite-arm messages. Rare clipped-region endpoint errors and original hidden ZΣ correction retained separately, as prior report.

This eliminates a possible artificial exponential propagation fee for the Ṽ-based Doob bridge and gives a concrete correct norm. It does not prove directional relative p_BJ_B nor make the different centered mass gauge Q^μ contractive. No data, original gate unchanged.
