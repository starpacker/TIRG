# 原 frozen .004：第三协作者四时距 rank 定理与真实 R3 源矩阵/传播证书预检

Original actual passive R3 r=u=1,H=0 (original fixed-drive physical family only differentiated mathematically at zero), K=9|k|²,D=1, original camera A/B and five frames h=.004. No physical sampling, no new readout, no confirmation, no Git write. Explicitly distinguish weak mathematical source J,λ from fixed actual g=.02 and from independent critical scale matching.

## 1. Targeted collaborator evidence independently read at exact commit

Read four files from GitHub starpacker/TIRG exact f7ad393f3c338f33ab0fbf3b652765e6e5046c55, path goal03_dynamic/scale_preflight_20261227/nonconvex_scale/fixed_drive_signed_return_20261229/TIRG_Phase03_Agent3/rays/:
- rank.md blob 5fbfc498b77b52e62236fbed1288b78d106fe840
- weak.md blob beb8d192bcb88ec12132b731815ae554753e8813
- exception.md blob 3b320786a01ab561c406595604e34b998fffbfe3
- detection.md blob 6f6755eed603b199238134b4e6da996da7e41734

The two physical A tail curl rows (c,b),(c,a) at R3 give [[105246/25,−10206/5],[11202,−5328]], det10887372/25≠0. R4,5,6 also strict determinant (same actual interacting weak tail graph). This is independent of camera frame and gives source noncollinearity of true instantaneous projected stationary current functions, not propagated movie moments. Collaborator analytic proof is consistent: for bounded real plane-wave tests after nondegenerate Gaussian exposures, multiplying by known nonzero detector multiplier and varying sum/difference frequency separates the whole projected current at h→0. Hence some finite test matrix has nonzero determinant for sufficiently small h, and analytic time dependence gives isolated exceptions. Their finite-exception upgrade uses passive compact resolvent, finite lower-triangular perturbation matrices, tensor product of three copies to express determinant times B coefficient; diagonal real discrete spectrum and polynomial count allow contour displacement and eventual one real exponential-polynomial sign. I find no substantive flaw in this scope. It cannot locate the finite exceptional points, supply explicit test functions/numerical derivative sizes, or guarantee specified .004 outside. Earlier independently audited auxiliary full-fiveframe spectral counterexample is a valid reason not to replace their error gate by generic analyticity.

The weak product and detection results are conditional on excluding appropriate exception; constants and small chart depend on fixed finite box. Continuous-record regeneration avoids unproved independence; exact common minorization and symmetry of reset law retain parity segment-wise. No implication for full finite-drive Jp critical exponents without uniform matching/normalization. Our actual true R3 original B first weak pure-J fixed-gap sign independently paid J_h<−1.3338e−5, and original fixed g=.02 B same leg direct sign independently paid W_c<−4.98507e−6 (different inference and not extrapolation). Thus at R3 the B weak denominator D>0 at frozen h is already settled, and independent static B score rank gives G≻0. Original local operational upper H_A/(p_B² H_B) bounded already proved. Need only actual A two-column nonzero for matching weak lower, or at least physical actual direction j=λ sign if not asserting uniform all angles. These are not Gate D.

## 2. New true stationary hidden symmetric SOURCE MATRIX rank2

Take original A F=X_aX_c,G=X_b², charge q=(2,2,0)=2b hidden linear probe f=X_q. At true passive base D_i=(As_i)/2 symmetric multiplication (i=J,λ), score-free d_iE=〈f,D_i E〉=(1/2)E[V_i·∇(bar f E)]. Previously D_J,Dλ individually signed and relative to T(q,E) opposing static determinants; independent broad ratio intervals did not establish rank between the D sources themselves. Apply the previously root-verified stronger one-mode fourth-power tilted Gaussian IBP (actual lower E|X|⁴≥2 s P_i^L−s w_i U_i^(3/4), real zero factor3) BOTH to individual J/λ and their exact combined sum before enclosing quartic coefficients, without extra physical input. static_D_rank.py:
  D_J,F [−.24119631787,−.21297516403], D_J,G [−.20925677075,−.18229507942];
  D_λ,F [.19412979816,.22114048599], D_λ,G [.17521168614,.20474900355];
  D_sum,F [−.02216150825,−.01673968950], D_sum,G [−.01095021827,−.00064094221].
True D_JG/D_JF≥.75579544926 and D_sum,G/D_sum,F≤.65414703570, disjoint. With directed interval determinants, use det(D_J,D_λ)=det(D_J,D_sum) exactly:
    **det ∈[−.00450094087619,−.00041041070164]**, strict.
This is genuinely new actual μ finite matrix rank (rank of static symmetric source row through same hidden q, not A movie rank). It provides the source side of a possible two-time scalar rank certificate. It does not by itself pay the conjugated symmetric propagation, odd complements, or endpoint terms.

## 3. Exact true temporal-rank split for partially propagated q-current arms

Define I_E(t)=∫₀ᵗ〈P_s f,T_J P_{t−s}E〉 ds actual passive. Already both I_F(h)<−3.80358e−5, I_G(h)<−7.38647e−5 strictly, and correlated total physical combination I_G(h)−.655 I_F(h)<−7.6229e−6, true propagated skew inserted operator. If for two lags t1,t2 the partially propagated determinant vector
   k_i(t)=[d_iF I_G(t)−I_F(t)d_iG]/P_q
is used, its 2×2 rank determinant factors det(D_J,Dλ) times the signed I_F,I_G temporal determinant /P_q². Part 2 closes the first factor. But this is only a partial source contribution, not even the full projected two-insertion simplex, nor full physical A weak response.

New exact split identity, semigroup only:
   I_E(2h)=I_h(P_h f,E)+I_h(f,P_h E)
          =[exp(−λ_q h)+exp(−λ_E h)] I_E(h)+Ξ_E,
   Ξ_E=I_h(δq,E)+I_h(f,δE),
   δq=P_h f−exp(−λ_q h)f, δE=P_h E−exp(−λ_E h)E.
λ_q=74.5, λ_F=59, λ_G=41 trial only; not actual eigenvalues. Thus the temporal determinant
   I_F(h) I_G(2h)−I_G(h) I_F(2h)
   =(exp(−λ_Gh)−exp(−λ_Fh)) I_F(h) I_G(h)
     + I_F(h) Ξ_G−I_G(h) Ξ_F .
Target is specifically the correlated actual residual difference, not a product of separately signed integrated terms. lag_split.py reuses exact true weighted Hodge gradient row bounds, with δ pre-factor ∫₀ʰe^−λu ≤h−λh²/2+λ²h³/6 and other gradient defect time average; actual charge energy and norm bounds. It shows base ≥1.65652512247e−10, |Ξ_F|≤.000128161687, |Ξ_G|≤.00015909120, joint independent residual cross fee ≤1.33443843198e−7, ~805× the certified base. To certify by equal absolute Ξ fee using current endpoint upper norms, need ≤1.74106506697e−7 (not an actual lower on errors). Neither determinant sign nor rank follows. This explicit partial rank residual is separate from the symmetric D propagation work of fn_tail_actual_A_symmetric_bridge.

Extra exact local temporal derivative: let K1_E=〈A f,T E〉+〈f,T A E〉. By actual μ-gradient IBP and T skew, K1=E[∇barf·(DJ^T−DJ)∇E] plus Hessian terms. Both linear f and q≠±a,±b,±c kill test Hessian contractions. DJ curl=dVJ (score Hessian cancels). In complex convention
   K1_F=−2[(K_q−K_a)P_c+(K_q−K_c)P_a],
   K1_G=−4(K_q−K_b)P_b.
These signs correspond to A positive and I_E(h)=h T_E−h² K1_E/2+... . Using actual refined P:
  K1_F∈[−7.316316785,−7.263005321], K1_G∈[−10.493419943,−10.441628024], K1_G/K1_F∈[1.427170027,1.444776574].
Compute freshly joint sparse weighted dual T_G−1.445 T_F and same at1.427 (both safe ratio exteriors) using exact root operator residual method: intervals [−.036693027,+.014121647], [−.037573100,+.013062665] respectively. Both fail, preserved. Thus even source-side local temporal ratio separation not yet proven; cannot make up a true finite-h rank.

## 4. Concrete four-lag certificate design using original b,c power pair, with exact thresholds

For full A weak rank, use independent existing source-only exact Gaussian reference rank (root tirg_fixed_movie_multilag_rank/LEDGER.json), raw distinct b,c power antisym preserved in mean under original detector since independent circular noise adds constants only, stationarity cancels. Four lags h,2h,3h,4h present in original film, no extra observations. Let vector A=actual coefficients JJ at these four lags, B=actual Jλ. Gaussian comparator k-mass m=2.974, and separately proper static ratio m≈2.90781458, only design references. Exact rational Cauchy-Binet singular lower for comparator: sqrt(Σ all two-row minors² / tr(DᵀD)). m2.974 σmin>4.14561396517e−7; matched >4.16886359335e−7. Full rank transfer suffices true actual vs reference each eight elements error<1.46569587347e−7 (matched1.47391585834e−7). Physical ray only j=λ easier: comparator ||A+B||>2.25492298427e−5, true error per individual element <5.63730746068e−6 suffices for nonzero ray. No actual transfer cost paid.

Better executable *signed filter* avoids independently pricing all eight entries. Based only on frozen reference, choose original 2h and 4h, R=755123063/10^9, row u=D(2h)−R D(4h), anchor z=D(4h), both actual original movie statistics. Exact Gaussian source centers (raw units):
  u = (+6.301621524071e−7,−2.398759296053e−14),
  z = (−.0001369104245524778,+.0001226107507058527).
If true actual signed filtered coefficient errors each <1.5754053810177e−7 and two anchor coefficient errors each <1.2261075070585e−5, then |u_A|L |z_B|L−|u_B|U |z_A|U>2.86530799384e−11. Thus rank2 guaranteed without 4 separate times precision; this is a genuine explicit computable certificate target and selected only on separate analytic reference, not on actual drive. Matched m gives analogous filter and targets in SIGNED_FILTER.json. If q-closure or other true test stronger choose independently; no need claim Gaussian rank persists at u=1.

Key exact doubling identity makes this filter more actionable in conjugated actual stationary weak kernel. Let U_t=√ρ P_t^θ/√ρ on L²μ, K_t=U_t−U_t^*, S_t=(U_t+U_t^*)/2. Exact K_{2t}=S_t K_t+K_t S_t. Expand K_t=j K_{t,J}^{(1)}+j² K_{t,JJ}^{(2)}+jλ K_{t,Jλ}^{(2)}+...; U_t^0=P_t^0, S_t^(1)=j S_{t,J}^{(1)}+λ S_{t,λ}^{(1)}. Then
   K_{2t,Ji}^{(2)}={P_t^0,K_{t,Ji}^{(2)}}+{S_{t,i}^{(1)},K_{t,J}^{(1)}}.
Here {X,Y}=XY+YX. Pure skew×skew cancels exactly. To evaluate measured contrast endpoints also expand √ρ F, √ρ G: for order Ji, added terms .5〈s_i F,K_t,J^(1) G〉+.5〈F,K_t,J^(1) s_i G〉. First-order K pure J; endpoint stationary terms kept. Thus at t=2h the filtered second operator =K_t,Ji^(2)−R{P_t^0,K_t,Ji^(2)}−R{S_t,i^(1),K_t,J^(1)}, with the analogous endpoint first kernel filter. This is exact algebra under original time/noise, not approximation. It pinpoints the necessary true signed operator residual (rather than independent unbounded T2/D1 estimates at two times): computed actual full-even sector on the selected b,c power pair plus true S_i,K_J first operators. The current q partial bridges alone do not give these on powers. Prior general stationary symmetric D fees ∼.2–.8 normalized presume separate arms, far too large. Need a new source-specific signed dual or verified finite-rank matrix (and q-endpoint score) to meet filter error threshold; this is not yet paid.

## 5. Collaborator residual implementation feasibility

Their X=Dom(1+A)^1/2 triangular Gram scheme is mathematically valid for source-only passive polynomial/Galerkin trial. For actual R3 r=u=1, easy explicit global K_i exists but enormous. True stationary quadratic form by L Z and IBP:
  E[Z² f²]≤6N E f²+6 E|∇f|²
because L Z=2N−2Z−Q4/3≤2N−2Z−Z²/3, and 4|f x∇f|≤2Z f²+2|∇f|². Pointwise ||V_J||≤2 Kmax√N Z, ||Vλ||≤3 Kmax√N Z via ||φ||∞≤√N√Z, Kmax=81,N=123, and similarly β≤Kmax√N Z. So valid full multiplication K_J≤2 Kmax N√6, Kλ≤3 Kmax N√6, on order 4.88e4/7.32e4. This global recursion despite being rigorous cannot reasonably pay 1e−7 directional rank fees with currently available residuals; it is not an intrinsic lower limit of actual error. Use actual source-specific Hodge/charge form bounds, no enormous all-operator norm. Existing complete even 23 quadratic Gram/Bochner, actual signed passive raw propagation, odd 3-probe Dirichlet, new source D-rank and correlated skew are already executable pieces. Missing are true degree-six off-block symmetric row, true stationary q-response and mixed cross operator on original A power witness (with temporal filtering and endpoint term), not new physical trajectories. No claim of A fixed h exclusion, Gate D, or actual nonzero g=.02 continuation.

Reproduce static_D_rank.py, temporal_static.py, dual_time.py 1.427/1.445, lag_split.py, four_lag_target.py, signed_filter.py. Exact rational outputs retained. No simulations.
