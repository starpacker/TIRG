# Exact original common movie C_o+D_o split: paid posterior-product component, actual between-history residual and algebraic obstruction

Original physical stationary M1, actual full B movie Y, original h=.004 and full B real cut Z. No new data. Use actual U(Y)=E[s|Y], W(Y)=E[sε|Y] with ||U||₂=p, ||W||₂=J (or ≤ given J_B), true actual mixture. Prior common joint-cut formula fn_history_joint_hidden_return_projection/REPORT_ZH.md and nested endpoint report. Root actual full product H¹ return applies to any bounded terminal variable with small true L¹, not only literal UW; this fact yields a specific additional interface. It does not solve hidden covariance in general.

## 1. Actual common residual posterior/innovation decomposition, arbitrary test rank
At full cut state x and real Z, let A,B bounded functions of pre/post common windows (cut exposure assigned once). For the moment use scalar product tests. With true s,ε labels, define m_a=E[s A|x,Z], t_a=E[sε A|x,Z], m_b=E[s B|x,Z], t_b=E[sε B|x,Z]. The prior orientation n_a=−t_a, n_b=t_b. Thus actual signed covariance part of C_o+D_o is
    ∫ν(dz)[Cov_z(m_a,t_b)+Cov_z(t_a,m_b)].
An additional explicit mismatch term weighted 1−d² is retained separately; under physical hidden block saturation previous theorem pays it but shifts covariance into block variables. None of the following drops it or assumes it zero.

For each window A, decompose
    m_a=m̃_a+r_a,   m̃_a=E[U A|x,Z],  r_a=E[(s−U)A|x,Z],
    t_a=t̃_a+k_a,   t̃_a=E[W A|x,Z],  k_a=E[(sε−W)A|x,Z],
and same B. Since Z belongs to actual full movie Y, E[r_a|Z]=E[k_a|Z]=0 by tower over Y. This does NOT imply these residuals vanish conditional on hidden x. The exact expansion of each covariance is, e.g.
    Cov_z(m_a,t_b)=Cov_z(m̃_a,t̃_b)
           +E[r_a t̃_b+m̃_a k_b+r_a k_b|Z].
Both posterior-projected parts have actual L² norm at most p or J (conditional Jensen, bounded window tests), so
    ∫ |Cov_z(m̃_a,t̃_b)|ν(dz)≤2pJ,
and similarly other term. No factorization assumption for U,W, windows or detector. Cross hidden terms have only one measured factor unless independently controlled, pure hidden r_a k_b neither.

For arbitrary bounded O(z,Awin,Bwin), take conditional signed measures m̃_a(x,z,dA)=E[U 1_{A∈dA}|x,z], t̃_b similarly, with total variation≤E[|U||x,z], E[|W||x,z]. Product measure weighted by O has bounded scalar value V(x,z), |V|≤1 and **E|V|≤pJ**. Its conditional mean-product subtraction has same integrated TV price. Thus the both-posterior part of actual C+D is paid in TV at O(pJ) without finite polynomial basis or inverse Gram. The hidden residual measures remain exactly as above, not removed by this refinement.

## 2. Distinguish same-film product from product of projected marginals
For scalar A,B,
    Cov_z(m̃_a,t̃_b)
     =E[UW AB|Z]−E[UA|Z]E[WB|Z]
        −E[Cov(UA,WB|x,Z)|Z].
This is just total covariance, retaining last within-cut conditional covariance. Under arbitrary window test O use signed kernel difference
    Δ_post(x,z)=E[UW δ_(Awin,Bwin)|x,z]−m̃_a⊗t̃_b.
Its average TV≤2pJ by conditional Jensen and Cauchy. The two objects are not pointwise equal, since U and W each depend on the full original film; products of actual conditional expectations do not equal actual conditional expectation of product. Both are bounded terminal functions with small integrated L¹; this is the useful precise property, rather than false pointwise factorization.

At any mathematical physical high-pair insertion h (e.g. charge h_q from actual return kernel), for bounded product test:
    Cov(h,m̃_a t̃_b|Z)
      =Cov(h,UW AB|Z)−Cov(h,Cov(UA,WB|x,Z)|Z).
Thus the literal same-film product covariance arises in the **both-posterior projected insertion**, but an additional conditional covariance term must be retained. Root H¹ lemma applies to both because each terminal bounded variable has L¹≤constant pJ, not because the extra term vanishes. For general O use V above or Δ_post contracted against O. On each fixed physical sign arm the L¹ bound costs at most factor2 from actual symmetric physical sign mixture (no assumption both sign-arm mark norms equal). Conditional physical martingale Q_t=E[V|full physical past], including integration of all detector noise, hence has exact H¹ budget as in root. Even if V is a conditional kernel product or its difference, it is an actual terminal random variable, so this extends the direct return bound whenever the physical term is genuinely Covπ(h,V). No claim original C+D itself already equals one such high insertion (physical direction return must still identify that source).

## 3. Exact remaining between-history covariance at the original real cut
Let ℒ_s denote full true low physical past at cut and fixed sign s; include s when using mixture. This is an analytic hidden conditioning, not measured by original B camera. True cut noise Z independent of hidden h conditional on ℒ_s, since all cut camera modes low. Put ĥ=E[h|ℒ_s], V̂_Z=E[V|ℒ_s,Z]. For every bounded terminal scalar V as above, true law of total covariance on original noisy Z gives
    **Cov(h,V|Z)=E[Cov(h,V|ℒ_s,Z)|Z]
                    +Cov(ĥ,V̂_Z|Z).**
The first term is actual within-history innovation at real cut. If φ(Z) any bounded scalar test, exact
    E[φ(Z) Cov(h,V|ℒ_s,Z)] = E Cov(h,φ(Z)V|ℒ_s),
because E[h|ℒ_s,Z]=E[h|ℒ_s]. Thus original cut/test multiplication can be integrated into the terminal variable in root H¹ return; no issue that Z contains independent detector noise. Fixed-sign covariance is the one treated by actual same-sign high filter. This precise identity applies to all small-L¹ bounded terminal variables V from §1/2, not just literal UW.

The second term, conditional covariance of true **low-history means**, is not controlled by root direct high covariance kernel. Quantitatively |h|≤C Ztot (radial variable, not noisy cut). Conditional Jensen/Markov using actual radial exponential tail gives |ĥ|≤CR except exponentially small probability, and same for E[ĥ|Z], with L²≤CR. Since E|V̂_Z|≤E|V|≤pJ, bounded,
    E|Cov(ĥ,V̂_Z|Z)|≤C R pJ+C R e^(-cR³).
This retains pJ but has an R growth, not the needed actual positive-power suppression. Could use true observed visible polynomial projection of ĥ, paid by Gaussian derivative tools under independent scale hypotheses; full between-history component not established. Low-history mean is not the same function as actual noisy-camera posterior. No declaration that high filtering settles entire observed cut.

## 4. Concrete obstruction to identifying all C+D with measured UW products
Auxiliary stationary Markov/label example, not M1 and no physical approximation. Let hidden H=±1 and drive label s=±1 independent uniform and constant. Phase C_t runs deterministic oriented 3-cycle (at chosen exposure increments) with uniform initial phase, hence stationary on integer exposure times. Visible frame is sH e_{C_t} in R³ plus independent unit Gaussian noise. Playback label ε uniform reverses actual movie. Entire movie depends on s,H only through their product; transformation (s,H)→(−s,−H) leaves observable movie and ε unchanged. Thus U=W=0 identically even with full original finite film. Full hidden cut (H,C0), conditional on s,ε,Z, pre/post deterministic phases and independent noises, so cut Markov factorization holds exactly.

Use bounded pre/post tests A=tanh(y_{pre,0}), B=tanh(y_{post,2}) at exposures one before/after center. Let a=E tanh(1+N)>0 (N unit normal). True sign conditional expectation of A=sH a if active phase0, else0, and similarly B for phase2. Physical-forward phase pair pre0,post2 occurs with probability1/3 (center1); reverse pair pre0,post2 impossible. Hence E_+AB=a²/3, E_-AB=0, nonzero direction half contrast a²/6. All measured sign products U,W are zero, Vε=0, so this contrast must lie in C+D. For selected odd tests a0=b0=0 and δ0=0 at full cut, hence even the explicit mismatch term is zero: marked hidden covariance alone supplies contrast. This example respects stationary reversal and conditional cut independence; it is not actual M1 counterexample or proof of actual critical competitor. It decisively shows why algebraic substitution of whole residual by same-film UW covariance cannot be valid on the basis of labels and Markov cut alone. Additional true M1 suppressions of hidden-label innovations are essential.

Scope: this establishes a rank-free posterior-product portion, exact physical high-insertion H¹ interface, and two remaining classes (hidden residual marks and between-low-history means), preserving actual detector/noise/labels. Root direct H¹ covariance still owes its physical R' and shifted gain pairing. No physical acquisitions; no Gate D pass.

## 5. Exact translation charge and residual projection geometry
Under true stationary spatial translations, all full movie fields/noises transform equivariantly (original circular Fourier detector); physical labels s,ε themselves unchanged, so actual posterior U(Y),W(Y) are translation neutral. h_q at nonzero Fourier charge q transforms by e^{iq·a}; full low histories, stationary sign-arm filter, actual x,Z conditioning and true semigroups commute with translation. Therefore **unadorned Covπ(h_q,UW) integrated over actual stationary law vanishes identically for q≠0**, including actual finite window. This does not mean direction source is absent: physical test normally carries opposing charge. If O has charge −q and |O|≤1, terminal UW O still has E|UW O|≤pJ. More generally use its required Fourier component by Haar averaging O(τ_a·)e^{iq·a}; operation has sup norm≤original bound. Products of actual posterior-projected window measures similarly support charge selection by equivariance. Real cosine/sine readouts obtained by real/imaginary components. The H¹ estimate remains unchanged for each charged bounded source, not just neutral product; do not claim neutral-product return pays a nonzero-charge bare insertion.

Let P_lat denote orthogonal conditional projection onto σ(x,Z), P_B onto actual full B film Y. Both contain cut Z, but neither contains the other. For scalar cross term r=(s−U)A(Y), or (sε−W)A(Y), true P_B r=0. Let V=W B(Y) (or U B). Thus exact conditional-on-Z projection identity
    E[(P_lat r)(P_lat V)|Z]
       = E[r P_lat V|Z] = E[r (P_lat−I)V|Z].
Conjugate as appropriate for complex charge. First equality tower; second E[r V|Z]=0 as Z and V are B-measurable. Equivalently use E[r (I−P_B)P_lat V|Z]. This cancels all purely observed B components of hidden cross residual, including conditional-on-noisy-cut projection; but (P_lat−I)V is true detector/prediction innovation. Conditional L² contraction bounds integrated cross by ||r||₂||(P_lat−I)V||₂≤C J (or Cp), not pJ. No identity gives other small factor solely from projection; if V deterministic on cut-state and Z then (P_lat−I)V=0 and cross vanishes, a special case not valid general full film.

For latent h(x) insertion, same algebra gives
   E[h P_lat r P_lat V|Z]=E[r h P_lat V|Z]
    =E[r{h(P_lat−I)V+(h−P_B h)V}|Z],
because (P_B h)V is full B-measurable. New term is true hidden h fluctuation relative to actual B, not zero under cut smoothing. Centering h by any Z-measurable mean preserves this identity. Thus the relevant cross debts have explicit conditional innovations instead of raw sign product.

For pure residuals r_s=(s−U)A and r_t=(sε−W)B, both P_B r=0 but r_t itself is not B-measurable. Hence
   E[P_lat r_s P_lat r_t|Z]
     = E[r_s r_t|Z]+E[r_s(P_lat−I)r_t|Z]
     = E[(E[ε|Y]−UW) A B|Z]+E[r_s(P_lat−I)r_t|Z].
The known UW product component has pJ price; first remaining term contains the true direction posterior itself (circular for full arrow upper), and second is latent conditional innovation. No cancellation from noisy-cut conditional mean, which is already enforced by P_B containing Z. The stationary 3-cycle fixture in §4 has all posterior-projected cross zero, and pure residual genuinely nonzero, so lack of an algebraic collapse is exact. Actual M1 may provide further physical suppression, but it must use true joint source propagation.
