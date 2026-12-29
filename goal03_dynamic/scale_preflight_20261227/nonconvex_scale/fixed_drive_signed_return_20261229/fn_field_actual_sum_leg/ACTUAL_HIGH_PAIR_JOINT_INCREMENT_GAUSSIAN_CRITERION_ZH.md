# Actual joint real charge conditional intensity increment: translation, Gaussian criterion, and physical missing cost

Original actual M1 fixed drive, same-sign filtering on entire low history π; engineering u=R/3. No new physical acquisitions. Use previous ACTUAL_HIGH_PAIR_BOUNDARY_COMMUTATOR_OBSTRUCTION_ZH.md. All covariance here is conditional on actual low history unless explicitly called surrogate.

## 1. Joint fixed charge and translation do not repair sign

Set real e1=√2cos(q·r), e2=√2sin(q·r), h_j=∫ e_j y_H², k_j=∫ e_j f y_H², f=φ_L² and b=|φ_L|. Define g(r)=y_H²(r)−π y_H²(r), Cπ(r,r')=π[g(r)g(r')]. Exact JOINT bulk identity:
  Σ_j Covπ(h_j,k_j) = Σ_j Varπ(∫ e_j b y_H²)+Dπ,
  Dπ=∫∫cos(q·(r−r')) (b(r)−b(r'))² Cπ(r,r')dr dr'.
This follows from e1 e1'+e2 e2'=2cos(q·d) and symmetrizing f(r),f(r'). The original projected anti-commutator adds the two explicit boundary terms of previous report. Conditional independence replicas Y,Y' from π give Cπ=½ π⊗π[(Y²(r)−Y'²(r))(Y²(r')−Y'²(r'))]. This is symmetric PSD, not entrywise positive. Joint true translation invariance (low history and replicas simultaneously translated) permits E Dπ=∫ cos(q·d) F(d)dd with F(d)=E∫(b(r)−b(r+d))² Cπ(r,r+d)dr. This F need not be PSD or nonnegative.

Indeed the previous explicit high plane-wave fixture has sine h,k exactly zero by evenness, so its negative cosine covariance also gives negative pair dot product. Randomly translating the entire low and two-point conditional high law gives a translation-invariant joint law: the two-vectors h,k rotate identically, preserving their covariance trace. The fixture does NOT model actual stationarity; it proves translation invariance, conditional replicas, and boundary-free Fourier algebra alone cannot establish desired bulk sign. Low envelopes can be spatially long even deep in shell.

## 2. Quantitative sufficient Gaussian surrogate, including nonzero conditional mean

At each fixed low history suppose *as an auxiliary hypothesis only* Y is Gaussian in the high Fourier subspace, with mean m(r), covariance operator K. Gaussian fourth identity in real coordinates:
  Cπ(r,r')=2 K(r,r')²+4m(r)m(r')K(r,r').
Both terms PSD as kernels; pointwise first term nonnegative, second not necessarily. If K≤C R^-2 I on high coefficient space, diag K≤C R^-2 N_H≤C R, since sum of complete real Fourier basis squares equals N_H. The Schur product operator bound
  ||K∘K||op≤sup_r K(r,r) ||K||op≤C/R
follows by expanding K(r,r')=Σ λν aν(r)aν(r'), then ∫ v(r)K²v(r')=Σ λν〈aν v,K(aν v)〉≤||K||op∫K(r,r)v². This is valid even when K not spatially homogeneous.

For any real e of bounded amplitude, arbitrary f fixed by low history,
  Varπ(∫e y²) ≤ C/R +C R^-2∫m²;
  Varπ(∫ef y²) ≤ C/R∫f²+C R^-2∫f²m²,
and same bound for projected quadratic using matrix form 2Tr(M K M K)+4m^T M K M m. For projected anti-commutator separately use conditional Var(y^T M y)≤2||K||op² ||M||F²+4||K||op||Mm||². For M=P M_{ef}P and symmetrized product P M_e P M_f P, Frobenius norm²≤C N_H∫f² since P contractive and M_e bounded; mean norm for product also needs actual weighted projected m (not automatically local f²m²). Thus easiest bulk sufficient condition is E∫f²≤CR², E∫m²≤CR, E∫ f²m²≤CR³. The last follows from appropriate actual low and high mean L6 moments O(R³), but is NOT implied by the archived full-field L4 moments alone or arbitrary sharp shell projections. Under these hypotheses conditional Cauchy–Schwarz and expectation yield |EΣ Covπ(h,k)|≤C sqrt(R^-1 R)=C. Hence u times this is O(R), which is precisely the required Riccati-scale fee in previous gain absorption. If m=0 the mixed sixth cost disappears. A centered homogeneous Gaussian law is not needed for this absolute bound; op covariance and true conditional Wick identity or bounded excess-fourth covariance suffice. Neither conditional Gaussianity nor even pointwise K op≤CR^-2 is established for actual filter. Its known trace Riccati bound O(R) alone is insufficient: one large eigenvalue of size R respects it.

An actual sufficient replacement is the exact decomposition Cπ=2K∘K+4m m'K+Eπ^excess, defining Eπ^excess by subtraction (includes third and fourth central moments). After the Gaussian-part price above, the *signed* tested excess contribution 2 Re E∫∫ e^{iq(r-r')} f(r') Eπ^excess(r,r') ≥−O(1) (lower bound against adverse covariance) is the missing actual condition. No unweighted fourth moment closure assumed.

## 3. Stronger decrement for homogeneous centered Gaussian surrogate

Now impose stronger auxiliary hypotheses m=0 and K(r,r')=∑ a_p exp(ip·(r-r')), a_p=a_-p≥0, supported on H, zero-extended. Then intensity spectrum Ĉ(k)=2Σ_p a_p a_{k-p}; Ĉ(k)≤Ĉ(0), and
  Ĉ(0)−Ĉ(q)=Σ_p (a_p−a_{p-q})².
At fixed low history f and b can still be arbitrary, fixed. In joint increment identity integrate spatial location:
  ∫(b(r)−b(r+d))²dr=2Σ_l |bhat_l|²(1−cos(l·d)).
Consequently EXACT Dπ=2Σ_l |bhat_l|² [Ĉ(q)−(Ĉ(q+l)+Ĉ(q-l))/2]
and therefore
  Dπ≥−2||b||²[Ĉ(0)−Ĉ(q)].
This lower bounds adverse signed increment independently of low spatial bandwidth or shift l; the common scalar high intensity is positive in the first variance term and no absolute increment penalty is needed.

For an illustrative safe-shell Gaussian multiplier a_p=(K_p+r)^−1 1_H, all H eigenvalues K_p+r≥cR², |r|≤CR². Fixed q shift: common support variation ≤CR^-3 from difference K_p−K_{p−q}=O(R); O(R³) terms. Lost/entered boundary O(R²) terms each square O(R^-4). Hence Ĉ(0)−Ĉ(q)=O(R^-2) (bulk O(R^-3)). Since actual total EZ_L=O(R), such a conditional surrogate (with uniform near-shift modulus) would give u E Dπ≥−C, stronger than O(R). No low field smoothness required. For nonhomogeneous conditional K or nonzero mean the Fourier diagonal argument does not apply: conditional low field generally breaks translation, even though joint unconditional law respects it. One cannot replace expected product with product of averages. True conditional intensity C may be charged across different transfers or retain low envelope; known shell energy does not imply near-shift modulus or Gaussian Wick identity.

## 4. Real physical remaining step

For the true actual same-sign filter, pay either joint conditional excess plus op covariance plus weighted mean as in §2, or directly prove weighted conditional intensity near-shift decrement analogous to §3 (and separate projector boundary term). Current contraction proves trace and gain budget but neither suffices for either criterion. Conditional low history and noisy B cut are distinct, including inter-history means. No new physics run, no Gate D claim.
