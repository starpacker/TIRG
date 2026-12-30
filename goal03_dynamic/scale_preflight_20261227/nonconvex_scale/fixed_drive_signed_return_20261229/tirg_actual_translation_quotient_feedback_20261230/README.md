# Translation-quotient lower for actual hidden critical memory; a symmetry obstruction to purely odd soft feedback

2026-12-30. Original fixed physical drive zero-external-field M1. Pure analysis, unchanged high mask, no physical integrations or new collaborators. Inputs: actual finite-critical-amplitude signed restoration and required late reset gap from 9170d4f (take beta>=.75 conservatively), actual rank-free different-complement gain from ded70731, and conditional low-history noise removal e249fa6. **New exact symmetry constraint on the remaining actual critical feedback.** This does not assume thermodynamic-limit Taylor differentiability and does not incorrectly approximate an extensive low thermal background by zero. Gate D OPEN.

## 1. Required *joint* path-law difference survives quotient by spatial translations

Use the regular slow candidate S=Var(q)->0, chi=VS->infinity, positive/negative bounded normalized q gates h_± of masses bounded away from zero, and the explicit growing slow-window/old-high-erasure hypotheses of 9170d4f. Define on [0,b_R] the actual non-q remaining complement history Y and fresh high noise W, with q reset to common m in the analytic comparison and high initial state fixed at zero. Let A_R(Y,W) be the late average of the actual original q-force polynomial evaluated on that reset high map. It is deterministic given its inputs, uses the original b, and the two label-conditioned laws have the already strictly proved gap
   E_+ A_R(Y,W) - E_- A_R(Y,W) >= c sqrt(S).
Here c>0 fixed on the hypothesized regular critical candidate. Fresh high W is independent of initial label *before* conditioning on Y.

Let translations T_x act on every history time and on high noise path by the same unitary spatial Fourier representation. The original gradient/cubic drift, exact masks, constant reset and zero high seed respect translations. The spatially averaged q-force is invariant. Hence **exactly**
   A_R(T_x Y,T_x W)=A_R(Y,W),
and the Gaussian high path law gamma_H is itself translation invariant. These facts do not depend on actual hidden-history mutual correlations or on drive sign pairing.

Write mu_w^±=law(Y | W=w, h_± tilt) (regular conditional path laws) and d4 as in ded70731: (b_R^-1 integral ||Y_1(t)-Y_2(t)||_4^4 dt)^(1/4). For any deterministic translation T, comparing the plus law to the jointly translated minus law keeps the same unconditional force gap. Conditional on the same high innovation w, their low histories are distributed as mu_w^+ and T_* mu_(T^-1 w)^-. The translated law still has identical marginal gamma_H in w. Both reset marginal moment bounds are unchanged by translation. Coupling the low histories given common w and using the already exact rank-free force gain, then taking measurable near-optimal couplings, yields
 **inf over fixed spatial translations T of E_gamma W4(mu_w^+, T_* mu_(T^-1 w)^-)^4 >= c' S².**
Uniformity in T follows because the response gain constant depends only on the two fixed moment marginals, not on Fourier phases. This is strictly stronger than the previous necessary same-noise transport (T=I). It excludes an apparent label difference that is only a spatial origin/phase choice on the two joint path laws. It is not permissible to choose a random T(w) that changes the law of w; fixed T or other verified gamma-preserving transformations only.

## 2. Exact half-period parity separation, with extensive backgrounds left intact

Take a half-period translation T=T_h with angular shift π h, h a vector of 0/1 entries. It is an involution on retained real fields and commutes with the original masks and differential operators. Define projections P_+=(I+T)/2, P_-=(I-T)/2 on even and odd parity histories. For any coupling of Y_+~mu_w^+ and Y_-~mu_(T^-1 w)^- in the translated common-w comparison, the identity
  Y_+-T Y_-=P_+(Y_+-Y_-)+P_-(Y_++Y_-)
is exact before applying the path metric.

Thus the previous positive lower means that, under ANY such coupling, at least one of the two following defects at actual critical amplitude cannot vanish (in joint expected fourth-power d4 metric):
  even sector: P_+(Y_+-Y_-),
  odd sector: P_-(Y_++Y_-).
More precisely their L4 path/probability norms must sum to >=c'' sqrt S, by the triangle inequality. If an underlying emergent sign-symmetric critical fluctuation produced *only* an odd-sector sign reversal relative to the same even-sector history, with both defects o(sqrt S) under the rotated joint-noise coupling, this would contradict the actual required restoration gap. Neither defect is asserted small in original M1. This is a concrete necessary violation, including the hidden-noise correlation, not a parity assumption about the actual stationary field.

Notice that the even sector can contain a large O(1) noncritical background; the condition is that it is the SAME at critical-amplitude accuracy under the chosen coupling, not that all even modes have tiny absolute amplitude. The odd sector may also have noncritical background that is coupled by the correct sign relation. Independent thermal mode-count bounds do not prove such a coupling.

## 3. Remove the joint-noise coupling assumption on genuinely controlled history classes

In e249fa6 the high scalar force was uniformly concentrated over a deterministic class of bounded low histories with sup-L-infinity delta_R=R^-2 net entropy H_R=o(R^(3/2)), even when actual Y is adaptively correlated with W. If in addition H_R=o(chi), chi>>log R and actual class-membership exceptional histories negligible at sqrt S scale, it gives
 E_± A_R(Y,W)=E_± bar A_R(Y)+o(sqrt S),
where bar A_R(Y)=E_gamma A_R(Y,W) is the deterministic clamped-high mean response. The old high initial seed has already been erased in this construction. No assumption here that the actual full fixed physical low band satisfies this complexity bound.

For deterministic bounded histories (including arbitrary bounded even background) the same-noise input gain from ded70731 and uniform clamped high moment bounds from e249fa6 imply
 |bar A_R(Y1)-bar A_R(Y2)| <= C d4(Y1,Y2).
Importantly C uniform R, for the prescribed late window comparable to full input length and the bounded history class. To see it, give both histories the same high W and reset zero, bound averaged P_l by Holder with their uniform fourth moments, and use the exact retained-energy force estimate from ded70731. No uniform second derivative in low input needed. Equivariance and gamma_H translation-invariance yield bar A_R(T Y)=bar A_R(Y) for every spatial translation. For any individual pair take the infimum over translations in the first Lipschitz inequality:
  |bar A_R(Y1)-bar A_R(Y2)|<=C d_quot(Y1,Y2),
  d_quot(Y1,Y2)=inf_T d4(Y1,T Y2).
This is the ordinary distance on translation orbits (a pseudometric before quotient). Here the optimizing translation MAY depend on the pair; the noise was already averaged, so no measure-preservation difficulty. If the small-history-class condition holds, the actual marginal label path laws mu± must satisfy
 **W1_(d_quot)(mu+,mu-) >= c''' sqrt S.**
If the class is only a high-probability event, this inequality applies after the same negligible bad-event treatment and normalizing/truncating to the bounded class, using actual uniform force moments. Thus merely having macroscopically different-looking low paths because of translation phases is not enough to pay the critical recovery gap.

In particular, for deterministic background Y0 invariant under a half translation T, and bounded histories Y0±delta remaining in the scope of the Lipschitz bound,
 **|bar A_R(Y0+delta)-bar A_R(Y0-delta)| <= 2 C d4(P_+ delta,0).**
Proof: T(Y0-delta)=Y0+P_-delta−P_+delta; compare directly. Odd-sector perturbations alone give exact equality, even if the mean response as a function of amplitude has a narrowing cusp. This statement is nonperturbative and includes all nonlinear high dynamics. It does not require background energy to vanish as R->infinity.

## 4. Which soft packets are constrained? Exact finite Fourier algebra

For integer wavevector p, T_h acts by (-1)^(p dot h). A finite set of allowed soft modes has a common sign-flipping translation iff the binary linear system (p mod 2) dot h=1 for every selected p is solvable. Over F2 this holds iff there is no odd-cardinality subset of the parity vectors whose xor is zero; otherwise summing those equations gives 0=1. Conversely any inconsistent binary linear system has such a dependency, by row reduction. Both sine and cosine directions of a mode transform by the same sign.

The entire first nonzero Fourier shell (±coordinate unit vectors) has a common flip h=(1,1,1). If the actual label-relevant deviations were confined to this shell (or any such single parity coset), with an even background and paired sign-symmetric normalized histories, pure odd-sector deviations cannot generate the needed scalar q-reset force gap by section 3. The same statement holds under the stronger actual conditional coupling criterion in section 2 even without noise removal. A mixed-parity packet or a failure of that sign-symmetry coupling is necessary in this scenario. Three-wave resonant sets p+q−r=0 are examples with no common flip; this exactly locates the symmetry way out, not a claim that the actual original critical family lives in one packet. This algebra is about the physical spatial translation group, distinct from the camera's reversal and drive-sign transformations.

## 5. Actual first-gate verdict

The new rank-free transport obstruction is now translation-quotiented, and an exact parity separation gives an explicit necessary low-history symmetry defect. The deterministic mean analogue is fully nonperturbative for controlled-history classes. The important physical unknown remains whether the ACTUAL original labeled nonzero low histories (including the extensive noncritical background and their high-noise correlations) satisfy any such small-defect bound. Emergent static Ising symmetry of just the few long-wave normalized coordinates would not establish that conditional statement. We therefore have not shown no-go, existence of the original critical family, or Gate D PASS. No extra integration, no confirmation opening, no collaborator action.
