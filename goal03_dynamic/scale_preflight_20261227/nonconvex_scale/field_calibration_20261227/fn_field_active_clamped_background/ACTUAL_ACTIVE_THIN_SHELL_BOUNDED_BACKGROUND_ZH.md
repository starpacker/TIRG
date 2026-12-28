# 真物理薄高壳：固定有界低背景的实际 active clamped 四阶矩和同步比较

Pure mathematics, no physical sampling or changes of original model/camera/confirmation. Extends `fn_field_active_thin_shell_moments/ACTUAL_ACTIVE_THIN_SHELL_QUARTIC_AND_COUPLING_ZH.md`, same actual normalized physical V=R³, ũ=1/3,g̃=.02√3, K_phys≤9, high shell count n=N_H/V. Low background x fixed deterministic finite Fourier support |k|≤L0 independent R, ||x||∞≤M. H high thin annulus excludes bounded pure low sums (min high |k|>3L0), thus P_H x³=P_H|∇phys x|²=0, P_H A x=0. Ordinary Bernstein in finite low coordinates yields D1=||∇phys x||∞≤3√3 L0 M/R, D2=||Δphys x||∞≤27 L0² M/R². More generally assume these constants/zero projections explicitly. No assumption x drawn from active low marginal or actual conditional flux paid.

Actual clamped high drift
    b_H(y)=−A y−ũ P_H[(x+y)³−x³]/6+g̃ P_H(|∇phys y|²+2∇phys x·∇phys y),
A=K_phys+r̃ restricted safe c=min A>0, generator L=V^-1 Δ_y+b_H·D_y. The passive b0 at same fixed x is strong monotone c and its invariant μ_H|x is true interacting passive conditional Gibbs. Active clamped law stationary finite-R by actual coercive confining drift, positive ellipticity. It is NOT actual active conditional law of full system.

## 1. True radial moment with deterministic low background

Z=∫y², Q4=∫y⁴. Exact monotonic cubic increment
    y[(x+y)³−x³]=3(x+y/2)² y²+y⁴/4 ≥ y⁴/4.
Self active radial via IBP ≤(9|g̃|/2)√(Q4 Z); mixed active radial =−g̃∫ Δphys x y². Retain half of negative quartic radial coefficient ũ/24 =>
    〈y,b_H(y)〉≤−d0 Z−ũ Q4/48,
    d0=c−243 g̃²/ũ−|g̃|D2 = c−.8748−|g̃|D2.
The .8748 arises from using weaker cubic background monotonicity, not changing physical parameters. If uniform d0>0, actual clamped E Z≤n/d0 via LZ=2n+2〈y,bH〉. Finite-R all polynomial moments by quartic radial and usual cutoff; needed stationarity generator identities legitimate. Even if margin fails finite-R confining may persist but this uniform estimate doesn't apply.

## 2. Real Q4 generator preserves projected self quartic sign; cross terms priced

Let U3=P_H y³, C2=P_H|∇phys y|², Cxy=P_H(∇phys x·∇phys y), E1=P_H(x y²), E2=P_H(x² y). The exact generator is
    LQ4=12 n Z−4〈y³,Ay〉+4[−ũ/6||U3||²+〈U3,ℛ〉],
    ℛ=g̃ C2+2g̃ Cxy−(ũ/2)(E1+E2).
As previous true thin-shell kinetic lemma, 〈y³,Ay〉≥c4 Q4, c4=K*+r̃−C4√δ for shell radial width δ; genuine multiplier boundedness independent of R. Complete square ≤3/(2ũ)||ℛ||². Choose any ε>0 and use ||a+b||²≤(1+ε)||a||²+(1+1/ε)||b||². Self term C2 norm²≤729 Q4 via ordinary physical L4 Bernstein. Cross three-term bound from L2 orthogonal projection and bounds on x:
    ||2g̃ Cxy−(ũ/2)(E1+E2)||²
      ≤3[4g̃²·9 D1² Z+(ũ²/4)M² Q4+(ũ²/4)M⁴ Z].
Define explicit margins/costs
    d4 = c4−(1+ε) T4−(1+1/ε)(9ũ/8) M²,
    T4=729×3g̃²/(2ũ)=3.9366,
    b4=(1+1/ε)[(162 g̃²/ũ) D1²+(9ũ/8)M⁴].
Then LQ4≤−4 d4 Q4+(12n+4b4)Z. If uniform d4>0 (choose outer safe stiffness margin, sufficiently thin shell and small bounded M, ε fixed), actual clamped stationarity yields **E Q4 ≤ n(3n+b4)/(d0 d4)**. This is explicit deterministic sufficient condition, does not tune real physical parameters. D1²≲M²/R²≤.5(M⁴+R^-4), and for nonempty high shell n≥R^-3, so
    E Q4=O(n²+M⁴ n),
constants depend only on fixed margins, g̃,ũ,L0,ε not R,V. In particular M≤C√n gives O(n²), though weaker M≤O(n^1/4) also suffices asymptotically fourth size; we use M≤√n for small-background comparison. At g̃=0 identical calculation also gives bound for true passive conditional μ_H|x; no need assume passive zero mean with nonconstant x. Raw Q6 remains unproved (projected mixed quartic sign issue).

For nonconstant fixed x, translation invariance is broken; integrated spatial E Q4 is proved, not pointwise uniform E|y(z)|⁴. At constant x translation symmetry still gives equality. No derivative in x/parameter inferred.

## 3. True interacting passive same-background synchronized comparison

For y_A actual clamped active stationary and y_P true passive conditional Gibbs at same x, same Brownian and passive strong monotonicity c,
    d||δY||²/dt ≤−c||δY||²+c^-1||B_x(y_A)||²,
    B_x=g̃ P_H(|∇phys y_A|²+2∇phys x·∇phys y_A).
Finite-R stationary coupling by joint time-average (both marginals fixed stationary). L2 field bound
    ||B_x(y_A)||_{L2(ρ;H)} ≤|g̃|[27√E Q4 +6 D1√E Z].
Hence
    **||y_A−y_P||_{L2(ρ;space)} ≤ (|g̃|/c)[27√(n(3n+b4)/(d0 d4))+6 D1√(n/d0)]**
    =O(|g̃|[n+M²√n+M√n/R]).
When M≤C√n, RHS O(|g̃|n) uniformly, normalized integrated spatial L2 difference relative natural √n is O(|g̃|√n). For spatially averaged low-degree products (including finite shifts), quadratic differences O(|g̃| n^1.5), cubic differences O(|g̃| n²) by same Hölder as zero background, using actual integrated L4 bounds of both marginals and integrated L2 coupling. Nonconstant x cannot replace spatial averages by individual pointwise bounds. If x constant, valid translation-invariant joint coupling (average translations), pointwise interpretation then permitted. This is a true clamped-to-passive comparison at fixed x, not derivative of stationary law w.r.t x nor true conditional comparison at random low variables.

## 4. Remaining actual physical conditional debt

The full active conditional rho_H|L need not be invariant under this clamped high dynamics: its stationary equation contains true low probability current divergence, and derivative in low background additionally conditional score responses. Current estimates do not control that signed low flux, nor weighted active conditional Fisher criterion in ACTUAL_ACTIVE_HIGH_CLAMPED_COERCIVITY_ZH.md. They do give uniform true clamped finite low-background fourth-moment and weak-drive spatial comparison under explicit high stiffness and small M; no Gaussian substitution. Gate D, actual fixed-h Jp and critical uniform proof remain unpaid. No new physics acquisition.
