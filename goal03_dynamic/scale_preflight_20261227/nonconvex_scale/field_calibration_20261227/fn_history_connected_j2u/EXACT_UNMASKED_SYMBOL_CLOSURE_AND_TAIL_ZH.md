# Exact unmasked high symbol closure：完整 connected J²u 的首项逐指数验证与严格 paired bulk tail

数学-only，supplement `FULL_CONNECTED_GAUSSIAN_J2U_FIXED_H_ZH.md`。同一 Gaussian normal-ordered positive-mass weak coefficient, original h=.004, no physical samples. This verifies complete unmasked free-loop asymptotic directly from exact causal cut integral, not numerical fit or quasistatic model. At r=2.974 and exact rational matched decimal r=2.9078145815721927; full mask effects separate.

## 1. Exact fast–slow cut convolution expansion

On each enumerated connected graph (412 canonical), fixed routing p=N n, |n|=1, t=1/N. Every edge momentum affine s p+a with s∈{−1,0,1}, fixed integer a. K_edge=A/t²+B(n)/t+C; q add r to C. A=9s², B(n)=18 s n·a, C=9|a|² (+r). Cut rate λ is sum of these q over crossing edges. Low rate A=0⇒B=0 positive constant. Fast A>0, normalized rate ĥλ=A+B t+C t². Vertex factors and covariance/pre-gap integrals are rational prefactors in t; extract each high power t±².

For after-observation gap convolution I(λ_1,…,λ_m;h), group fast and slow rates (kernel symmetric). If slow present, write I=(F_fast*G_slow)(h). For all fast rates positive, exact moments

    M0=∫F_fast=∏ λ_i^-1,
    M1=∫s F_fast=M0 Σ λ_i^-1,
    M2=∫s² F_fast=M0[(Σ λ_i^-1)²+Σ λ_i^-2].

(No fast ⇒ identity convolution; M0=1,M1=M2=0.) Expand G(h−s) through first derivative on [0,h], extend fast moments to∞. Exact error bound

    |I − M0 G(h) + M1 G′(h)|
       ≤ [½ sup_[0,h]|G″|+|G(h)|/h²+|G′(h)|/h] M2,

using Markov tails ∫_{s>h}F≤M2/h², ∫_{s>h}sF≤M2/h. With fast λ∼t^-2, M2/M0=O(t⁴). Each signed time pattern prefactor after including M0 has even power e≥0 (asserted in exact enumeration); hence error O(t⁴) or smaller. If all after cuts fast, exp bound h^{m−1}e^{-c h/t²}/(m−1)! with at worst t^-4 two J factors, also O(t⁴) by e^-z≤4!/z⁴. In current exact patterns all-fast count0 (last gap to external root necessarily slow), retained as safe formula. This directly handles fixed h observation discontinuities because all time ordering sectors already partitioned; no pathwise low derivative assumption.

## 2. Exact symbolic t^0,t^1,t² closure, ALL directions

For high affine polynomial, expand normalized rational factor through t² exactly:

    (A+B t+C t²)^−1 = A^-1 −(B/A²)t+(B²/A³−C/A²)t²+O(t³).

Low constants exact. For each time pattern multiply series of two J vertices, covariance and pre-gap inverse rates, plus fast M0; if leading e=0 add t² coefficient −G′(h) Σ_fast A^-1 × leading prefactor. e=2 only leading; e≥4 no coefficient through t². All slow kernels G(h) represented exactly in finite rational linear combinations of exp(−λ h) via convolution divided difference; G′=I_{m−1}−λ_m G (m=1 derivative elementary). No evaluation/cancellation numerical exponentials at this step.

`symbolic_leading.py` computes exact coefficient dictionaries (key=slow rate rational λ, value rational multiplying exp(−λ h)), compare to same causal tree exact mixed M=[Jε]F(A°,D2°), D2=−:φ²:/2. For each of six rational unit directions e1,e2,e3,(3/5,4/5,0),(3/5,0,4/5),(0,3/5,4/5), and EACH of the two masses, exact result:

    t^0 dictionary = empty,
    t^1 dictionary = empty,
    t² dictionary − (−4M/9) dictionary = empty.

Pattern counts e=0:144, e=2:1196, e=4:1684, e=6:948,e=8:248. The t0 coefficient independent n; t1 is linear in n, so e_i checks suffice. Each t² coefficient (for each independent exp symbol) is constant+real quadratic polynomial in n (B linear, C fixed; no linear term, first memory correction direction independent). If q(n)=A0+Σ A_i n_i²+Σ_{i<j} B_ij n_i n_j vanishes at all e_i, A_i=−A0, diagonal+constant vanish on unit sphere. At rational mixed direction in each coordinate plane remaining term = B_ij×12/25, forcing B_ij=0. Hence exact symbolic checks certify ALL unit directions, not interpolation fit of final function. No need algebraic independence of exponentials because coefficient equality verified individually. Files `SYMBOLIC_LEADING_r2974.json`, `SYMBOLIC_LEADING_rMATCH.json` preserve exact target coefficients and all zero residual dictionaries.

Therefore complete unmasked free-p sum has expansion

    F(N n)= (−4 M)/(9 N²) + t³ odd-direction term + O(t⁴).

Leading local c0 sum exactly coefficient predicted; all other leading reversible/drift/noise pieces cancel in full graph algebra. This checks arbitrary code-selected routing, not just physical pair grouping.

## 3. Uniform paired remainder with explicit rational constant

Choose δ>0 so for all high edge/cut rates |B(n)|δ+|C|δ²≤A/2 universally |n|=1 (use |B|≤18 |s| Σ|a_i|, positive C). Then normalized fast rates nonzero on complex |t|≤δ, inverse ≤2/A. Every normalized rational prefactor times slow G and first M1 correction analytic with explicit sup M_b (bound numerator by A+|B|δ+Cδ², denominator ≥A/2, exact low constants). e even. For real |t|≤δ/2, pair t↔−t (equiv n↔−n) cancels all odd Taylor terms. Cauchy geometric tail after degree2 bound:

    e=0: ≤2 M_b t⁴/δ⁴,
    e=2: ≤2 M_b t⁴/δ²,
    e≥4: ≤M_b t⁴  (δ≤1).

Fast-convolution remainder from §1 has M2/M0≤t⁴[(Σ2/A)^2+Σ(2/A)^2], times rational bound for slow G0,G′,G″; e≥0. Slow convolution G_m≤h^(m−1)/(m−1)!; derivative recurrence gives sup |G′|≤G_{m−1} bound+λmax G_m (G0=0 for m=1), |G″|≤G_{m−2}+2λmax G_{m−1}+λmax²G_m (terms with index<1 omitted). All constants explicit rational. Sum absolute pattern bounds (graph and signed multiplicities known). `tail_price.py` does this without assumptions on cancellations beyond exact t0..2 symbolic closure. It chooses conservative δ=A/[4(|B|+C)] min and records rational C4 with

    |(F(p)+F(−p))/2 − (−4M)/K_p| ≤ C4/|p|⁴,  |p|≥2/δ.

For r=2.974, δ=450/42887, 2/δ≈190.61, exact C4≈1408.93615650 (analytic959.9149 + convolution449.0212). The crude bound is rigorous but enormous compared to observed N64 errors; no numerical sign of infinite bulk limit follows. Tail over |p|>R: max coordinate j>R/√3, cubic shell count 24j²+2, |p|≥j. For R≥4, floor(R/√3)≥R/4; sum ≤104 C4/R (~146529.36/R at r2.974). Matched mass exact analogous ledger. Hence **absolute paired unmasked bulk remainder summable, rigorous O(1/R) tail**, no log needed with exact time-cut partition. Finite exact N8..64 diagnostics from previous report compatible. This is a mathematically certified asymptotic bound, not tight enough to infer sign of limiting finite residual.

## 4. Mask boundary and physical scope

The actual retained loop sum has different masks D_R(S) for each graph. Our unmasked finite-p proof does not identify masked q^0 surface by itself. Prior exact grouped physical routing d9b9a4f cancels diagonal self-energy reversible mass with all stationary+gap placements, then prices leading K^-1 surface via actual multi-shift perimeter. That theorem gives weighted outer limit, but lattice discrepancy only o(1) after weighting, not O(1/R). Thus paired **unmasked bulk** rate is O(1/R), full masked residual convergence requires combine routing-consistent q^0 cancellation and proven surface limit (o(1) extra), cannot assert uniform full O(1/R) rate. Fixed finite subtraction S_R^0 vs Σ1/K differ absolutely summable per-p O(K^-2), no leading ambiguity. Existing finite R3–8 full residual positive in all schemes; limiting sign not certified by coarse tail price. No actual u=1, fixed-drive, critical or Gate D claim. No physical samples.
