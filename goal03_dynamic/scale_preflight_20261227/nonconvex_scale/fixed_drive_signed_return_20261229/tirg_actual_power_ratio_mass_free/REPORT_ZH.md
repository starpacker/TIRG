# Actual fixed-drive two-power angular ratio: common critical mass cancels exactly, radial feedback remains explicit

Original true M1 sharp Galerkin fixed physical g, D=1 engineering, real observed b,c quadratures (two each), powers S_b,S_c, W=S_b+S_c. Existing common kinetic mass decomposition
 LS_i=−μ_c(X) S_i+B_i(X), μ_c=2r+V (or any identical common scalar contribution; V=u Σ_H S). All other original drift, diffusion constant, hidden legs and actual feedback retained in B_i. In contrast to positive-killed expansion, μ_c may be negative or cancel at criticality. No assumption of its sign, no weak expansion or new physical observations.

## 1. Exact homogeneous ratio eliminates entire common radial mass

Define R_b=S_b/W on W>0 (zero set μ-null, finite-dimensional smooth full support), a bounded angular power ratio. True carré du champ (Γ=inner gradient at D=1):
 Γ(S_i,S_j)=2δ_ij S_i, Γ(S_b,W)=2 S_b, Γ(W,W)=2W.
Itô quotient:
 LR_b=(L S_b−R_b L W)/W−2Γ(S_b,W)/W²+2S_b Γ(W,W)/W³.
The last two terms cancel exactly; common μ_c also cancels identically. Thus
 **L R_b=(B_b−R_b(B_b+B_c))/W,**
 **Γ(R_b,R_b)=2R_b(1−R_b)/W, Γ(W,R_b)=0.**
This is genuine complete instantaneous low power-coordinate block, arbitrary actual hidden field. For any smooth F(W,R_b),
 L F=F_W[−μ_c W+B_b+B_c]+F_R[(B_b−R_b(B_b+B_c))/W]
     +2W F_WW+[2R_b(1−R_b)/W]F_RR.
Source μ_c appears only in total-power radial drift, not angular drift or cross diffusion. For any homogeneous degree-zero function of powers it cancels by Euler, independent of μ_c positivity. B_i themselves depend on actual full hidden state, so power coordinates NOT Markov. Orthogonal radial/angular martingale brackets do not imply independence of paths, especially after conditioning on actual detector movies.

Potential singular W→0: work first W≥ε and smooth localization; ratio bounded, |∇R|²≤C/W, for original four real coordinates fixed-R smooth density gives local integrability (p<2 for W^-p, tails paid). Prior actual score inverse moment bound for fixed m=4 gives E W^-1≤C R²; this does NOT give uniform relative low amplitude and higher derivatives require care, do not assume all inverse moments. No artificial regularization added to the experiment. General weak formulation through cutoff.

## 2. Explicit sum and difference active angular legs

For same actual +gβ convention, direct hidden sum contributions (288g,180g)Z_+ to LS_b,LS_c, visible diff (72g,−36g)Z_-:
 **L R_b|_+ =36g (8−13R_b) Z_+/W,**
 **L R_b|_- =36g (2−R_b) Z_-/W.**
Direct radial W coefficients respectively 468g Z_+,36g Z_-. Hidden sum angular row has a true zero at R_b=8/13, visible difference not on [0,1]. This is a physical ratio feedback rather than a generic high-shell norm. Other quartic/active legs, kinetic difference, diffusion drift and actual low feedback retained. No statement posterior ratio concentrates near 8/13.

## 3. Original measured signed power response is symmetric weight times angular difference

Exact pointwise relation for the two real nonnegative power readings (true or original noisy observed powers):
 S_b(0) S_c(h)−S_c(0)S_b(h)=W_0 W_h(R_b(0)−R_b(h)).
Thus F_bc(h) is the signed angular difference under a **time-reversal symmetric total-power weight**. No change of observed test or original detector. In fixed actual steady state W0 Wh is swap-invariant, and its expectation is the same under forward/reverse playback, so size-biased path law using this weight has the same forward/reverse likelihood ratio at the hidden path level (where W observable; if use noisy W then extended joint path law). Does not imply large/small observed arrow; weight can correlate with the angular difference.

The common bare mass r and high thermal mass are absent from direct angular generator even in critical mass-cancellation regime, so a promising alternate route is controlling true angular propagation jointly with symmetric radial weights, rather than expanding large separate −r and high killed terms. The unresolved actual issue is radial weighting/hidden low feedback: manipulating the bounded ratio alone does not bound the original F because W0Wh can correlate with true directional response. Under conditioned bridge Doob forward generator, added 2∇log F_+ dot∇R term explicitly remains, common radial μ_c still drops but filter messages not zero. This is exact structural reduction, not θ or Jp proof. No new integrations, Gate D unchanged.
