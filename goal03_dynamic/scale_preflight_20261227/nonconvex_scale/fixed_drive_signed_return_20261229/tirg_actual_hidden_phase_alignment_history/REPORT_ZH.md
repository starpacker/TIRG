# Actual marked hidden sum phase: eighth-degree static silence, lower-order movie part necessarily uses time-history increments

This refines the root/agent marked hidden phase alignment for original B visible e,b,c=e+b and hidden k=b+c. Actual stationary sign mixture, original fixed drive and original five-frame movie. Collaborator normal form removes the parallel visible product and leaves Im(X_k overline(X_b X_c)) times actual phase area/noise scores. Here identify exact charge and parity restrictions on the *marked conditional phase itself*, not its whole reached weighted covariance. All Taylor regularity below fixed R; conditional smoothness and tails as in actual finite-R stationary/transition density proofs, higher derivatives require corresponding domination. No uniform coefficient claim.

## 1. Static sign-marked hidden imaginary triangle has no leading degree4 or degree6 response
Set x=(X_e,X_b,X_c) noise-free visible at one frame, d=true stationary full-state sign posterior. Define
  a_k(x)=E_s[d X_k|x]=E[s X_k|x].
This is even in x by sign exchange and global inversion, charge k=e+2b, conjugation equivariant under spatial reflection, so allowed Taylor coefficients are real. Let P=X_b X_c, T_−=X_e X_b barX_c (visible complex triangle). Enumerate all even-degree visible charged monomials of target k using independent e,b basis.

Degree2: only P.
Degree4: only P S_e, P S_b, P S_c.
Degree6: six aligned P S_i S_j (i≤j), and exactly two nonaligned monomials
  barX_b barX_e² X_c³, and barX_c X_b³ X_e².
Thus for fixed-R C^8 conditional domination (or use Taylor up to the available order with little-o remainder),
  a_k(x)=P [a_R+Σ_i a_{Ri} S_i+Σ_{i≤j} a_{Rij}S_iS_j]
         +β_R barX_b barX_e² X_c³+γ_R barX_c X_b³ X_e²+O_R(||x||⁸)
with real coefficients. All factors P times real amplitude polynomials align in phase. Multiplying by barP and taking imaginary part gives
  **E_s[d I_+|x]=Im(a_k(x)barP)
      =(γ_R S_b−β_R S_c) Im(T_−²)+O_R(||x||¹⁰).**
In particular degree4 and degree6 components vanish exactly; first possible phase-unaligned static marked imaginary contribution is degree8. With only C4 Taylor, the rigorous conclusion already removes degrees4/6 with corresponding little-o remainder; no claim of higher derivatives without verification. This is stronger than simply degree2 alignment; not true for *unmarked* hidden single mode (odd cubic) or arbitrary extra hidden marks.

## 2. Full original five-frame marked expectation and time-increment debt
Define noise-free whole B movie x⃗=(x_0,...,x_4), all visible e,b,c. At real central frame j=2 let
 a_{s,k}(x⃗)=E[s X_{k,2}|x⃗], a_{sε,k}(x⃗)=E[s ε X_{k,2}|x⃗]
under original stationary both signs and both playback labels. These real conditionals have even field parity, charge k, conjugation symmetry. On a movie diagonal x⃗=(x,...,x), the functions reduce to functions of x with same spatial/parity invariants (NOT the same as single-frame conditional expectation). The s mark is time-even on reversing movie about center; sε mark time-odd, so **a_{sε,k}(diag x)=0 exactly**.

Degree2 terms of a in full movie can now be X_{b,r}X_{c,t} for any frame r,t, with real coefficients. Degree4 terms likewise have the same charged multisets as static but distributed among frames. Setting all frames equal makes the s marked phase align through degree4; at degree6 only the same two phase-unaligned multisets survive diagonal. Off diagonal any leading degree2 term differs from parallel central P by an exact temporal increment:
  X_{b,r}X_{c,t}−X_{b,2}X_{c,2}
      =(X_{b,r}−X_{b,2})X_{c,t}+X_{b,2}(X_{c,t}−X_{c,2}).
Similarly for higher aligned products by telescoping factors. For fixed-R smooth conditional movie density with derivative domination near origin, ∇a=O_R(||x⃗||) by evenness and no constant; mean value on a small bounded ball then
  **|Im[a_{s,k}(x⃗) overline(X_{b,2}X_{c,2})]|
    ≤ C_R ||x⃗||³ ||x⃗−diag(x_2)|| + C_R ||x_2||⁸**
(with C^6 or better for the octic bound; lower regularity yields the corresponding Taylor little-o), whereas
  **|Im[a_{sε,k}(x⃗) overline(X_{b,2}X_{c,2})]|
    ≤ C_R ||x⃗||³ ||x⃗−diag(x_2)||.**
These are local conditional physical identities; no assumption that actual movie amplitudes or temporal increments are uniformly small in supposed critical normalization. The actual observed movie follows from independent original Gaussian smoothing of these marked moments; no extra frame observed.

## 3. Precise remaining scope
The direct phase area mechanism cannot draw its marked hidden imaginary signal from a static degree4 or degree6 term on the visible diagonal. Lower-order full-window terms require genuine temporal increments or phase history. However conditional products with history marks can alter the conditional Taylor sector; do not replace a joint conditional phase-area × hidden mark by product of marginals. This is not yet a bound at original h=.004, and C_R, normalized temporal increments and actual detector weighted tails remain unproved. Could be useful to combine with prior double increment time cancellation and exact physical phase torque Ward; maintain sign-weighted, time-even/odd and unmarked distinctions. No physical acquisition, Gate D unchanged.
