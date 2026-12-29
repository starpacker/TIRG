# Actual fixed-charge interface defect: antisymmetric shell area and a low innovation representation

This is an exact further decomposition of the physical Fourier projection remainder in the low-power gain proof (original same-sign M1; no physical acquisitions). It separates the fixed physical UV edge from the movable analytic split edge. It does not prove a small physical covariance from rank alone.

Let P=P_H+P_L be the original real physical Fourier projector, S=P_H−P_L, M=P M_e P with e a fixed real nonzero Fourier mode. Let H=P_Hφ, L=P_Lφ, h=∫eH², l=∫eL², c=∫eLH. Set η=P_H(eL), B=P_L(eH), so c=〈η,H〉=〈B,L〉. Define the fixed-shift rotation J=(MS−SM)/2, skew in the physical Hilbert space. Then Jφ=(−η,B). Both η,B are supported only on the internal shell interface shifted by e. For the full original physical drift b=(b_H,b_L),

  ∇(h−l)=2 diag(M_HH,−M_LL) φ=(MS+SM)φ,
  **L(h−l)=2〈MSφ,b〉−2〈Jφ,b〉** (nonzero-charge trace zero).

The bulk term 2〈MSφ,b〉 uses the physical projected multiplication applied to H−L. For thermal cubic drift it is the full cancellation ∫e(H−L)φ³=∫e(H⁴+2LH³−2L³H−L⁴), except the *fixed physical UV edge* (1−P)e(H−L). The internal projection boundary term is precisely the real angular torque −2〈Jφ,b〉, including its actual active part. It is not an artificial norm loss.

## Exact interface torque identity in the actual filter

Because noises in H,L are orthogonal, the mixed observable c has no generator diffusion trace:
  Lc = 〈η,b_H〉+〈B,b_L〉.
Thus
  **〈Jφ,b〉=−Lc+2 B·b_L.**
Equivalently for F=h−2c (no need to reveal H),
  **LF = 2〈MSφ,b〉+α·b_L−4 B·b_L**, α=2P_L(eL).
This converts the internal high drift torque into the actual low drift and a mixed boundary observable, without dropping terms. F has low derivative ∇_L F=−2B, high derivative 2P_H(e(H−L)). Both derivative squared costs have actual stationary O(R) because ||e||∞≤√2 and E Z=O(R).

Under the true stationary full low-history filter π, let C_F=Covπ(F,b_L), δB=B−πB. The actual filter gain for F has direct derivative:
  G_F=C_F−4πB.
Exact stationary variance identity
  0=E Covπ(F,LF)+E Γ(F)−¼ E||G_F||².
Here α and πB are low-history known. Splitting the product B·b_L,
  E Covπ(F,LF)
  =2 E Covπ(F,〈MSφ,b〉)
   +E〈α−4πB,C_F〉
   −4 E Covπ(F,δB·b_L).
Rewrite C_F=G_F+4πB and complete the gain square:
  **¼ E||G_F−2(α−4πB)||²
      = EΓ(F)+2 E Covπ(F,〈MSφ,b〉)
        −4 E Covπ(F,δB·b_L)
        + E||α−4πB||²+4 E〈α−4πB,πB〉.**
All explicit gain shifts and the last pairing have absolute O(R) expectation by E||B||²≤2 E Z and π Jensen; the actual centered boundary product is unchanged. The effective full bulk is still physical-projected and includes kinetic/nonlinear terms. No assertion of its sign.

Expand the remaining centered product:
  Covπ(F,δB·b_L)
    =〈Covπ(F,B),πb_L〉 + Eπ[(F−πF)δB·(b_L−πb_L)].
The first is a boundary linear covariance with the actual predicted low drift; the second is a genuine third centered innovation coupling. This exact split identifies what an interface-specific conditional-moment theorem would need to control, instead of assuming small rank or commuting multiplication. Notice why a global δB norm estimate alone is insufficient: πb_L and the innovation may be large, and F differs from h by the actual boundary-linear c. In particular Varπ h cannot be bounded by Varπ F without a conditional bound for c. The physical UV edge (1−P)e(H−L) is not removed by this internal rotation; moving the analytical high split does not move that edge.

The previous fixed θ gain proof still applies directly to h and remains preferred when the boundary can be bounded there. This is a distinct exact alternative for the remaining interface torque; it must not be substituted for actual B camera conditioning or claimed as full high-pair variance / Gate D. No new physical simulations, no confirmation, no Phase04.
