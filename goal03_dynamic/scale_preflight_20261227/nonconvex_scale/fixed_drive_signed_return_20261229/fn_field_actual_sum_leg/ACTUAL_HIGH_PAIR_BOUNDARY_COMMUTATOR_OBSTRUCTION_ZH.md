# Actual low² quartic tensor: boundary commutator vs bulk conditional covariance

Original M1, fixed physical sign, real normalized Fourier Hilbert space, true same-sign full low-history filter π. Let P=P_H high shell, Q=1−P on ambient Fourier L², f=φ_L²≥0, e=e_i fixed real nonzero-charge multiplication. A=(u/2)P M_f P, M=P M_e P. No active conditional Gibbs, no new physical sampling.

## 1. Exact boundary rank is genuine but is the wrong algebraic tensor

Multiplications commute in ambient space, so
  [A,M]=(u/2)(P M_e Q M_f P−P M_f Q M_e P).
For fixed e with finite shifts ±q, Q M_e P receives only shell boundary input modes within |q| of either inner or outer radius (on the original lattice); rank O(R²) by a fixed width annulus and unit-cube volume bound. Thus rank [A,M]≤2 rank(Q M_e P)=O(R²). This does not bound its operator norm, nor actual conditional energy on its domain/range without a true measured covariance estimate. In particular f has many possible shifts, so the output of second term can spread far from the boundary. The exact formula holds even when f has Fourier support outside the original cutoff, using the ambient Q.

The selected tensor drift is anti-commutator instead:
  A M+M A=u P M_{ef}P−(u/2)(P M_e Q M_f P+P M_f Q M_e P).
For h=Y^T M Y and conditional centered δY² tensor, quartic contribution to Cov_π(h,Lh) is −Cov_π(h,Y^T(AM+MA)Y). Thus even if the two boundary operators vanish, the required bulk price is −u Cov_π(∫e y²,∫ef y²); a small anti-symmetric commutator cannot determine its sign. Scalar f=Z_L works because then this is exactly −u Z_L Var(h), as already paid.

## 2. Exact Fourier-compatible counterexample even with zero boundary action

This is an algebraic conditional-law fixture, NOT a claim that the true filter equals this distribution. Choose q fixed low, φ_L=1+cos(q·r), e=cos(q·r) (normalizing e by √2 multiplies the final covariance by 2). Pick high carrier p with p noncollinear with q, and all ±p+m q, |m|≤4, in the shell interior. Such a fixed-charge deep carrier exists for broad shells and many thin shells; one explicit instance p=(0,m,0), q=(1,0,0) with inner radius<m and outer radius>√(m²+16). Let
  y_a=√2 cos(p·r)(1+a cos(q·r)).
No P/Q boundary loss applies to y_a under single e, f, or sequential products; hence both boundary terms and [A,M] annihilate y_a. Exact volume average using independent torus phases and <cos²>=1/2 gives
  h_a=∫e y_a²=a,
More explicitly, expansion of z(1+z)²(1+az)² with z=cos(q·r) yields the even terms (2+2a) z²+(2a+2a²) z⁴. Hence k_a=1+a+3(a+a²)/4. At a=1/4, k=95/64; at a=1/2, k=33/16.
Consider conditional law with equal weights on x=√(7/4)y_{1/4} and y=y_{1/2}, or their independent ± signs (same squares). Then h_x=7/16<1/2=h_y, k_x=665/256>33/16=k_y, and
  Cov_π(h,k)=(h_x−h_y)(k_x−k_y)/4=−137/16384 <0.
Therefore −u Cov_π(h,k)=+137u/16384 >0 even when both boundary operators vanish on support. The conditional force can increase fixed-charge variance in a completely commuting bulk despite the genuine PSD full-tensor dissipation. This does not prove a failure of actual same-sign filter, only excludes an algebraic sign deduction from multiplication commutation, projector rank, and A≥0 alone.

## 3. A concrete bulk sign condition, not the commutator

Given same-sign actual π at fixed low history, C(r,r')=Cov_π(y_H²(r), y_H²(r')), symmetric PSD as integral operator (not necessarily nonnegative pointwise). In boundary-free bulk exact
  Cov_π(h,k)=∫∫e(r)e(r')[(f(r)+f(r'))/2] C(r,r')dr dr'
            =Var_π(∫e |φ_L| y_H²)
              +(1/2)∫∫ e(r)e(r') (|φ_L(r)|−|φ_L(r')|)² C(r,r')dr dr'.
Thus a genuinely nonnegative conditional weighted power variance can be paid and the remaining bulk term is a spatial increment of low amplitude times true conditional intensity covariance. A sufficient one-sided negative-part price is e.g. expected absolute integral
  ∫∫|e(r)e(r')| |φ_L(r)−φ_L(r')|² |C(r,r')| dr dr'
  times u = O(R)
(or an absorbable fraction of κ_eff E Var(h)).
Need add true boundary covariance from the two projected product terms above; rank alone not enough. This criterion does not require sign of C pointwise or fake passive high mixing. If actual conditional intensity correlations localize in space at scale R^-1 while retained low background is slow in an appropriate weighted sense, increments may pay this. But true high Y may have low beat envelope (as fixture), and actual full low complement is not a slow field. Neither necessary localization nor weighted smallness has been established.

## 4. Adapted BSDE consequence

If projected A_s commutes with M_i at every time, pathwise Φ(t,s) commutes with M_i and Mtilde=M_i Φ^TΦ, still random with future low dependence. Optional projection of Mtilde remains legitimate (see previous report), but its martingale term is not removed by boundary commutation. Even spatially scalar random A_s produces such variation when using terminal backward test; fixed h scalar covariance direct approach avoids it exactly. Nonconstant f leaves conditional adaptation fees and bulk weighted covariance, even if projected commutator were identically zero. No Gate D proof or physical acquisitions.
