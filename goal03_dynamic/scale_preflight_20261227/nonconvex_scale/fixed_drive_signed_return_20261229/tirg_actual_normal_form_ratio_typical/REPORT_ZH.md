# Collaborator normal-form total power is positive and comparable on exponentially typical actual states; exact angular imbalance generator

Use original actual R≥4 sharp M1, same fixed physical sign σg, u=R/3, g²=.0012/R, engineering D=1 diffusion. From collaborator Sylvester normal form X=(D,W), U=W+4σg ZΣ, D=Sb−Sc,W=Sb+Sc. True LD=−(63+μ)D+27U+RD, LU=27D−(63+μ)U+RU with RU=RW+4σgRΣ−2σg μ ZΣ actual. U is analytic full-state coordinate; not measured by original detector, could be signed. Here prove its positivity/comparability with W on actual exponentially typical states given actual high-shell bare envelope r≥−R². Then derive exact ratio generator retaining mass mismatch and coordinate Jacobian.

## 1. Explicit actual global radial concentration suffices for fixed normal-form sign
Let Ztot=||φ||² real orthonormal total field (each complex pair contributes 2 Si). Actual generator:
 L Ztot=−2||√Kφ||²−2r Ztot−(u/3)∫φ⁴+2σg〈φ,β〉+2N.
True active inequality |2g〈φ,β〉|≤3|g|R||√Kφ|| (∫φ⁴)^1/2 ≤||√Kφ||²+(9g²R²/4)∫φ⁴. Ratio of this loss to u/3 is .0243, so discard remaining negative kinetic and use ∫φ⁴≥Ztot². N≤(2R+1)^3≤27R³. With r≥−R²,
  L Ztot ≤54R³+2R² Ztot−.1R Ztot².
Set z=Ztot/R, Γ(z,z)=4z/R, a=.01. Then
  L exp(a R³ z) ≤ a R⁵[54+(2+4a)z−.1z²] exp(aR³ z).
For z≥40 bracket≤−24.4<−1, and bounded above by 65 for z≤40. At fixed box true quartic tail ensures exponential test/integrations legitimate via localization. Stationarity gives
  **Pρ(z≥z0) ≤65 exp(−.01 R³(z0−40)) for z0≥40**
(either sign; constants intentionally conservative). No assumption of low mode equipartition; bare r envelope explicit.

By exact complex power bounds,
 |4σg ZΣ| ≤ 4|g|√(Sb Sc)(√S_k+√S_e)
             ≤2|g| W √[2(S_k+S_e)]≤2|g|W√Ztot.
Therefore |U−W|>W/2 implies Ztot>1/(16g²)=625R/12=52.0833R, and
  **Pρ(U not in [W/2,3W/2]) ≤65 exp(−(29/240)R³).**
Zero W is a null state. The exponent 29/240=.120833... is exact lower using conservative drift. Similarly U≤0 requires Ztot≥1/(4g²)=625R/3. Thus normal-form U can be used as positively comparable analytic total-power weight on exponentially typical actual states, with explicit exceptional tail. This does NOT prove U/W−1=o(1) (needs actual low amplitudes), nor uniform inverse moments near the rare U=0 surface. Any actual weighted ratio proof should smoothly truncate to comparable region, with true errors paid; bounded test exceptional probability exponential, unbounded polynomial tests need true moments by Hölder. Relative p_BJ_B tail negligibility if their finite-power lower proved.

## 2. Exact actual angular generator of D/U
On U≠0 define a'=D/U. Because both Z± involve one b and one c amplitude, Γ(D,ZΣ)=0 and Γ(W,ZΣ)=2 ZΣ. Thus
  Γ(D,U)=2D, Γ(U,U)=2W+16σg ZΣ+16g² Γ(ZΣ,ZΣ).
Use true quotient chain rule (not assuming low coordinates Markov):
  L a' = (LD−a' LU)/U +2(a' Γ(U,U)−Γ(D,U))/U².
Then exact
  **L a'=27(1−a'²)+(RD−a' RU)/U
       +a'[16σg ZΣ+32g² Γ(ZΣ,ZΣ)]/U².**
The stochastic scalar common mass cancels pointwise. Both direct bare active driving legs already removed from shifted-coordinate equations, no naked SbSc. Remaining true mass mismatch resides in a' RU via −2σg μ ZΣ; extra diffusion quotient terms explicit (vanish with g). The phase-space Jacobian is not silently omitted. On comparable typical region U≥W/2, |a'|≤2; local norm/negative-power fees still actual W and hidden Z. No global SDE closure on a'.

The exact original measured response is F_bc=½ E[U0 Uh(a'_0−a'_h)]−2σg C_{D,ZΣ}(h) with safe interpretation via polynomial identity even at rare U zeros. Thus one can now use the true angular/well-signed-weight bridge on an exponentially typical normal-form coordinate and retain **explicit original observation correction**. This synthesizes collaborator bare direction kernel, true mass removal and true tail control; actual critical weighted angular covariance and residual terms remain unpaid and do not imply uniform p_BJ_B. No new data, Gate D unchanged.
