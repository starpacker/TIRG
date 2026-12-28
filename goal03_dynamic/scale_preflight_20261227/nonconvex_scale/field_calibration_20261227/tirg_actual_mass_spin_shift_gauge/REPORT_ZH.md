# Actual physical mixed mass–spin shift transformation and invariant response at fixed h

Original actual passive finite-u H=0, original exact Galerkin cutoff, local physical mass potential C_{−i}=½∫e_i φ², spin X_i (i≠0 camera charge), physical active tangent V, stationary centered score s, M=〈s,X0〉. p_h(V)=∂_g∂_η E X_i(h) with initial original steady ρ_g and switch +η C_{−i} potential at t=0. Original h=.004. Not a data acquisition or parameter recalibration; precise mathematical coordinate covariance.

## 1. Uniform-coordinate transform is not a null direction for mixed mass probe unless its source transformed too

Coordinate map Y=X+β g e0 leaves nonzero spin X_i and all nonzero-mode camera trajectories unchanged. It changes active tangent V→V+β∇H_shift, H_shift=∂₀U=rX0+(u/6)Q3; stationary score s→s+β s_shift, s_shift=H_shift/D, M→M+β by exact Gibbs IBP. For camera arrow without new potential probe this is previous exact null direction.

But local mass source in Y coordinates is **C_{−i}(Y)=C_{−i}(X)+β g X_{−i}(X)+O(g²)** (for i≠0 constant term zero). Therefore its switched perturbation adds a gp field potential perturbation in X coordinates. Define actual positive passive spin field step response
 Γ_i(h)=D^-1〈X_{−i},(I−P_h)X_i〉≥0
 (field drift +η∇X_{−i}; positive potential does opposite). At p_h mixed order, the added potential contributes −β Γ_i(h) exactly, original fixed h. The transformed initial steady law handled by coordinate map. Thus
 **p_h(V+β∇H_shift)=p_h(V)−β Γ_i(h)**,
 **p_h^inv(V):=p_h(V)+M(V) Γ_i(h) is invariant under this exact shift.**
This is not redefining physical p used in gate; it identifies a mathematical invariant part and the independently determined coordinate contribution. Actual physical calibration H' is not same as shift gradient unless local cubic part accompanies it. If one uses convenient proof gauge M=0, correct response is p_h^inv, not unaltered p_h in arbitrary physical mass convention. No hidden alteration of detector or physical parameter.

## 2. Exact actual passive field factor, numerical R3 finite frame

For X_i complex normalized real pair, E_i=〈X_{−i},A X_i〉=D, K_i^probe=〈A X_{−i},A X_i〉=D(K_i+r+u EZ/2) by true Fisher moment, translation. Previous spectral bound yields
 **h/[1+h(K_i+r+u EZ/2)] ≤ Γ_i(h) ≤ h.**
At actual R3 r=u=D=1, true EZ≤4.167795383 from exact BL; b K18, c K45. Thus Γ_b(h)>0.0036888, Γ_c(h)>0.0033547, both ≤0.004 (verify exact arithmetic). This bounds precisely the coordinate shift correction factor at the actual frame interval, no Gaussian or active input. It does not provide M or p_h^inv magnitude.

## 3. Exact short-time mixed curvature with cubic gradient and shift check

Extend previous active tangent V=a V_J+b Vλ+c Pφ²+H' e0. The extra local gradient has V_C,0=Z and ∇C_{−i}·∇V_C,i=2(Z−B_i) using B_i shifted-out mass from previous report. Therefore mean weak stationarity rM+(u/6)〈s,Q3〉=(−2a+b)E ZK+c EZ+H', and previous exact
 −p''(0)=(2a−b)EZK+2(b−a)K_i EZ+(2r−K_i)M−3H'
     +2a EU_i−b EW_i+(u/2)〈s,E_i〉−c EZ−2c E B_i.
Here E_i is spatial sharp edge, U_i,W_i,B_i same as previous report. Under shift β, c→c+βu/2, H'→H'+βr, M→M+β, score change +β s_shift. Gibbs IBP and i retained:
 〈s_shift,E_i〉=E∂₀ E_i=2 E B_i
because ∂₀ Q(e_iφ)=Q e_i=0, ∂₀ Q(e_-iφ²)=2Q(e_-iφ).
Edge changes cancel. Total change in −p''(0) is −β(K_i+r+u EZ/2), exactly β Γ_i''(0). And p'(0)=−M, Γ'_i(0)=1, so invariant p_h^inv has zero first time derivative. This algebra independently cross-checks signs and physically relevant cutoff corrections. No claim finite h Taylor remainder sufficient.

Unresolved: actual invariant mixed response p_h^inv and physical calibration M, field shift and local cubic source combination frozen independently, true b,c arrow bilinear coupling and relative critical scaling. This recovers exact finite-h gauge correction with rigorously nonzero passive field spin normalizer, but no Gate D pass. Zero new physical integration.

## 4. Same exact covariance for static limit, concrete static/frame mismatch

Whenever actual finite-R stationary response exists, let h→∞. Γ_i(∞)=Var(X_i)/D in complex neutral convention, so p_∞(V+β∇H_shift)=p_∞(V)−βΓ_i(∞). Hence not only p_h+MΓ_i(h) but also
 **p_h−p_∞+M[Γ_i(h)−Γ_i(∞)]**
is shift invariant. This is the appropriate frame/static comparison if discussing coordinate redundancy; independent physical p_∞ calibration alone is not p_h.

For original R3 positive mass, actual inverse Fisher and BL give 1/(K_i+c_+)≤Γ_i(∞)≤1/(K_i+1). Since Γ_i(h)≤.004, actual Γ_b(∞)−Γ_b(h)>.0434295 and Γ_c(∞)−Γ_c(h)>.0167969. Thus even the exactly understood translation correction differs by a substantial true amount between static and original one-frame protocols. No inference of the missing invariant p_h or Jp sign; these are rigorous physical normalization distinctions.

Independent audit also identifies exact distinction with *field-only* physical compensation: if V0 uncompensated score mean M0 and H' is adjusted by uniform drift alone to impose zero mean, χ0=Varμ(X0)/D>0 and H'=−M0/χ0. Linearity at weak order gives
 p_h^cal=p_h(V0)−M0 p_h(e0)/χ0,
 whereas p_h^inv=p_h(V0)+M0 Γ_i(h).
Difference uses actual field-only mixed response p_h(e0), not known Γ_i alone. Full shift includes cubic gradient (u/2)Pφ² as well as r e0. Thus independent physical field calibration cannot be silently replaced by coordinate gauge. No chosen arrow-based calibration; existing approved physical path unchanged.
