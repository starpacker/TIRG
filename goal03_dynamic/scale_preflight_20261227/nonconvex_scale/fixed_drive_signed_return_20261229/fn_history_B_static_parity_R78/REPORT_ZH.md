# New actual B drive-parity positivity at R7 and R8, validated nonradial quartic tail transport

No new physical integration. Extends prior qualitative actual finite-R R3–6 p_B>0 to **R7 and R8** where pure highest-c ray is no longer invariant (3c retained). Original true finite-drive stationary quartic tail theorem and exact marginal Laplace expansion used without change. B modes a=(1,0,0),b=(1,1,0),c=(2,1,0)=a+b (equivalent to current geometry by cubic swap). Original H=0 true ±g sign partners. This is finite-R mathematical certificate, not uniform finite-power lower, not Gate D.

## 1. Exact full hidden quartic minimizer on constrained pure c visible ray

Let E_k=√2 cos(k·r), E_0=1. At visible e=E_c with a,b zero, unique hidden minimizer of U4=u∫φ⁴/24 is invariant under all spatial translations preserving c phase (primitive c ⇒ only integer c harmonics), spatial inversion (cosines), and global field inversion times half-period c translation (odd harmonics). Thus for R7/8 only E_c and E_{3c} possible; other hidden modes zero. Write x*=E_c+z0 E_{3c}. Exact quartic
 ∫(E_c+z E_{3c})⁴=3/2+2z+6z²+3z⁴/2
so z0 unique real root 1+6z+3z³=0 (strict convex), bracket [−.164443263275,−.164443263274]. This is actual full constrained minimizer by uniqueness and symmetries, not ansatz selected for sign.

Base quartic gradient flow from x* remains span E_c,E_{3c}: products of odd c harmonics only odd harmonics, 5c outside R7/8. Let φ(t)=x(t)(E_c+z(t)E_{3c}), x(0)=1. Rescale mathematical ODE clock τ=∫₀ᵗ u x(s)² ds (not observation clock). Exact amplitudes:
 z'=−(1/12+z/4−z²/4−z³/4),
 x'=−α(z)x, α(z)=1/4+z/4+z²/2≥7/32.
True z stays interval [−.28,−.16] by endpoint signs, derivative of z RHS ≤−.3 there (convex derivative max at endpoint). Flow tends root≈−.277648 but no need this numeric root.

## 2. Effective marginal χ3 Hessian through true nonradial transport

Previous exact tail transport G·∇χ3=B2·G, G=∇U4, B2=g P 9|∇_Fourier φ|². Along actual deterministic quartic gradient flow,
 χ3(X)=∫₀∞ B2(Φ_t(X))·G(Φ_t(X)) dt.
This is mathematical transport integral, no physical simulation. It scales linearly in g and is independent of u (clock). Set u=g=1 in certificate; multiply final Hessian by physical g of each box.

Let J_a,J_b actual hidden minimizer graph tangents at x*, obtained by full quartic Hess H graph equation H_hh J_h+H_ho J_o=0. Initial mixed second derivative W_ab(0)=−H_hh^-1 D²G_H(J_a,J_b), includes graph curvature (critical not omitting it). For first and mixed second variational flows (derivatives w.r.t independent visible a,b perturbations, not directions of base clock), in original t:
 dU/dt=−H(φ(t))U, dV/dt=−H(φ(t))V,
 dW/dt=−H(φ(t))W−D²G(φ(t))[U,V].
Base τ mapping depends only fixed base trajectory; legitimate change of integration variable **after** differentiating flow, not differentiating with varying clock. Let Y=x W. Project only relevant exact blocks:
 - U and V cos blocks shifted by even multiples c because φ² support even c harmonics (spatial inversion decouples sines).
 - F'(φ), for F=B2·G, has support even c harmonics: base G odd c, B2 even c, DB2 changes charge by odd c and H by even c. Thus only this block of W needed in mixed integrand; other W blocks decouple under H and cannot affect answer.
 - Even block at R7/8 is {0,2c}, entirely hidden. Exact initial graph curvature projected there uses no omitted same-block modes.
Blocks are explicitly listed in NOMINAL_R78.json; H,A/B/Z, F1=F'|Z, F2=F''|A×B, tensor T=D²G|Z×A×B polynomial coefficients exported from exact normalized Fourier convolution (sympy rational/sqrt2). All cutoff masks original. F derivatives computed by product rule
 F'(U)=DB(U)·G+B·HU,
 F''(U,V)=D²B(U,V)·G+DB(U)·HV+DB(V)·HU+B·D²G(U,V).
In τ the exact finite polynomial system is
 U'=−H_A(z)U, V'=−H_B(z)V,
 Y'=−(H_Z(z)+α(z)I)Y−T(z)[U,V],
 I'=x [F2(z)(U,V)+F1(z)·Y],
 with I(0)=0; U0,J_a; V0,J_b; Y0 projected W_ab(0).
The target I(∞)=D²_ab(χ3∘quartic minimizer)(pure c visible ray), both graph terms already included. Differentiation under integral justified by fixed finite-R quartic contraction/degree derivative bounds of prior tail theorem (||Φ_t||=O(t^-1/2), ||DΦ_t||≤1, ||D²Φ_t||=O(t^1/2) imply integrable second derivative of degree-five F).

## 3. Rigorous validation without physical dynamics

Nominal scipy DOP853 only proposes Hermite nodes of this deterministic polynomial ODE; it is NOT the proof. certify.py validates proposed rational piecewise cubic Hermite approximations over τ∈[0,80], step 1/50. Every node and derivative proposal rounded to exact decimal rational 1e−13, stored HERMITE_R7/8.npz integer arrays. Independent integer interval arithmetic at denominator 10^18 encloses all polynomial coefficients, with sqrt2 interval via exact integer isqrt; interval add/multiply outward using floor/ceil. For each segment, exact cubic Hermite coefficients (variable s∈[0,1]) define continuous approximation, then evaluate polynomial ODE residual coefficient-by-coefficient by interval convolution and sum absolute coefficient maxima (valid uniform for s∈[0,1]). Exact per-component residual ceilings and approximate state sup bounds in CERTIFIED_R78.json. No appeal to numerical solver error estimate. --replay validates stored nodes without generating new approximations.

True triangular stability gives global error:
 α≥7/32, z vector field slope ≤−.3.
 H(z)≥.72² H(0): φ(z)=√2 cosθ[1+z(4cos²θ−3)], bracket≥.72. Script verifies exact positive leading principal minors of H(0)−.08I on every A/B/Z block, hence H(z)≥.04 I. True U,V norm≤initial norms≤2. Initial graph tangent defects verified from exact z0 rational bracket, linear graph residuals divided by .04; Y0 graph second derivative residual likewise with certified initial tangent errors. Initial x=1,I=0 exact, z bracket exact.

For uniform residual sizes r_z,r_x,r_U,r_V,r_Y,r_I (Euclidean bound by sum component residuals) and polynomial coefficient Lipschitz bounds L on compact z interval (certified interval Horner), use triangular contraction:
 e_z≤e_z0+r_z/.3,
 e_U≤e_U0+(r_U+L_HA Uhat_max e_z)/.04, analog V,
 e_Y≤e_Y0+[r_Y+(L_HZ+L_α)Yhat_max e_z+L_T Uhat_max Vhat_max e_z+||T|| (2 e_U+Uhat_max e_V)]/(7/32+.04).
Integrated x error ≤[80 r_x+L_α e_z∫|xhat|]/(7/32). Integral I error from residual plus this x error times approximate polynomial G=F2(U,V)+F1Y bound and actual ∫x≤32/7 times triangular G-difference bound. All constants and calculations exact rational in script; no exponential global generic Lipschitz growth. Tail beyond 80: x≤e^{−(7/32)τ}, U,V≤2, Y≤||Y0||+4||T||/(7/32+.04); thus absolute tail ≤e^{−(7/32)80}(4||F2||+||F1||Ybound)/(7/32), exponential upper by exact reciprocal of positive 79th-order Taylor sum. Every final sign interval verified as rational strictly excluding zero. Duhamel stability arguments are true for exact polynomial ODE; no finite-R physical dynamics simulation.

## 4. Strict new R7/8 signs

|R|nominal integral (unit g)|certified integration error upper|tail upper|strict enclosing interval (rounded outward)|
|---|---:|---:|---:|---:|
|7|45.2330700238743|0.964259|0.001017|[44.26779,46.19835]|
|8|−19.6969311682724|1.338029|0.001341|[−21.03631,−18.35756]|

Exact rational endpoints in CERTIFIED_R78.json. Both exclude zero. No sign inference from nominal alone; validation plus explicit analytic tail sufficient. Earlier R3–6 exact algebra scope unchanged.

By prior true finite-drive stationary tail:
 log ρ_{+,B}(t e)−log ρ_{−,B}(t e)=2t³ χ3(x*(e))+O_R(t²)
for actual original zero-field sign partners. Nonzero effective marginal Hessian gives direction where χ3∘graph not zero, hence distinct actual B sign marginals. Independent original Gaussian detector (nonvanishing Fourier factor, invertible gains) preserves distinction. Single frame is marginal of randomized playback full movie, thus **p_B>0 strictly for actual original h=.004 at R7 and R8**, extending R3–6. This is qualitative tail positivity only; tail events may become arbitrarily rare and constants scale badly. R≥9 can in principle apply same two-harmonic base until 5c retained with larger charge blocks; not computed. No uniform critical rate or fixed-h J_B sign inference; Gate D still open.

Reproduce python transport.py to rederive exact Fourier coefficients and nominal checks, then python certify.py --replay validates stored integer Hermite data; python certify.py 0.02 re-generates proposals before same validation. No physical integration occurs.
