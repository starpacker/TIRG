# True original R3 zero marginal uniformly curved: sharpen physical field calibration and certify a cubic mixed response

Original true passive R3 r=u=D=1,H=0,N123, actual Galerkin retained modes; no physical sampling. Isolate low coordinate m=X0, all nonzero modes y high (here actual positive r so min a_H=K_min+r=10, max82). Unlike critical family this is true finite positive mass; no claim global convexity of calibrated negative-r scales. Apply earlier strict local Schur curvature bound to **each m**. Translation invariance conditional on constant m makes Eν y(s)=0 and conditional variance v(m) same at every spatial point. Set s_+=Σ_{nonzero}1/(K+1)=3.1677953822, N_H=122.

## 1. Explicit uniform true marginal Hessian lower

Conditional BL gives v≤s_+. Inverse Fisher for linear y(s), actual conditional mean Hessian has quadratic form ≤[82+(m²+s_+)/2] ||a_s||² by translation and ||a_s||²=N_H. Hence
 v≥122/[82+(m²+s_+)/2],
 μ2=Eν φ(s)²=m²+v≥v_*:=122/[82+s_+/2].
Last follows t+122/(82+(t+s_+)/2) is strictly increasing for t=m²≥0. Conditional BL for scalar φ(s)² has gradient 2φ(s)a_s, so
 Varν(φ²)≤4 s_+ μ2, Eν φ⁴≤μ2²+4s_+ μ2.
No assumed Gaussian or zero mean for total φ.
Earlier actual pointwise Schur minimization gives
 U_eff''(m)≥1+Eν[10*(1/2) φ²/(10+φ²/2)].
Cauchy E[t/(c+αt)]≥(Et)²/E[t(c+αt)] with t=φ²:
 U_eff''(m)≥1+5 μ2/[10+(μ2+4s_+)/2] ≥1+δ_*,
 **δ_*=5 v_*/[10+(v_*+4s_+)/2]≈0.42765232245.**
This is one-dimensional actual uniform curvature, not trace only. Thus true physical static uniform field susceptibility χ0=Var X0≤(1+δ_*)⁻¹=χ_+≈0.70045065194, strict improvement over global r bound1. Also for full Z, E Z≤s_++χ_+=z_new≈3.86824603416. Inverse Fisher gives χ0≥1/(1+z_new/2)>0.3408173. This independent physical normalization is exact finite-R.

## 2. Refined actual field-only transient at h=.004

Use prior audited true field-only mixed mass-spin remainder formula. Since actual zero marginal Hess≥1/χ_+, its BL applied to X0² gives Var(X0²)≤4 χ_+ E X0²≤4χ_+². Full VarZ≤4 z2 as before, where z2=Σall 1/(K+1)^2. Hence
 E X0² Z≤χ_+[z_new+4√z2] ⇒ ||s_H∇C||<2.387 (D=1).
Retain conservative prior ||LC||<54.42, ||∇LX_i|| bounds 21.23 (b),48.15(c). Remainder ≤ h²/2*2.387*L_i +h³/6*54.42*L_i. With χ0 interval:
 **−0.003220 < p_h(e0;b) <−0.000945**,
 **−0.003750 < p_h(e0;c) <−0.000415**,
 outward conservative rational rounding verified by script. These are stronger two-sided actual mixed local mass–spin responses to independently specified conservative field perturbation, not pure J.

## 3. Actual mixed local cubic gradient response for b strictly certified via exact shift Ward

Let V_C=Pφ² (conservative local cubic potential gradient +∇∫φ³/3), shift ∇H_shift=r e0+(u/2)V_C. Exact finite-time mass-spin coordinate Ward proved earlier:
 r p_h(e0)+(u/2) p_h(V_C)=−Γ_i(h).
At original R3, independent passive local field spin response Γ_b(h)≥h/[1+h(18+1+z_new/2)]>0.0036909. Together p_h(e0;b)>−0.003220,
 **Γ_b+p_h(e0;b)>0.0004709 ⇒ p_h(V_C;b)<−0.0009418.**
This is genuine actual finite-h mixed response to an independently identified local cubic *conservative* tangent, no extra physical probe performed and no choice based on arrow. For c, the bounds are inconclusive for cubic sign; preserve negative field-only result. Not yet nonconservative active p_h(V_J) or original β mixed response. Actual raw source with local cubic/field correction still needs score projection; relative observed J²/Jp and critical scale unproved. This is stronger physical normalization, not Gate D PASS. Exact arithmetic verify.py included.

## 4. Stronger exact Witten Duhamel anchor: both cubic responses now strictly negative

Independent agent discovered and audited sharper bound avoiding kinetic rate in deviation. For actual passive 1-form A1=−L+Hess U≥0, exact intertwining ∇P_t X_i=e^{-t A1}e_{−i}. Constant vector e_{−i} has A1 e_i=a_i e_i+B e_i, B=(u/2)P Mφ². Exact variation of constants:
 ∇P_t X_i=e^{-a_i t}e_{−i}−∫₀ᵗ e^{-(t-s)A1} B e_{−i} e^{-a_i s}ds.
The exponential is only an algebraic anchor, NOT Gaussian approximation; full true semigroup retained in remainder. Contractivity gives
 **||∇P_t X_i−e^{-a_i t}e_{−i}||≤ t ||B e_{−i}||≤(u/2)t√EQ4 <3.186 t.**
Also ∂₀ e_{−i}=0 in sense zero-coordinate component, so same bound for ||∂₀ P_t X_i||. Therefore true field-only mixed response is
 **p_h(e0;i)=−χ0 J_i(h)+ε_i, J_i=(1−e^{-a_i h})/a_i,**
 with |ε_i|≤(h²/2)*2.387*3.186+(h³/6)*54.42*3.186<0.000062690. Same remainder factors for both charges, not large kinetic a_i.
Taylor alternating (a_i h<1) gives h−a_i h²/2≤J_i≤h−a_i h²/2+a_i²h³/6. Use χ interval above, true Γ_i lower. Exact rational replay:
 **−0.0027608 < p_h(e0;b) <−0.0012487,**
 **−0.0026226 < p_h(e0;c) <−0.0011751.**
Then full exact physical shift identity r p_h(e0)+(u/2)p_h(V_C)=−Γ_i(h), both modes:
 **p_h(V_C;b)<−0.0018603, p_h(V_C;c)<−0.0014677.**
The c cubic direction previously inconclusive is now strictly signed. These are actual u>0 finite-h independent conservative physical mixed local mass–spin responses via exact Witten control, no sample or reference coefficient. We did not infer the active V_J coefficient; active stationary score term remains distinct. Thus this is substantive independent physical normalization and source-control progress, not critical Jp proof or Gate D pass.
