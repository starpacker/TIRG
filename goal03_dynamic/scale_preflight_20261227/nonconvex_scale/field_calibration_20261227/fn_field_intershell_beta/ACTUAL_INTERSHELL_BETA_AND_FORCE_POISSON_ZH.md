# 真 eigenshell 条件流：mean-force Poisson dual 与原 R3 b↔c pair β 数值

Pure mathematics, original R3 H0 active continuous r=u=1,g=.02,123 modes, actual old density certificates. No new simulations/physical acquisitions, no confirmation, no independent calibration transfer. Complements `fn_field_actual_eigenshell_conditional/ACTUAL_EIGENSHELL_CONDITIONAL_FLUX_FISHER_ZH.md` (arbitrary-rest clamped exact gradient and true conditional Fisher). This is actual shell-pair component cost only, not complete rest or camera KL.

## 1. Actual conditional force discrepancy resolved as a signed Poisson pairing

Fix rest x, exact eigenshell y=E. Clamped reversible potential U_E(x,y) and ν_E(y|x)∝e^(−U_E/D), D=1/V in physical normalized or D=1 original engineering. Actual conditional ρ_E=h ν_E, shell current v_E=−D∇_E log h. Let physical rest force vector F(x,y)=∇_X U_E. At fixed x define centered genuine clamped Poisson ψ_F=(-L_E^ν)^−1(F−Eν F), componentwise or directly source ̄v·F with ̄v=Eρ_E v_X fixed under y. Reference Poisson inverse valid conditional gap/domain (original R3 arbitrary rest strong convexity paid; general x finite confining), polynomial source and local cutoff where required. Exact weak IBP:
    Eρ_E L_E^ν ψ_F =−D∫ν_E∇h·∇ψ_F=Eρ_E[v_E·∇ψ_F].
Since L_E^ν ψ_F=−(F−Eν F),
    **ΔF=Eρ_E F−Eν F=−Eρ_E[v_E·∇ψ_F].**
D cancels (v definition includes D); no density-ratio norm directly priced. If integrability not proved for full rest x retain conditional identity on localized domain/form. Earlier exact signed conditional flux:
 E||v_E||²+E Var(v_X|x)=E Cov(v_X,β_X|x)+E_x ̄v·ΔF, β_X=b_X+∇_X U_E.
Thus
 E||v_E||²+E Var(v_X|x)=E Cov(v_X,β_X|x)−Eρ[v_E·∇ψ_{̄v·F}].
Use Young each signed pairing with θ=1/2 convention (ab≤(a²+b²)/2):
    E||v_E||²+E Var(v_X|x) ≤ E Var(β_X|x)+Eρ||∇ψ_{̄v·F}||².
All terms actual and exact physical conditional normalization. This is a concrete inter-shell curl covariance + actual conditional force feedback upper, not treating rest mean current as zero or using full conditional density ratio. The last gradient weighted by **true ρ_E** still unproved uniform; clamped ν energy alone insufficient. No full intershell cancellation theorem.

## 2. Exact pair directional β source

By exact intershell curl, for each output shell C inside rest X, with K_C fixed and input shell E fixed K_E,
    Δβ_C(x,y)=β_C(x,y)−β_C(x,0)
             =2g (K_E−K_C) P_C(xy+y²/2)
             =2g (K_E−K_C) P_C(φ y−y²/2).
Hence at fixed rest variance identical to variation source, and mean actual conditional variance ≤Eρ||Δβ_C||². β_C(x,0) is rest-only and cancels, no assumption no rest curl. Pure quadratic Fourier polynomial: each output k∈C sum over input p∈E, q=k−p retained; coefficient 2g(K_E−K_C) times1 if q outside E, 1/2 if q inside E (ordered input convention). Since k∉E and k≠0, q=0 cannot occur and no opposing pair contraction; reference Y0 shift absent. Whole dimensional shell, all oriented ±p, **not merely particular visible camera mode**. Output real Parseval equals complex oriented row sum, no factor2. Cubic symmetry actual at H0 maps all modes on K18 and K45 to same orbit respectively.

Exact small Wick Q=|Δβ_k|², actual recovered g4 conditional-free (joint ρ real) source price intersect σ. Results:

| input E → output C | dims in→out | per-row Wick words | actual row E|Δβ|² interval | full output E||Δβ_C||² upper | norm upper |
|---|---:|---:|---|---:|---:|
|K18 b→K45 c|12→24|9|[.010965276013,.016477411605]| .395457878510 |.628854417580|
|K45 c→K18 b|24→12|15|[.008259597110,.012740745472]| .152888945664 |.391010160564|

These are upper prices for corresponding **mean actual conditional Var** subblocks; lower endpoints only for uncentered product magnitude (not variance lower). Other rest shells omitted here and still require prices. Full A+B Fisher inequality cannot replace total rest Varβ by these pair pieces. In particular pair β magnitude on its own doesn't give signed covariance, shell current or inter-shell transport suppression. Original already-paid actual mean conditional KL against arbitrary-rest true clamped gradient references (SOS38 conditional Hess≥1+.1792K): K9 .060262624514; K18 .036990057920; K45 .007333386605. They are prior independent actual bounds, not additional subtractions or a claim pair mean force discrepancy paid. No uniform critical estimate or Gate D.

Reproduce `python fn_field_intershell_beta/beta_price.py` (old original exact density arithmetic prefix only, no other source graph). R3_INTERSHELL_BETA_PRICE.json contains exact bounds. Prior source dependencies protected in SHA manifest.
