# Original B true passive-base static weak sign-score: pure J visible R3–6, two-source rank R3/4

Original continuous M1 finite Galerkin, physical K=9|k|², true passive interacting μ (fixed r,u>0, H=0), original B camera in cube-related coordinates e=(0,1,0), b=(1,1,0), c=(1,2,0), all real sine/cosine partners. No new physical sampling or physical parameter alteration. Bare sources VJ=−2P(φKφ), Vλ=−β−VJ gradient, total physical β=−VJ−Vλ. True weak stationary density score s_V solves L0 s_V=div_μ V. Its large-amplitude homogeneous S_V established previously by actual passive Poisson/tangent proof. This report concerns STATIC marginal response, not movie arrow.

## Exact conditional graph and transport computation

For measured coordinate ray A e0 in B, unique quartic minimizer x*(e0)=e0+y*(e0), hidden complementary actual physical Fourier space. True passive projected score /A³ converges locally uniformly to S_V(x*(e0)) (conditioning Laplace argument and polynomial growth, no Gaussian dynamics replacing true law). Nonzero mixed Hessian of this homogeneous function suffices to prove nonzero actual weak static marginal signed score. At pure c (R≤6) or pure b (R≤4), quartic flow G4=α e0, other harmonics 3c or 3b outside. Hidden minimizer y*=0 exactly there. For measured directions v,w, first graph tangents k_v=v−H_hh^-1 H_hv, k_w similarly. Mixed graph y_vw=−H_hh^-1 P_h D²G4(k_v,k_w), including all retained hidden modes. Then
  ∂_vw [S_V(x*)]=D²S_V(k_v,k_w)+⟨∇S_V,y_vw⟩.
Parity at pure base E: one tangent odd, other even; d=∇_O S_V, P=D_E d from exact Sylvester
 (H_O+αI)P+P H_E=R_d'−H'_O d, (H_O+2αI)d=R_d,
 R_d=H_O V_O+(DV)^T G4.
Thus first term ⟨k_odd,P k_even⟩. Second uses all odd d components and true mixed graph. Real cosine coefficient basis exact rational with metric 1/2 for nonzero and 1 for zero; nonplanar/sine omitted by out-of-plane translation and reflection at cosine slice. All retained planar modes present. The code verifies exact first/mixed graph Hess residual, exact Sylvester, all relevant adjoint tests, and pure gradient control d=Vλ and P=D_E Vλ. Independent R3 c-ray prior result reproduced. The unit-u convention does NOT change S itself because both sides of homogeneous transport scale in u identically. Physical source amplitudes a_J,a_λ multiply these coefficients linearly; no extra factor u_R. Normalized E_k=√2 cos k multiplies mixed Hess of degree3 at pure normalized ray by 2√2 vs unnormalized.

## Exact results, original B pure c ray

Columns below are normalized S_be mixed derivatives divided by √2, true homogeneous tail:
| R | pure J | total β | pure λ |
|---|---:|---:|---:|
| 3 | 63/10 | 27/10 | −9 |
| 4 | 5301/70 | −2151/70 | −45 |
| 5 | 2331/20 | −981/20 | −135/2 |
| 6 | −13437/68 | 6093/68 | 108 |

Pure J nonzero at all four finite radii, static sign changes R6. All coefficients obey exact total β=−J−λ. Actual graph corrections can be substantial: R3 hidden mixed y_be has zero −1 and (0,2),(2,2) each −2/3; both first tangents zero hidden. R4 first graph nontrivial but graph score inner contribution 0. R5 J graph contribution 135/8 unnormalized, R6 J −315/8, so cannot discard graph generally. Exact full tangents and source splits in ledgers B_R3–6_STATIC_SCORE_GRAPH.txt.

## Independent second pure b ray: exact static rank

Pure b ray c/e mixed derivatives normalized divided by √2:
| R | pure J | total β | pure λ |
|---|---:|---:|---:|
| 3 | −1899/28 | 765/28 | 81/2 |
| 4 | 22998/391 | −11268/391 | −30 |

Rows c-ray (b,e), b-ray (c,e), columns (λ,J), including √2 factors. Exact determinants
  R3: 24867/35,
  R4: −2052594/2737.
Thus projected true static weak scores of original bare λ and J linearly independent in original B at R3/4. If a linear combination plus lower-degree field/mass gradient scores vanished, its projected homogeneous degree3 tail would vanish, impossible by this rank. A lower-degree calibration cannot eliminate entire static bare-source projected score (not a quantitative norm lower). Cubic gradient counterterms are not excluded. Pure J score may therefore itself contribute to operational static p_B and J² competitor of A could be an operational pJ contribution, not independent nuisance just because of bare source label. No actual calibrated response or asymptotic scaling inferred.

The static signed marginal derivative is integrable (true finite-R score L²), and convolution with fixed nondegenerate Gaussian detector injective, so nonzero/rank statements also hold for noisy single-frame marginal laws. This is not an identifiability theorem for finite-drive nonlinear dynamics, nor finite .004 time arrow (static density alone has no time reversal). R≥7 pure c special invariant ray fails; R5 onward pure b fails; do not extrapolate this graph recursion without general quartic-flow analysis. No Gate D claim.

Code a_R36_B_static_score_graph.py; a_R34_B_static_score_rank.py; exact six ledgers B_R{3,4,5,6}_STATIC_SCORE_GRAPH.txt and B_R{3,4}_PURE_B_STATIC_SCORE_GRAPH.txt. 18 source/scale cases all graph/Sylvester/adjoint/gradient controls PASS; no physical simulations.

## Original B weak first projected current independently nonzero at R3–6

At actual passive base, first current velocity is j_V=V−∇s_V. The original B marginal weak coefficient is Eμ[j_{V,B}|x_B], since passive full current identically zero and no density-normalization correction enters first order. True passive C¹ score asymptotic gives amplitude^-2 conditional velocity limit (V−∇S_V)_B(x*(e0)), locally uniformly. At pure c, derivative of e component along measured b is D V[k_b]_e−(P k_b)_e in cosine coefficient (normalization ×√2 from base and tangent ×√2 each, tested normalized cosine metric 1/√2). k_b includes true hidden tangent as in static graph ledger above. Independently computed:
| R | pure J derivative /√2 | total β /√2 | pure λ /√2 |
|---|---:|---:|---:|
| 3 | −9/5 | 9/5 | 0 |
| 4 | −711/70 | 711/70 | 0 |
| 5 | −153/10 | 153/10 | 0 |
| 6 | 1719/85 | −1719/85 | 0 |

Thus original B actual weak bare J first projected stationary current nonzero at all R3–6, and so is its distinct static marginal score. Gaussian detector smoothing injective on finite signed current measure; gives existence of bounded original camera weak time-antisymmetric witness with leading small-gap response for sufficiently short gaps (at each finite R, no fixed .004 assertion). This corroborates why bare A J² nonzero does not automatically disprove operational pJ: J itself has static and current B components. But neither projection product normalization nor relative A/B critical scale proved. Code a_R36_B_static_score_graph.py includes exact current checks, ledgers B_R{3,4,5,6}_STATIC_CURRENT_GRAPH.txt preserve all source signs. Current calculation is same graph/Taylor purely algebraic.
