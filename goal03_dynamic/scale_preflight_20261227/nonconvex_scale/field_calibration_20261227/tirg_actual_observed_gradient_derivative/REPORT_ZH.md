# 真 fixed-drive observed parity 的物理梯度响应：hidden arrow covariance + current boundary

原 actual full stationary ρ, finite R, additive D, true v=b−D∇logρ. 考察 independent physical gradient source B_p=D∇ζ（stationary score differentiability/finite path DQM 按原实际有限 R domain，不能假设 critical uniform）。原相机 Y and reversal-invariant detector，power even sector or full Y 均可。此处 exact nonperturbative in base drive；不是新的 field/mass 实验。

## 1. 真 gradient score 的全路径奇偶拆分

实际 stationary field score s solves L†s=divρ(D∇ζ). 因 L†=S−v∇, S=Dρ^-1div(ρ∇), 写
    s=ζ−Eρζ+w,  L†w=v·∇ζ.
这等式对任意 actual gradient potential ζ。full path score S_path true Girsanov+initial score:
    S=s(X0)+½[ζ(XT)−ζ(X0)−∫₀ᵀ Lζ(X_t)dt].
因为 gradient line integral exact endpoints. Under time reversal,
    S_o=(w0−wT)/2,
    S_e=(ζ0+ζT−2Eζ−∫Lζ)/2+(w0+wT)/2.
因此 physical gradient probe 没有直接的独立 irreversible odd action；真正 odd perturbation 来自 actual current-driven stationary boundary。At reversible v=0, w constant; S_o=0.

## 2. Actual observed likelihood parity derivative, exact conditional normalization

令 P,Q=forward,reverse full path+detector laws (actual), m=(P+Q)/2, d=(P−Q)/(P+Q). Project observation Y, m_Y=pushforward, d_Y=E_m[d|Y]. Let S,S^R be full forward/reverse parameter scores, S_e/o=(S±S^R)/2 as above. For a common actual parameter derivative (same camera):

    ∂ log m_Y = E_m[S_e+d S_o |Y],
    ∂(m_Y d_Y)/m_Y = E_m[S_o+d S_e|Y].

Subtract product rule yields exact observable-parity tangent

    ∂ d_Y = Cov_m(d,S_e|Y) + E_m[(1−d_Y d) S_o|Y].

First term is **unobserved conditional arrow × time-even physical response**: if d or S_e is Y-measurable, exactly cancels. Second is current-driven stationary endpoint. No divide by tiny likelihood or conditional d≈±1. For true reversible base both vanish. Under actual original λ=J, cubic local ε source has whole movie derivative −2r/u times true field derivative (previous exact coordinate Ward), so these two terms are precisely the physical field price needed for local generated gradient response.

Conditional Jensen gives (no assumption of independent hidden fields)

    ||∂ d_Y||_{L²(m_Y)}
        ≤ ||(d−d_Y) S_e||_{L²(m)} + ||(1−d_Yd) S_o||_{L²(m)}.

And E_m(d−d_Y)² is exact lost arrow variance E_m d²−E_{m_Y}d_Y². A small lost variance alone is not sufficient without score moment/weight, especially for rare tails. For field response F of bounded time-odd A(Y), ∂ E_P A=E_m[A(S_o+d S_e)], as previous bounded formula, compatible with likelihood derivative (must also include m derivative for expectation).

This provides a true observed-space target for Jp correction: bound actual hidden conditional covariance and stationary current boundary relative to physical J_R under critical scaling. Do not equate this to derivative of KL without differentiability/tail integrability (KL formula I=2E_{m_Y} d_Y atanh d_Y includes ∂m and singular derivative near |d|=1). Actual R3 field score absolute estimates and eigenshell conditional KL bound earlier do not directly control these weighted path terms. Zero new physical integrations, original vs independent calibrated protocols intact, Gate D remains open.
