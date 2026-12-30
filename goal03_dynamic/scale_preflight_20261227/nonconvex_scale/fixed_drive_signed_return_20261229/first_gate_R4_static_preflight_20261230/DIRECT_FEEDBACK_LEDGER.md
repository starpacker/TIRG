# First gate: directly separate actual signed restoring feedback
2026-12-30. Same authorized completed R4 raw observations, no new physical integration. Let W=q-Eq, S=E W², ℓ=τ+EA/6+Cov(q,q³)/(18S).
B_G=a Cov(q,G)/S, B_C=−Cov(q,C)/(18S), B_A=−Cov(q,q(A−EA))/(6S), B0=B_G+B_C+B_A. Original q stationarity gives **ℓ−B0=1/χ** exactly in the true stationary law, no auxiliary model. For a continuous critical candidate χ→∞ with ℓ bounded below, the physical loop gain B0/ℓ must tend to 1.

| τ | nominal ℓ | B_A | B_G | B_C | B0 | B0/ℓ | net ℓ−B0 |
|---|---:|---:|---:|---:|---:|---:|---:|
| −.234 | .35903 | .05028 | −.01569 | −.00022 | .03438 | .09575 | .32465 |
| −.20 | .31204 | .04233 | −.01439 | .00037 | .02831 | .09073 | .28372 |
| −.175 | .28298 | .03654 | −.01338 | .00082 | .02398 | .08473 | .25900 |
| −.15625 | .26496 | .03236 | −.01260 | .00114 | .02090 | .07889 | .24406 |

**Actual R4 feedback is predominantly hidden quadratic power A; cubic C contributes nearly zero and explicit active gradient G opposes the A feedback.** This decisively prioritizes the covariance of q with low-frequency quadratic power rather than treating every high-field local bound as equally useful. Nominal loop gain only .079–.096 (not close to 1). Finite trajectory stationarity residual in the net coefficient .00105 or lower in magnitude except shallower points where smaller. Four-chain and split-half values for both step sizes included.

Using exactly matching stride-four observations and recorded original low modes (|n|≤3), decompose A,G per real conjugate Fourier pair without fitting. These low modes contribute signed B_A+B_G of .03306, .02732, .02310, .02005 at the four fine mass points; remainder .00083, .00011, −.00034, −.00061. At τ=−.234, |n|²=1 and 2 alone give .01178+.01094. high-sector noise contributes significant mean gradient but almost none of the *net signed feedback* in this finite box. On R4 the recorded low set reaches κ=.75, so do not call all of this asymptotic infrared. Compare the same physical shell bands and fixed integer shells separately at further sizes if approved.

This is a descriptive result, not a population CI nor a proof of finite χ as R→∞. It identifies one concrete remaining actual inequality: uniform B0≤(1−δ)ℓ or a verified approach B0/ℓ→1 on an actual continuous candidate together with independent physical ξ. Do not claim the original fixed point is established or excluded from these finite samples. Gate D OPEN.
