# Actual original conjugate-field *finite-horizon* response from existing R4/R5 coarse trajectories
2026-12-30. This is a read-only likelihood derivative of the actual original zero-field finite-step kernel, **not an additional field experiment**, no new physical integration, and not fluctuation-dissipation assumed. Separate conjugate field calibration is not merged. The first gate needs independent actual response, so this uses an available orthogonal observable rather than another local bound.

In the original matched exponential-Euler at engineering m split rate, q physical zero mode observed at consecutive coarse endpoints satisfies
```
q_{j+1}-q_j = B b_q(psi_j) + sqrt(v) z_j,
B=R²(1-exp(-m H))/m, v=(1-exp(-2m H))/(m R).
```
m is deterministically reconstructed from the actual pinned integrator's linear split equations using its exact tau,native u,g,K; no trajectory generated. An infinitesimal uniform **physical drift** perturbation h would shift the coarse conditional mean by B h, other modes unchanged. Hence the exact derivative of log transition density at h=0 is s_j=B(q_{j+1}-q_j-B b_j)/v. The entire noise innovation is recovered from previously archived original q,b; no hidden simulator state measurement or FDT. In the finite-step kernel with initial distribution held fixed, derivative of E q_{j+k} with respect to h applied for k transitions equals E[q_{j+k} sum_{n=j}^{j+k-1}s_n]. Initial distribution response is not included, so not the static susceptibility without the long-time limit and actual mixing. Fine path skipped because fine intermediate states not observed.

Independent recomputation: standardized coarse innovation variance ranges .934–1.037 across these 4-chain matched points and means within .023 of zero, validating the physical scaling of reconstructed innovation (descriptive). Use fixed horizons 1,2,4,8,16,24,32 physical s, report each chain and pooled response; overlapping windows descriptive, not independent. No exponential fit and no selecting horizon by response.

| R | τ | response at s≈8 | response at s≈16 | finite pooled FDT comparator at s≈8 | at s≈16 |
|---|---|---:|---:|---:|---:|
| 4 | −.234 | 2.689 | 3.118 | 2.775 | 2.707 |
| 5 | −.234 | 3.464 | 3.328 | 3.464 | 3.710 |
| 4 | −.15625 | 3.288 | 4.020 | 3.380 | 3.534 |
| 5 | −.15625 | 4.230 | 4.376 | 4.238 | 4.895 |

The actual causal field response remains finite in these finite boxes/windows; at s≈8 it grows from R4 to R5 roughly 29%, at s≈16 growth is much less, with substantial chain spread. No claim of a true exponent, FDT, static divergence/exclusion, or calibrated branch result. R6 old run incomplete and not inferred. The first gate still INCONCLUSIVE. This is an independently measured physical response of original zero-field dynamics, complementary to the covariance and signed restoring feedback.
