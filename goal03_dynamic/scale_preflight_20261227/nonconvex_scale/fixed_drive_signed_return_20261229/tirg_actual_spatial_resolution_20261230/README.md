# First gate: independent real-space spatial resolution and fixed-distance collapse in actual R4/R5
2026-12-30. Read-only complete matched original R4/R5 stationary-development archive; no physical integrations, no direction test, no confirmation. Recover connected power P_k=R²(E|X_k|²−|EX_k|²) from every original Fourier mode. R4/R5 actual physical box lengths L=2πR/9, modes k_phys=9n/R. Compute
```
C_l(r)=(1/V) Σ_k P_k exp(-l²|k_phys|²) (1/3)Σ_j cos(k_phys,j r).
```
Use fixed physical distance [0,1.2] (within both half-box lengths) with grid .005; report ALL three fixed filter widths l=0,.15,.25 and first real-space half/e-fold crossing, no fitted asymptotic length. These are direct same-time spatial covariance measurements, independent of the q autocorrelation and of the spectral second-moment formula; they are not proof of exponential tail or the true asymptotic ξ.

## Direct fine-step results
| τ | l | R4 spatial e-fold | R5 spatial e-fold | R5/R4 |
|---|---:|---:|---:|---:|
| −.234 | 0 | .41693 | .41370 | .9923 |
| −.234 | .15 | .53083 | .52930 | .9971 |
| −.234 | .25 | .75778 | .74891 | .9883 |
| −.15625 | 0 | .42579 | .42153 | .9900 |
| −.15625 | .15 | .55059 | .54611 | .9919 |
| −.15625 | .25 | .80442 | .78333 | .9738 |

**The nominal second-moment ξ₂ grows about 17% from R4 to R5, but every fixed-distance real-space spatial e-fold diagnostic stays approximately unchanged or decreases slightly.** This is not evidence of a genuine growing physical correlation length. Fixed-distance C_l(r) curves are closely matched. Example at τ=−.234,l=.15: normalized C(0.2,0.4,0.6,0.8,1.0,1.2) R4=(.861,.555,.290,.159,.110,.080), R5=(.860,.554,.288,.155,.103,.069). Whole-chain resampling ranges (256 equally weighted resamples, four independent chains only) are provided, not population CIs.

## Clear spectral-resolution obstruction
For deep and shallow endpoints, P1/P0 at R4=.3557,.2959, R5=.3869,.3252. Therefore the first nonzero shell is already below half the zero-mode power in all four pooled point estimates, and almost every whole-chain resample (>=99.6%). There is *no sampled nonzero Fourier shell within the half-height peak*. Without assuming interpolation or Ornstein-Zernike curvature the peak half-width is unresolved; the box sizes alone cannot certify ξ diverges. Sharp cutoff/cusp effects and periodic wrapping remain. A fixed-distance collapse is also compatible with a critical theory whose long-distance scaling region lies beyond these boxes, and hence it does not prove an infinite-volume no-go. It does explain why the earlier nominal ξ₂ growth cannot serve as the independent physical ξ requested by Gate D.

The essential next target is actual mode resolution in a genuinely expanding spatial and temporal scaling window, not a single-box χ or a model-fitted ξ₂. The R6 run stopped by executor failure and is not included. No new physical data, no threshold changes. Original first gate remains INCONCLUSIVE.
