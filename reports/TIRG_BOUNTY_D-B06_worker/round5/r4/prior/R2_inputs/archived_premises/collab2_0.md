# Frozen shared-camera observation provenance (no conflation of physical branches)

The matching common a,b detector premise in MARKED_HIDDEN_ROW_TRANSFER.md is explicitly recorded in the frozen observation metadata. See immutable [camera symmetry report a3a9d94](https://github.com/starpacker/TIRG/blob/a3a9d9465f00f5661362a9a68bff8dea830b1882/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/FROZEN_CAMERA_COVARIANCE_ZH.md), which states the two conjugate mode pairs are shared, with same circular detector noise law per shell. The report explicitly distinguishes the original zero-field path from the separate uniform-field calibration.

The R3 and R5 metadata independently explicitly label their sensor parameters "exact original detector variance and .004 frame gap":

- [R3 camera metadata](https://github.com/starpacker/TIRG/blob/a3a9d9465f00f5661362a9a68bff8dea830b1882/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/R3_static_camera_202612270793.json)
- [R5 camera metadata](https://github.com/starpacker/TIRG/blob/1f3dc980ef3745731af76382c5e3a3235d159e9c/goal03_dynamic/scale_preflight_20261227/nonconvex_scale/field_calibration_20261227/R5_static_camera_202612270795.json)

Both give exactly the same sensor variance table in the recorded complex Fourier normalization:
K=9: 0.0007476619160650642
K=18: 0.00043839161449976796
K=45: 0.0002236587457687685.

Both cameras have identical shared a=(1,0,0), b=(1,1,0) conjugate pairs; same per-shell circular noise and five exposures h=.004. Consequently the mathematical coupling using identical independent-in-time shared-channel detector draws is valid for the frozen original detector scheme. It does not require a physical acquisition of two cameras together: it is a coupling preserving each original per-camera law on the same physical trajectory. The unique third mode may have independent readout noise in that coupling.

This evidence uses only sensor design fields copied into the calibration metadata, not the calibration's physical trajectory statistics, r, conjugate field, signal response or diagnostic SNR in the original zero-field argument. The physical conversion of the detector variance to per-real-coordinate whitened physical amplitude must follow the Fourier convention and scale conversion; no exact critical exponent is inferred from the three finite-scale metadata. In particular the p_B and finite-power lower required in the marked-row bound must be measured/established on the original zero-field fixed-drive movie, not this static calibration branch.

The verified equality of shared detector design resolves the common-channel coupling premise, not the extra third-leg conditional covariance or physical scale law.

