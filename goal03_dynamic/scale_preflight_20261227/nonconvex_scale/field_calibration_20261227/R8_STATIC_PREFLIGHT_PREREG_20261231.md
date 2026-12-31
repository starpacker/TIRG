# R8 independent-field static precheck: frozen 2026-12-31 11:17 Shanghai

User approved exactly 72,000 physical chain updates 2026-12-31 11:16:03 Shanghai in the scoped option “同意：R8 静态预检 72,000 步”. This is the separately authorized conjugate-field and mass calibrated branch, NOT the original bare zero-field M1; original Gate D still NOT PASSED. Static only, no time-odd movies, no confirmation, no R6 temporal data, no parameter retry, no Phase04.

- Freeze rule: prior R72 Hartree + constant residual. R=8, N=2109 real retained modes. r_eff=-9.999687197681784, H_eff=-25.38146681265667. R-normalized physical tau=-0.15624511246377787, F=-0.14021411952883464. Activity and cutoff unchanged.
- Roots exactly 202612310811 and 202612310812; four independent chains each; symmetric paired coarse .004 and fine .002, engineering burn 6 and sample 6, static stride .04, 150 unordered full-state sample slots/chain/level. Per root 3000 paired stencils times 4 chains times (1 coarse+2 fine) =36,000 chain updates; total 72,000. No repeat of started roots. Any crash/failure is retained rather than silently rerun.
- Existing pinned source from commit b7ace59e8b9b72dea1734c06a7b4f50cdbc3795c; exact original FieldStrang kernel, no parameter or solver change. Source hashes (SHA256):
  * active_calibration.py d909f5c14efcccd1515f9f596a35c95d9998ab8b2aa50ca3b0c054955e93a237
  * strang_passive_kernel.py 9f01a815737ceb68c1979da4b83fdccd291597d4623fca6f6693522146511747
  * nonconvex_coupling.py 085ced55da302d43c341a8f6f225e27012f6d615d51613253a797917fe442474
  * split_passive_kernel.py ce6e4b2b76de61341ce6c8651ce6ddb1525e6cf61a01dd6c2598e7a680b0602f
  * passive_scale.py bbd2e253f7dc9217d5bb0a7738bdc554c256c93d93a18e9f5ef853791c0378ce
  * field_static_preflight.py 098744a91631dae674a2a7ac5c295390398d148dcd1abdb8e25e13ca242a069e
  * field_strang_validation.py 47a17f58c140df6fc5a768bca2159a33b4f57e3a58052ec0fac1b15c467c81d2
  * r8_static_preflight.py 9fdcb8b914b96524b411135fe3e11c3c582c02e5b8a63844b30a6bed9de228b0
- Deterministic constructor (zero physical steps) checks mode count and paired Gaussian variance, solver monotonicity alpha coarse 490.0059497, fine 990.0031313. No deterministic test makes physical calls.
- Raw output already shuffled by original separate fixed per-chain permutation; no ordered raw movie saved, no time-odd data computed. Receipt counts attempted and completed updates separately, archive SHA256. Preserve raw evidence privately in Library if supported; Git reports/code/derived summaries only.
- Evaluation: static development screen only; old normalized mean point target ±.15 and xi/L [.255,.305], report roots/coarse-fine/burn/step limitations and mean-force balance; summarize full fixed physical-band shell spectrum (exclude zero and first shell), Binder and nonlinear cumulants, signed spin-quadratic and hidden-triangle mixing proxies with exact already-acquired Gaussian paired-reference controls. Those controls have known expectation, not a second physical model. Report all negative signs and root variation; no time-odd or new integration. A pooled matching point is at most developmental evidence, not rigorous continuum/invariant or true criticality. Independent future acceptance/scale expansion requires separate user authorization. If root failed, preparation unqualified, or numerical/static disagreement remains, report explicitly without reselecting parameters.
