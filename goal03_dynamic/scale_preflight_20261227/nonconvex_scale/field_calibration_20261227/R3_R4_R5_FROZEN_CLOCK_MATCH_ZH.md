# 三个开发尺度的冻结观测时钟诊断
Independent R5 static camera root795 completed n16,h=.002,burn8/sample16, original frame .004/identical shell detector noise. No time-odd statistic. R3/R4/R5:
|K|SNR R3/R4/R5|frame/τ R3/R4/R5|observed correlation at lags1–4 for R5|
|---|---|---|---|
|9|111.339/109.890/114.407|.048360/.048489/.045729|.945977/.902811/.861684/.822421|
|18|108.156/110.070/108.030|.084466/.082235/.084901|.910752/.837113/.769161/.706596|
|45|92.876/93.375/93.404|.190954/.190743/.190648|.817143/.674823/.557477/.460496|

Across all three pairwise comparisons, max absolute observed correlation change≈.006855; max relative SNR change≈4.11%, max relative frame/τ change≈5.69%. These are point diagnostics, not exact cross-scale equality, statistical equivalence or strict relative entropy bias. All four lags and chain-delete jackknife recorded, no choice of most favorable lags. Keep the original frozen settings for this protocol; if a separate exact SNR/time matching protocol becomes necessary, obtain approval before changing detector or frame spacing. Within any individual scale A/B exact shell marginals and covariance equivalence from spatial symmetry still hold. No clock adjustment based on arrows.
Root795 raw SHA256 cdafad94291c32741db601c2367bf34c27c8cb05dac98bfb98444ec064d75ed4, Library libfile_fde3_f-d5947cfc45208191ba87933222326cc8_47b7e4df25f48191bc71c39899f313f8. R6 static leaveout independent and unchanged; wait for its result. Gate D remains not passed.
