# 原始 R3：实际稳态六阶 Poisson 残差共享严格核验

协议：r=u=1,H=0,g=.02，原始六相机实坐标、.004 帧距；仅已授权的数学运算，零真实物理采样。未使用独立校准分支，不改变原始摄像机、典型区域或验收条件。

## 执行与严格结果
原始 ca938c0 source operator/graph exact bytes retained. One and only one rank 7/8 full mathematical stream, frozen trials from prior PREFIT_TRIAL.npz; rank 7: 2,361,188 canonical /112,032,328 oriented, 22.65s; rank 8:31,142,228 /1,487,703,124,329.66s. All 272/5885 high direct detector source overlays matched. Exact dyadic complete low-rank integer checks independently verified rank0,1 matrix identities. Signed high histograms and stream integer rows SHA checked during exact 144-band RHS pass. Original matrix SHA bbedee846ab87e34bbe8193697d76069101bdce318b42fd3cdae3d01f4ed54ec; 7959 columns, original baseline signed value reverified. Original source lower and upper forms unchanged. New residual direct and inverse cross terms fully price grid rounding; direct R cross uncertainty separately charged. Support retains d||e||² lower, exact rational trial/support arithmetic with outward square roots; final exact endpoints in SHARED_PRICE.json (decimal display below only).

|Source, micro half-pair units|strict enclosure|
|---|---:|
|Ja|[-5.267903,1.727373]|
|Jc|[0.946558,12.628820]|
|J−b=−(Ja+Jc)/2|[-5.240130,0.218111]|
|D3 low static+constant S0, half-lag|[-5.408308,5.567852]|

Ja and Jb individually unresolved. Jc independently strict positive, previous protected interval is tighter and remains the operative one. Joint stationary relation Ja+2J−b+Jc=0 holds exactly. No claim of new independent observed KL directions.

The full high H^-1 norms a=1.24735562495, c=2.33783002869 match historical bounds; D3 low=1.79602818239—not the prior importance-estimated .06124. The cheap mathematical sampling preflight dramatically underestimated rare high residuals; preserve this negative. The protected D3 combined four-word source fee far smaller than original raw source radius 13.328 micro, but STILL covers zero and overlarge compared with the desired ~micro threshold. This is a protected partial contribution (Laguerre total n≤1, J term and constant S0 only). Both signed transport of low words S_n(s)−S_n(0) over original .004 and all higher Laguerre shell remain unpaid. Real conjugate pair convention factor 2; no double counting. No original hard gate T_D lower, no 5-frame IA/IB tightening, no Gate D pass.

## Exact bytes and reproduction
Read SHARED_PREFIT_ZH.md for frozen graph tests and source provenance. Original lowround integer.c SHA256 af5249acf029d33c8e194afd1d5ca3f3677cc04ca41ea92e124003402fa21d35. Use unchanged graph_init + frozen PREFIT_TRIAL.npz. low_cert_shared.py, run_shared_high.py, process_shared_high.py, combine_shared_high.py, shared_price.py. Original 144 band reproduction/metadata in separate ORIGINAL_SOURCE_AWARE_FORMS_EXACT.tar.xz (SHA256 2f817107818ca7734d0037b75fdafecfc8794a86cf0e88c9d6e3fa2c0b87d087); raw 144-band files currently retained in fn_history_original_band/band144. New high rows raw files currently retained in shared_high; compact archive records but does not duplicate 1.07GB raw. They are fully deterministic from exact source/trials. rows7.bin SHA c1177be31d5807716d4ecadfa44ef8ad2fe50992961ae17dc78093864066dd60; rows8.bin SHA 604efb7d401096c2f57651a22cfde7b13b37ccfe71adcaaab64a39740c7b812d. Both checked by subsequent RHS processing. Full exact hist, source forms, source row bytes, normalizations, code, logs, low certificates and fixed trials included. No repeated stream needed for current conclusions.
