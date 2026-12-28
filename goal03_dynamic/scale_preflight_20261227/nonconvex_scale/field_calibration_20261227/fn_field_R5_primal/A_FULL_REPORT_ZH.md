# R5 a Hodge 全 514 high Fourier vector 严格 Gaussian 与 true Gibbs norm

同一 exact frozen binary passive R5、同一 fixed c,d controls 两根，不增加实验或物理数据。原 a compact flux high+mixed formula（CROSS_GRAM_REPORT_ZH.md），仅高向量，不包括 low component Q r_b；低分量与高正交，后续对 full norm 应加**平方**。

为使全部 Fourier components 的 signed high+mixed Wick polynomial norm 可验证地合并，使用 26 个 cubic orbit representative（ordered absolute x≥y≥z≥0，0<|p|²≤25）。每个代表从 exact physical formula 产生 signed Gaussian Wick coefficients，按每个 cubic signed permutation 恢复全 orbit norm 与 partial source charge masses，除以 exact stabilizer multiplicity。四个独立块（本 agent z=0 14 reps，另一 agent z>0 12 reps）无重叠，并集逐 Fourier mode 等于实际 514 nonzero modes；同一 source、PARAM、两根 A_MIX inputs byte equality 验证。没有拼接不同物理模型/根/参数。

每个块按 root,source degree,partial cut r,momentum charge index 输出 upward positive mass。合并时逐相同 key 先相加，再做平方总和；不能将各块 Σmass² 直接相加（遗漏交叉）。100-digit Decimal ROUND_CEILING，51,882 merged keys，所有 26 reps 与 514 覆盖 assert。上阶 Gaussian vector fourth 同前辅助 η 证书，fixed matching 后 555 graph terms，各 root 的 source charges 0…n exact guarded。

|root|Gaussian full high L2 upper|Gaussian full high L4 upper|True μ high norm upper|
|---|---:|---:|---:|
|0|.178879135905|.252870866400|.263257907099|
|1|.178757585466|.252396911618|.262921705085|

最终 p4 density strict1.532160859907，通过 Hölder + interpolation。本 norm 仅 a 高向量，low Q 的独立真实 proof 仍必要。已提供 true cross Gram interval（只 b-supported 42 high components）与 b H−1 norm，可作为 PSD inverse upper 的素材，不是 inverse offdiag 或完整 Gate PASS。

## 第二 b Hodge gauge feasibility

在 HODGE_PROJECTION0.json 对 pair2 的现有完整 Z vector 按 exact Wick scalar divergence δνZ=−Σ λ_k :X_k Z_k: 聚合；A_1 eigen λ_k+Σλ_words 等于 appended scalar A eigen。Gradient energy=<δνZ,A^-1δνZ>，solenoidal complement S energy = ||Z||²−grad energy；再 Hodge B2=d A1^-1 S, E||B2||_HS²=2 <S,A1^-1S>。使用 signed rank 6.79M coefficient maps、guarded lower gradient energy 和 inverse-weighted lower，actual Gaussian projected energies：
Z var .0532306609，grad var upper .0195734004，solenoidal var upper .0336572623，B2 HS²≤.000479136904（RMS .0218892）。通用不保留 signed B2 product cancellations 的 cubic Wick block operator 诊断给 B2ΔG L2 ~.624，远松于原 Z RMS .231；无更强 strict μ bound，不扩大 dense second gauge（依赖现有 gate 是否仍需要）。仅 feasibility negative。

