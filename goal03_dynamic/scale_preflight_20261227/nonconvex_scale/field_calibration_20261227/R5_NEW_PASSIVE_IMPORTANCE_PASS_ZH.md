# R5 新被动质量独立静态条件验收通过
先冻结后采样：根900–903各750000，共3000000，所有根完成。原失败质量 r=-1.9555710196119773 不改写。新 r=-1.7469919641889482、m=.5，g=H=0。两个预注册经验 Bernstein 下界分别 7.59663131531e-05 与 0.000102108451362，均严格为正；在理想 Gaussian/精确权重假定下联合95%确认 ξ/L 属于[.255,.305]。点估计 0.278414318918，ESS=1074597.1，S0=0.339334193996，S1=0.0835767402147。存储浮点对比计算已严格包络；PRNG、FFT、权重生成未作独立区间认证。不表示历史固定步长根已通过，也不表示物理箭头或 Gate D。
下一步仍限静态：同新 r 的严格被动谱隙≥.64523435，解析 g-tail [18,24] <= 0.0222957463179。冻结 2×8 根880/881 初始化、884/885 路径，coarse .004/fine .002，窗口18–24；不改静态质量。H′ 用独立 S0 数值比作额外一致性诊断。
四个原始压缩数组：
- R5_passive_importance_contrast_202612270900.npz 6426174b0edbc5d31cd24f071c1609a1d1c29e603978ed0dc2ee84fc4f8b7e42 / libfile_fde3_f-35c410022a848191a46749bda22202a2_47b7e4df25f48191bc71c39899f313f8
- R5_passive_importance_contrast_202612270901.npz b5cf88121b30319decd54bc5bea3d07788d00a3d05cac3d8e324bb0d4d9fea90 / libfile_fde3_f-4373b411c82881918763f56b2db7b628_47b7e4df25f48191bc71c39899f313f8
- R5_passive_importance_contrast_202612270902.npz c1d78b19f4d1f743df51652060540260971d0361879494476bf0f705242b2833 / libfile_fde3_f-52239b3f7d0481918858a61783fdba2d_47b7e4df25f48191bc71c39899f313f8
- R5_passive_importance_contrast_202612270903.npz 6d897d90ff04d33ae15cbf5a42e2c91b3e6fd938fe0b11b0c8ac4acc8058425a / libfile_fde3_f-a387ff9c06908191aac7841937dbbdf2_47b7e4df25f48191bc71c39899f313f8
