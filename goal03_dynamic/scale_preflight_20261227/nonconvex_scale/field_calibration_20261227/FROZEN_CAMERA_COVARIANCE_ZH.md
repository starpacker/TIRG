# 冻结相机：相同的单模电影与完整二阶统计
## 精确对称性（同一物理尺度、同一均匀 H）
相机 A/B 的前两个共轭模式对相同；第三对 (1,2,0) 与 (2,1,0) 由 x↔y 置换关联。球形 Fourier 截断、均匀外场、标量漂移和各向同性驱动均保持该对称性。因而在不变分布下，A/B 对应单个复模式的全时间序列分布相同（用相同噪声法则；必要时对齐共轭代表）。这不声称三对模式可由同一个空间变换同时映射，也不声称真实单模电影可逆。

平移不变性给出 E[X_k(t) X_l(s)]=0，除非 k+l=0；非零模均值为零。空间反演令剩下的复模式自协方差为实，平稳性令其为偶函数。对独立同壳圆对称检测噪声，两个相机的完整五帧均值及协方差严格相同，并且协方差在时间反演下不变。故匹配该均值和协方差的 Gaussian 控制的时间箭头 KL 恰为零。真实的联合非 Gaussian 电影不一定如此；两相机的 KL 差异来自联合模式统计，而非单模电影分布不同。结论适用于原零场及新均匀场，但不可混用物理数据。数值稳态、有限抽样误差另行验收。

## R3 已冻结参数的静态时钟诊断
独立 root 202612270793, 16 chains, h=.002, burn8, sample16, frozen frame .004. No arrow or target fitting. At four fixed lags 1–4, normalized observed correlations (rounding only for display):

| K shell | rho1 | rho2 | rho3 | rho4 | SNR | frame / tau(1/e) |
|---|---:|---:|---:|---:|---:|---:|
| 9 | .944609 | .900292 | .857958 | .817368 | 111.339 | .048360 |
| 18 | .910844 | .837114 | .769283 | .706990 | 108.156 | .084466 |
| 45 | .816212 | .673596 | .556138 | .459274 | 92.876 | .190954 |

For each shell, the recorded complex signal covariance and detector variance use the same Fourier normalization. Observed diagonal is 1, off-diagonal rho_j=S*r_j/(S+nu). The two quadrature blocks have the same normalized covariance. Four lag correlations and complete Toeplitz matrices, including chain-delete jackknife standard errors, are in R3_static_camera_202612270793_lags.json; the largest observed-lag SE is .001660. Orbit members and ±k are not independent chains. Input data were already acquired by the static audit; calculating all four lags costs no new movies. Reproduce using field_frozen_camera_lags.py. No camera setting changed.

Raw NPZ SHA256 cc495596e6ab8e1498e0f4f043d0ced1011644364d3c1397760585c62978cd4f; 23555567 bytes; durable Library id libfile_fde3_f-435e56e647a881918cc4a8bfbfe64497_47b7e4df25f48191bc71c39899f313f8. Compare all four lags at R4/R5 before defining any new matched observation protocol; R6 and confirmation remain untouched. This is not a new validation gate, proof of a critical exponent, or Gate D PASS.
