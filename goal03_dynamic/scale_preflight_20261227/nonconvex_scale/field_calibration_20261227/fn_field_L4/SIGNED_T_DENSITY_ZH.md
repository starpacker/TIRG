# Signed static T 日志密度 proxy：额外改善有限（保留负结果）

## 一阶 signed covariance
复用冻结 T quartic expression，exact Fourier Wick expansion degree2有21 terms、degree4有2412 terms。以 source Gaussian precision K+c，L=b∫:x²:−1/24∫:x⁴:（centered），精确正交内积给 E[T L]，其中 L 同 Wick monomial coefficient 是 b 或−1/24乘其 permutation multiplicity。所有 T term momentum conservation 逐项检查。SIGNED_T_DENSITY.json 保存 c1.3..3.5 全部值。

简单 Taylor residual R=e^L−1−L≥0，R≤κ2(M)L²，ER≥max(0,E L²/2+E L³/6)，故 SD(R)≤sqrt(κ2(M)² E L⁴−ER_lower²)；此界在 c2.7 μT下界.00240163，若仅以原 rejection mean 与 pointwise density cap / CV 去估计 E[β T D] 则 accepted T 下界最多.00107719，差于已有.00162649，不能采用。

更好的 density projection：D=e^L/E e^L，L e^L≥L+L²+L³/2 对所有实 L 成立（负 L 时 e^L≤二阶 Taylor，正 L 时反向）。因此 E[D L]≥(v2+v3/2)/Z_upper（若分子负则用 Z_lower）。任意正 a，E[D−1−aL]²≤CV²−2a E[D L]_lower+a² v2；a 由下界/variance 独立提出，数学证书不需要 a 最优。于是 Eμ T≥Eν T+a Eν T L−σ_T SD(residual)。在 c2.4，a=.6197029271843765，exact TL covariance−.00015930130959533278，density residual SD≤.18336699046704752，得到 μT≥.0024291594052760525，比原未接受 static lower .002402785 仅略好。不能直接推断 accepted T。

## Harmonic rejection-weighted exact moment
原 MALA log gate exact decomposition，d=y−x:
 ell = avg(x d³/12+d⁴/24) −h/4(||G(y)||²−||G(x)||²)。
在 linear reference y_l=(1−hQ)x+eta，ell_h=−h/4(||Q y_l||²−||Q x||²)。处理 T²-weighted harmonic moment：条件 eta 后，ell_h=A(x)+linear eta+centered quadratic eta，正交，A=a0+Σ a_i x_i x_{−i}。Eν[T² A²] 由 diagonal Gaussian quadratic tilt E[T² exp(λA)] 的二阶系数 exact；协方差 s_i/(1−2λ a_i s_i)，用原 quartic T raw monomials 的内部 Wick pairing，所有系数截 λ²，有理数 exact；norm 乘 determinant exp 的 λ² 系数。eta 线性方差项为 diagonal quadratic source，使用同算法 λ一阶；eta quadratic noise 方差常数 exact。无 MC 或数值采样。
c2.5 给 ||T ell_h||₂≤.0004968892483655579，条件 mean norm约.0001311。对 harmonic surrogate，一侧正部 inequality E_eta(-ell_h)_+≤(sqrt(E_eta ell_h²)−E_eta ell_h)/2；用 |T| 及 Gaussian CV transfer 产生 .000322 左右 rejection price，但这是 linear harmonic reference only，真实 quartic defect、nonlinear QG 及 mean shift 尚未扣除；不能声称原 accepted T 已到 .0023。已有真实 one-edge stronger J/h proof 不受影响。无新增实验/Git。
