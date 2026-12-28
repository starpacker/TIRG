# 跨尺度低模矩与真实高频源诊断：既有独立校准静态根

**仅已批准 R3/R4/R5 calibrated 各两根的旧无序静态数据（fine/coarse 同步、4 old chains ×150静态点）。没有运行任何新积分、轨迹、参数干预、时间箭头或确认。** 这是对临界统一矩/源条件的数值预检，非总体、非原零场证书、非 ξ 幂律。所有六 raw 收据 SHA 对照一致，原静态文件未修改。

## 1. 用各 root 自身方差标准化的低可见复模矩

固定 K=9,18,45 的全 cubic orbit 同一状态先平均，不将 orientation 算独立样本。对每 root/δ 定义 P=E_sample|X_k|²，计算 E_sample|X|^m/P^(m/2)，m=2,4,6,8,12。4链 leave-one jackknife 每次重估方差。如下各 R 的两个 fine root×三个 K 的区间为点估计范围（不是统计区间）：

| R | m4 | m6 | m8 | m12 | 最大 m12 chain SE |
|---|---:|---:|---:|---:|---:|
|3|1.9595–2.0461|5.5631–6.6621|19.689–32.916|351.66–2055.54|1670.15|
|4|1.9254–2.0415|5.2553–6.3308|18.252–26.260|382.40–864.23|306.99|
|5|1.9955–2.0571|6.0678–6.5724|25.029–33.633|775.69–2653.13|2229.36|
|标准圆 Gaussian|2|6|24|720|—|

复模四阶看来接近 Gaussian，12阶波动巨大且许多名义超过 Gaussian factorial。Coarse/fine 同一根点估计最大相对差 m4/6/8/12=.0334%/.1053%/.2832%/.9243%，但配对接近不能保证真正连续稳态或总体高尾。零模为实量并另做每 root 去均值（不能用复量 Gaussian factorial 判断），所有结果保留。有限个点及宽 12阶误差既不证统一指数矩上界，也不证亚高斯尾或相关长度次幂。

## 2. 实际径向条件 drift 预检

真实 λ_k(s)=−E[Re(barX_k b_k)|S=s]/s。旧样本用 analytic untamed original calibrated b（native 数学 drift，不调用任何 step），root-specific quantiles [.1,.25,.5,.75,.9,.97,1] 六个 bin（排除最小10%以避除零项）；bin 估计 −Σ Re(barX b)/Σ|X|²，是 power-weighted 条件有效质量平均，不是点态 λ。所有 bin 阈、count、jackknife SE 保留。如真实 λ 递增可提供 factorial moment 结构，然而当前 fine 18个 root×shell 点估计中没有一组全六 bin 单调递增（0/18）。最大末首差：R3 [−.03165,+.21280]，R4 [−.19368,+.39245]，R5 [−.29409,+.63214]；bin SE 最大约.102/.192/.364，故随机波动、相关样本与 finite burn 不能排除真实单调性。不能把0/18当作物理反证，也没有实际总体近似单调的定量下界。

## 3. 真实 b1 的高高/低低/混合 Fourier pair 分解

实际 active b1,k=gΣ_{p+q=k} [(Kp+Kq−Kk)/2] XpXq。固定 high 定义 K>45（跨 R 同一绝对工程阈值），zero leg 单列；LL两个非零低模，LH一高一低，HH两个高模。另按每个固定相机的可见 ±模式集合记录 camera_both/camera_one/camera_none 三类；全 cubic 旋转对每州先平均，分解完全精确。独立 native FFT active drift fixture 在旧静态点上逐 charge 比较，R3/R4/R5 最大误差1.48e−16/6.70e−16/3.93e−16。Power比 E|HH|²/E|b1,total|² **非可加份额**，因为跨类交叉项存在；HH/LL 是直接比。

|R|K9 HH/total (两根)|K18|K45|K45 HH/LL|
|---|---:|---:|---:|---:|
|3|.317/.308|.259/.254|.302/.291|3.24/3.11|
|4|.681/.673|.664/.653|.544/.539|24.12/25.32|
|5|.892/.896|.883/.876|.808/.821|109.49/118.13|

高高强迫 power 随已提供 Fourier 截断盒明显增大，低模边缘 P 变化则小。这是高频瞬时强迫未被忽略的明确名义证据，**不是** 长波观测物理响应随 ξ 的增长，也不能当成一条主导的有号通道。signed Re E[barX b1] 的各类项根间变化、符号冲突，完整每类数值/SE和 total power 保留。静态 centered thermal source (\Re E[\bar X_k(½Σ X_pX_q−m_0 X_k)]/P_k\)，m0 为每 held root constant mean，zero leg 贡献=Cov(X0,|Xk|²)。各类 signed separately，不能把瞬时 X0 删除当作真实均匀补偿。fine A（B 总源同样，全场 k 同 shell）两根 source：

|R|K9|K18|K45|
|---|---:|---:|---:|
|3|+.01740/+.06188|−.01471/+.00889|−.00359/+.01563|
|4|−.03597/−.00037|+.00955/+.01090|+.02377/+.00806|
|5|+.01487/+.00525|+.01248/+.04349|+.04385/+.03151|

真实物理 mass/field compensation α0 与另根 sensitivity 不是从这些静态 ratio 推断；previous cross-fit actual Poisson `ACTUAL_RESPONSE_POSTPROCESS.json` 同 root/K/δ 的结果完整嵌入当前 JSON，未重复拟合。R3 α0 +.1134/−.1104、R4+.09884/−.09708、R5−.13016/−.00687，换根 α0 可覆盖并反转 tiny response，说明目前物理独立 p_R 仍未定。静态 covariance 与 true field-compensated mass-spin susceptibility 保持区别。

完整48 root×K×coarse/fine moment rows（含 zero）、36 radial diagnostics、全 signed source classes、power、chain uncertainty、原收据和原 Poisson 引用。无额外物理积分。下一真实数学条件是 uniform radial conditional monotonicity/approximate bound 与有号 high-mode cancellation/response 的控制，不是追加多根类似样本。Gate D不变。
