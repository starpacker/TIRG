# 原 A 四个相机兼容平面 p 通道：实际无序静态旧根的第二控制复核
只用已批准 R3/R4/R5 每两根 coarse/fine 的 SHA256 原始无序 static full state，未取得新数据，未读取时间方向。四个 triads 由原 physical Gaussian A closure 的 exact Wick grouping 冻结，使用完整立方轨道均值（同总体对称，不增加实际 camera budget）。不是完整真实相机数据。

每 triad T=Re(X_i X_j X_k) 的全部 leg 非零，无反号 Wick pair，Gaussian ψ=T/(a_i+a_j+a_k)。真实 stationary E T=E[δb·∇ψ]，将 control split 成 R_P + R_A（保守和活动）。再构造实际连续 L R_P、L R_A：真实 quartic directional derivative、Laplacian trace −uN X_i、二次 active 导数与 product cross 全部保留。R3 确定性实 Fourier 方向双差分验证 L R_P,R_A 最大误差 **5.01e−11**。在另一根 fine 上仅以瞬时 centered variance 最小化拟合三控制 [raw−R_P−R_A, L R_P, L R_A]，原样 held-root coarse/fine 验证；不按 triad 符号选模型。第二 control 相比第一实际 held instantaneous variance 下降 **2.03–7.58×**（跨24项）。

把 held triad point 除 Gaussian 弱 stationary 预测得到 ratio。将这些 ratio 乘原 four signed Gaussian static channels 的系数，仅作 sensitivity diagnostic（不能以 Gaussian kernel 代替真实 Hodge/传播）。fine 两根：
| R | 四项第二控制 ratio | Gaussian kernel nominal sum (含 g²) |
|---|---|---:|
|3 root0| .59,.45,.39,−.61 | 1.168e−6 ±1.450e−6 |
|3 root1|1.41,1.44,1.80,3.37| 3.083e−6 ±.832e−6 |
|4 root0|.48,.40,−.14,−2.72| .960e−6 ±1.753e−6 |
|4 root1|1.88,1.59,2.48,4.61| 2.535e−6 ±.372e−6 |
|5 root0|2.35,2.12,3.31,5.54| 2.679e−6 ±.816e−6 |
|5 root1|1.17,.75,1.06,.75| 1.101e−6 ±.924e−6 |

所有6/6合并 nominal 正，R5 两根四通道 8/8 nominal 同号（第一 control 的第二根最后一项负）。但最弱根不排零；chain jackknife 是 finite-step nominal SE，不是严格总体 CI。更重要的是 actual high-mode χ/V projection 与 Gaussian kernel 的差未付款，因此**这不是实际 A 的静态符号或 full film KL**。另一个 actual even passive independent strict inverse audit 的全部 conservative intervals 仍过0，保留。禁止依据这些 nominal 点宣布实际 p or Jp 主导或 Gate D PASS。
复算 static_A_channel_physical_diagnostic.py/static_A_channel_second_control.py 与 JSON；全部物理数据保持静态无序。
