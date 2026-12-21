# 从稳态模态电流到原相机的方向 KL

**原三维单一连续稳态开发盒中，相机 A 的概率流在相邻帧仍可见。计入测量噪声后，每五帧的正反 KL 至少为 \(1.11717\,10^{-10}\) nat。** 这是条件总体下界，超过此前[五帧曲率下界](../density_stationary/REPORT.md) 21037 倍。实际 KL 没有改变。原固定观测资源、物理生成元、驱动 .02、帧距 .004 均相同。

## 1　从真实动量选择到电影

A 无闭合三角。共振 \(a+c+2d=0\) 使 \(g=X_aX_d^2\) 能读到 \(f=X_c\) 的有向流。相机中 d 取原 b 模的共轭。使用原五帧加噪坐标组成 \(\widehat g,\widehat f\)，取
\[
 O=\tfrac14\sum_{j=0}^3\Re(\widehat g_j\widehat f_{j+1}-
                      \widehat f_j\widehat g_{j+1}).
\]
这是附加可检验统计量，不替换预注册 KL。端点功率的均值差在稳态必为零，这个反序差避免了该退化。四个增量允许完全相关。平稳性、跨帧独立传感器和圆噪声纯幂零均值给 \(E O=H(.004)\)。

|层次|结果|复算证据|
|---|---:|---|
|c 模反序差的半斜率，微单位|[3.10216630,10.55972094]|[稳态约束](../density_phase_current/REPORT.md)|
|合并时间积分后的同刻项，\(10^6/(2K(h))\) 单位|[2.890436,11.819159]|[全表独立核验](../density_phase_lag_audit/PROOF.md)|
|同一单位下的双积分绝对余项|≤1.493230|[前向全格](../density_phase_force/PROOF.md)、[逆端点](../density_phase_reverse/PROOF.md)|
|四邻差平均的真实均值|[9.11706795,86.86612639] × \(10^{-9}\)|[完整传播](../density_phase_lag/REPORT.md)|
|有噪二矩|≤\(1.488054\,10^{-6}\)|[鞅与噪声](../density_phase_variance/PROOF.md)|

二矩另用[独立展开](denom.py)核对。沿用[原 12 个分帧漂移余项](../density_odd_kl/PROOF.md)按幂分组，四邻差共有 340 个非空分组。逐单项展开和复高斯配对核逐组相同，得二矩上端 \(3.752262\,10^{-6}\)，单用此证据下界也有 \(4.43044\,10^{-11}\) nat。内侧两边与外侧两边的结果也保存在 [second.json](second.json)。二矩较紧的证明利用连续动力学、预测鞅的时间正交和真实稳态功率混合矩，合并读出噪声时保留相邻边共享的端点。

## 2　真实观测边缘的含义

令 P 为五帧观测律，Q 为时间倒放律，\(M=(P+Q)/2\)，\(x=(dP-dQ)/(dP+dQ)\)。由于倒放把 O 和 x 同时反号，
\[
 D(P\Vert Q)=2E_M[x\,\mathrm{atanh}(x)]
 \ge 2E_M x^2\ge \frac{2(E_P O)^2}{E_P O^2}.
\]
不需线性化观测似然或令隐藏投影误差为零。按[全精度回执](latest.json)，合入[原上端](../density_movie_sector/REPORT.md)和当时 B 下端后
\[
 I_A\in[1.11717655\,10^{-10},.001321828],\quad
 I_B\in[2.53460513\,10^{-6},.001400197],\quad
 R=\log I_A-2\log I_B\in[-9.772762,19.142206].
\]
按完整精度的 \(W_R\) 上端为 28.914967，A 贡献 16.286307，B 贡献 12.628661。[早期保守行](checked.json)单用 340 组二矩，宽度为 29.839857 以内。

## 3　误差与边界

这次 A 的新下端不使用新抽样。上述 A/B 组合沿用包括前期比较的条件失败上端 .01603135127514。截断和内部积分由带号稳态逆、有限阶精确收缩及真实双积分余项控制，外层由稳态密度、真实动力学和噪声二矩不等式控制。未估计未知归一常数。算术继承上游条件，尤其高阶射入的 binary64 保护。原始时间步不等于辅助八格积分。后者已付费，前者还需与 MH 过程比较。连续启动的对比宽度无穷，离散 MH 启动的宽度上端 22.185288 不变。时间步与初态的分项差在回执中均跨零。

依然只能判 INCONCLUSIVE。未测定临界指数，未把单段 KL 当作连续时间检测成本，未满足重开条件。未打开确认集，未新增轨迹。

~~~powershell
python -B -X utf8 goal03_dynamic/density_phase_lag/verify.py
python -B -X utf8 goal03_dynamic/density_phase_variance/main.py
python -B -X utf8 goal03_dynamic/density_phase_variance/verify.py
python -B -X utf8 goal03_dynamic/density_phase_movie/denom.py
python -B -X utf8 goal03_dynamic/density_phase_movie/reprice.py
~~~

完整高阶重放见[同刻源与传递程序](../density_phase_lag/REPORT.md)，四邻差二矩所需的额外矩生成见[二矩证明](../density_phase_variance/PROOF.md)。
