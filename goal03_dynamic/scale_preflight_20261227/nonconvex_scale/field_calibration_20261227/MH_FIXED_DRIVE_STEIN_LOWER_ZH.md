# 真实 MH 固定驱动条件投影：curl 方向 Stein 扣减的严格数值下端

保留冻结 R3、原 123 实模、h=.001、g=.02、被动 Gibbs 制备和真实拒绝。协作者最新 TIRG_Phase03_flow.zip 的 core 复算独立通过（ZIP SHA256 46a61a164f03d4feba2c0f5d613c87e8b875ebeebf1ddf499e2366e79c9dcb5b），A/B 上端 1831.890469341/4881.850156296 μnat，宽 21.565451。协作证明原离散两台第三模增量严格正（全部拒绝的公共对角奇异分量），不等于可测的临界尺度优势。回执 mh_collab_flow_replay.log，未重跑全部 long/full C++ 覆盖。Gate D 未通过。

本轮直接接协作者 math/projection.md 与 math/bridge.md 的固定驱动先验倾斜投影：给出物理 curl Stein 控制的统一定量正扣减，但当前全域保守价太小，不能缩小实际端点。保留这个负结果，不在同一保守全域数字上反复寻优。

## 1. 真实固定驱动
用 112 步被动可逆延拓，正向主动 64 步及末 48 步被动数学延拓；反向整体倒序。R 保留真实门和被拒候选，F,B 为原 Gaussian shift 完整权。M_t 密度 [(1+t)F+(1-t)B]/2，a=(F-B)/[(1+t)F+(1-t)B]，|t|<1。第 56 步第三模自由接受桥 ∇a=2FB/[(1+t)F+(1-t)B]^2 ∇ℓ，ℓ=log(F/B)。拒绝不作自由变量导数。取 v=χ(left)χ(x)χ(right)∇_3 ℓ，χ 在真实 L4≤5 取 1，L4≥6 取零，中间 C1 cubic，非双接受取零。真实相机条件分部给 B_v 条件均值零；可从隐藏方向分数平方价严格扣除 (E_t v·∇a)^2 / E_t[(div_M v)^2+||(Dc)v||²]。这是隐藏价，不是直接相机 KL。

## 2. 正数下端
前一轮真核梯度 b=C_x D−P3 Df_A D，在被动参考双接受时，A,D 为两个完整邻步 proposal 半和半差。给定 x，D=sqrt(h)ζ 与 A=−hG+sqrt(h)η 独立。C=P3(Df_x^*−Df_x)。用精确有理 Fourier real basis 计算 leading bilinear Gaussian Gram V。一实输出 E r^4=3[(tr V)^2+2tr(V²)]，圆对称实对 E||r_pair||^4=8/3 E r^4。裸 Gaussian K+1 的凸范矩上包 π，原 [静态协方差界](https://github.com/starpacker/TIRG/blob/750df7aff2188db2862f82d19abc29cffd65a97e/goal03r3/visible/shift/proof.md) 1/(Q_i+3.36944/2) 给下端。
Eπ||C||HS²≥3.002993783301；Eπ,ζ||Cζ||⁴≤21.791598008531。两个真实拒绝联合概率≤2sqrt(.008767/2)=.132416012。leading curl 平方扣拒绝四范价格后≥.0013043012024779；drift 及二次修正范数≤.015846825，反三角得双接受被动梯度平方下端 .000410803416756。

原保护时钟正部 S(.30)≤.000000484062，取 clock cap .33, score cap 4.01，用停止指数鞅而非条件 Gaussian，双边时钟/得分坏事件≤5.276027e−5。局部 L4 cutoff 坏概率≤4.244021e−8。上一轮真实被动梯度四范≤.160364701 支付这些坏事件；好事件梯度平方≥.000223930805152。两权 F,B≥exp(−4.34)，且 FB/[(1+t)F+(1−t)B]≥min(F,B)/2，白化噪声 ν 由冻结 anchor exact。统一倾斜 Stein 分子 E_t[v·∇a]≥3.26461280411857e−10。

在 cutoff 支撑上局部场 L4≤6，||G||≤900、||DG||≤2300、||f||≤648、||Df||≤216（N123、Kmax81、Fourier Cauchy）；两侧真实接受 proposal/gate score 合计物理范 <10^5，白化<1500。||v||≤30，|div v|<1（真实第三 Hessian 与 cutoff 投影导数），分母≤2.1e9。得到 |t|<1 的统一可证平方扣减 ≥5.07509e−29。它远小于当前精度，不能据此减少总体 KL 或宣布 Gate D。

## 3. 决策
实际固定驱动原 MH 上联合 curl 试探严格正效益得到定量验证，同时确认使用极端场范数与全路径 harmonic floor 的粗价严重低估。后续应按典型加权重叠、共同桥条件 covariance-resolvent、协作者二三副本高斯重叠矩定价；已归档回执不足以直接算齐这些矩。不重复从旧 KL 扣极小价，不新增未批准物理轨迹。真实拒绝应处理边缘原子，不裸付被拒候选的奇异导数。

复算 python -B mh_curl_projection_lower.py；无新增随机事件。
