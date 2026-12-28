# 原 R3 shared g4 ball + signed source S0 及一次24-control预检
全部原 zero-field r=u=1,H=0,g=.02,R3 原帧距 .004；同一 g4 ρ−g4 L² radius，no physical trajectory/acquisition/confirmation；与独立校准盒不混。
## Joint S0
原12-control M,ell,G,S0 四个 exact Gaussian residual cross-Gram 及 g4 centers 重建。利用实际 S(s)≤min(cap,S0+C_der s)，已证 cap=.440748263061116,C_der=565.493。固定 switch t*，取 S0+C_der s 在[0,t*]，余段用 cap；这是普遍上包，不假定何时真正贴住：
∫₀^h K(h−s)S(s)ds≤ S0 D(t*)+C_der E(t*)+cap(H−D(t*)),
D=∫₀^t* K(h−s)ds，E=∫₀^t* sK(h−s)ds，H=∫₀^h K(h−s)ds。
D 两侧严格有理指数 Taylor；S0 系数取 D_L，正的 interval mismatch 至多 (D_U−D_L) max(0,S0_U)。E 128 cells 每格 s 右端、K 左端的非负上包；tail cap(H_U−D_L)。所以 ell_h≤a ell+b S0+d，a=K_L/h,b=D_L/(2h)，d 严格常数。该同一源组合 R=a ell+b S0 与 M、G 共享 g4 L² 球，按 JOINT_BALL 的 4096 exact rational slabs 价格。取三个数学 switch .0005,.00075,.001（全部报告，均为数学上包，无物理选择），下端分别3.07822645919e−6,3.08832081457e−6,3.06257607376e−6。best .00075，ratio positive full original A c signed pairing ≥.20423549011（20.423549%），较旧20.10333小幅改善。不是 KL 份额或 dominance。
## 一次24控制扩大（负结果）
只将先前已冻结 residual Gaussian variance 排名的 degree≤4 轨道从12扩大到24，minimize variance，权重有理化，重新 exact generator source、完整轨道和 g4 签名均值。没有按物理符号驱动控制选择。
M g4 center −1.7179785040661234e−5，radius 从1.17899247684e−5降到1.13441117459e−5（约3.78%），interval [−2.8523896786601e−5,−5.835673294722e−6]。ell center −.0019415997201663996，radius .000631930042326→.000620454885773（仅1.82%），interval [−.002562054605940,−.001321144834393]。S0 center .004218285429565357，radius .10211568834→.10018662152，interval[−.095968336087452,.104404906946582]。没有大幅改善，与目标相差远，不再扩 controls 或重算 joint。
清楚目标：真实单通道 dominance over residual 需 projected_lower > T_U/2=7.56068598268e−6。数学 sensitivity（不是新证书）：若固定当前12-control centers、correlations、G 与已付 transport fee，仅共同缩 M 和 ell radii，.5× radii→39.75%，.3×→47.80%，.2×→51.72%，需约四分之一原半径（方差约1/16），远高于这次3.78% /1.82%收益。旧 actual KL、指数、Gate D 不变。
