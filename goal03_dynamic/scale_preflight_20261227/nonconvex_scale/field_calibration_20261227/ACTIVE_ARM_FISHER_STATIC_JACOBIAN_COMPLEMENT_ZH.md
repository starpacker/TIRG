# 真实正反生成元的逐方向 Jacobian 平方互补与实际相机 arm Fisher 上界

承接 5e67ebc 的真实低模静态 Fisher 控制，以及协作方 Fisher screening 的实际 12×12 auxiliary arm/gauge 接口。本次数学结果把 **实际 reverse drift 的 Jacobian 二阶矩** 完全消去，不需要通过被动 Hessian 代替；又把两个实际 arm 的全文状态初始 score 与静态不可逆流联合定价。只用真实正向漂移与静态量，未获取任何新驻态数据。

## 1. 严格的逐方向平方互补

真实物理 stationary SDE，D 为每坐标扩散常数，s=∇logρ，v=b−Ds，stationarity δ_ρ v=ρ⁻¹ div(ρv)=0。正反与插值漂移 b_a=Ds+a v，a∈[-1,1]，共同密度ρ。设 W=D Ds（即 D Hess logρ）、V=Dv（这里 Dv 表示 Jacobian，不是扩散系数乘 v）。对任意确定单位方向 e，令 s_e=e·s，∂_e v=Ve。对驻态方程微分：

\[
\delta_\rho(Ve)=-v\cdot\nabla s_e=-A s_e .
\]

于是对任意 e,f，
\[
E_\rho[(Ve)\cdot\nabla s_f]=E_\rho[s_f A s_e]
=-E_\rho[s_e A s_f].
\]
特别是逐方向交叉内积严格为零，不需要把各维求和后才抵消。矩阵恒等式
\[
E[V^T W+W^TV]=0,\qquad
\boxed{G_a=E[(Db_a)^T Db_a]=E[W^TW]+a^2E[V^TV].}
\]
因此 G_-=G_+，且所有 |a|≤1 的 G_a≼G_+。对任意 e，B=E(b·e)^2，S=E e^T Db e，G=e^TG_+e，J=D I_e=D E s_e²：
\[
S_a=E e^T Db_a e=a S+(a-1)J,\qquad
E||Ve||²=G-D²E||\nabla s_e||²\le G-J².
\]
最后一项使用 E∂_e s_e=−I_e。此界为真实电流 Jacobian 的确定方向列范数；欲移到行方向必须补实际 curl（已知 Dv−Dv^T=−2g[K,M_φ]），不能把两者无条件等同。

### 可积性闭合
实际有限 Fourier 截断扩散椭圆，正密度ρ平滑。已有实际 E|s|⁴,E|v|⁴ 有限与实际 E||Db e||² 有限。微分平稳 Fokker–Planck 得
\[
L_-s_e=\delta_\rho(Db\,e),
\]
用紧支截断 χ_R²s_e 测试，L_-的对称项为 −D E χ_R²|∇s_e|²，反对称截断项为 E χ_R s_e² v·∇χ_R。后者由四阶矩与 ∇χ_R=O(1/R) 控制，其余截断项用 s_e L²、Db e L² 和 Young 吸收，先得到 E|∇s_e|² 有限，再令 R→∞；故上式内积与交叉抵消有合法截止极限。没有假设实际 active density 强凸或实际 reverse drift 全局线性。

## 2. 双方向全状态 arm 初值 Fisher：仅用静态正向量

设实际 arm 的首次（在 cut 之后）观测延迟 T>0，之后任意数目的真实相机观测 Y。其 full-state likelihood f_a(y|X_0) 使用真实 L_a。选择确定性 h(0)=1,h(T)=0，方向延拓 h(t)e，控制
\[
u_t=(h'(t)e-h(t)Db_a(X_t)e)/\sqrt{2D}.
\]
初始方向在 T 精确消失。对任何后续 movie event F，先条件在 X_T，写 U(t,x)=P^a_{T-t}F(x)，则
\[
\frac{d}{dt}P^a_t[h(t)\partial_e U(t)]
=P^a_t[(h'e-h Db_a e)\cdot\nabla U].
\]
积分从 0 到 T 并使用 h(T)=0，配合 martingale covariation，得到 initial likelihood score 的条件 Bismut 表示（负号与 h(0)=1 相应）：
\[
\partial_e\log f_a(Y|X_0)=-E[\int_0^Tu_t\,dW_t\mid X_0,Y].
\]
上述公式可先用光滑有界 terminal test 作弱 Girsanov/半群分部，乘有界初始 test，空间截断后移除；actual L_a 的 stationary Dirichlet identity 控制 ∫E||∇U||²，Db_a e L² 控制与 ∇U 的乘积。这个证明不要求已知 reverse 的全局 Jacobian 上界，也不需要估计无限长度的整个 movie 的初值切向量。条件 Jensen 后由 stationarity：
\[
\mathcal I_{a,e}(T):=E_\rho E_{f_a}[(\partial_e\log f_a)^2]
\le\frac{1}{2D}\left[\int_0^T(h'^2+G_a(e)h²)dt+S_a\right].
\]
用确定性最优 h(t)=sinh(a_e(T−t))/sinh(a_e T)，a_e=√G。真实 ± 的 G 完全相同，因而
\[
\mathcal I_{+,e}\le [a_e\coth(a_e T)+S]/(2D),
\]
\[
\mathcal I_{-,e}\le [a_e\coth(a_e T)−S−2J]/(2D),
\qquad
\boxed{\bar{\mathcal I}_e=(\mathcal I_++\mathcal I_-)/2
\le[a_e\coth(a_e T)−J]/(2D).}
\]
这条平均适用于同一几何 arm 的两种传播符号，若左右 arm 首次观测延迟不同，各自使用其 T。若 cut 正好带一次独立 Gaussian 读出，该读出在给定 X_0 后与未来独立，其初值 Fisher 直接加 ||C_wh e||²，再对下一次正延迟的读出使用上式。没有给虚拟 cut 增加真实观测。

未知 stationary J 可以夹在纯静态区间
\[
\max\{0,D/\operatorname{Var}(x_e),-B/D-2S\}\le J\le(a_e-S)/2
\]
（Cramér–Rao、真实 E v_e²≥0、前次最优静态 Bismut）。

## 3. 对协作方真实 gauge 量的直接联合定价

实际 latent sign Sgn∈{+,-} 先均匀抽取，给定 cut x 时 hidden z 从真实 k(z|x) 抽取，arm Y 由传播符号的 full-state f_Sgn(y|x,z) 产生。用之前 balanced auxiliary 四项表达式，在物理 D 单位下使用 gauge M=D I。令 \ell=∂_e log f_Sgn。直接化简原 Ae',Ao'：
\[
A_{o,e}'=-E[v_e+D\,Sgn\,\ell\mid x,Y],\qquad
A_{e,e}'=-E[Sgn\,v_e+D\,\ell\mid x,Y].
\]
这里 v、\ell 是实际 full-state、实际 arm 量，不是之前的 integrated regression proxy。先条件在 full X,Sgn，E[\ell|X,Sgn]=0，故两个被投影向量的交叉项完全消失。分别条件 Jensen 得到
\[
E_{\pi(x)m(Y|x)}|A_{o,e}'|²,\ E|A_{e,e}'|²
\le E_\rho v_e² + D²\bar{\mathcal I}_e.
\]
不能分别 loose-bound 两项再重复支付 stationary score；合并 E v_e²=B+2DS+DJ 与上面的双方向 arm Fisher：
\[
E v_e²+D²\bar{\mathcal I}_e
\le B+2DS+\tfrac D2(a_e\coth(a_e T)+J)
\]
\[
\boxed{E|A_{o,e}'|²,\ E|A_{e,e}'|²
\le B+\tfrac74DS+\tfrac14D a_e+\tfrac12D a_e\coth(a_e T).}
\]
只依赖实际正向 B,G,S，恰可用同一批静态诊断预注册量计算；未增加 arrow 采集。真实 t_e=∂_e log k 的 conditional Fisher 为 I_e−I_{marg,e}。因为 E[\ell|X,Sgn]=0，同理实际 balanced conditional arm score Se,So 的二阶矩分别由 I_e−I_marg,e+\bar I_e 控制。将上式用于协作方 Eq.8/13 的四个 cross terms 时仍需控制 **给定相机 x 的 arm 二阶矩乘积** 或四阶矩（无条件 L² 不可直接相乘）。必须保留 odd 传播差、实际 T/κ 缩放、moving reference 分母等条件。上界不自动给 θ。

## 4. 数值负对照与实际尺度解释
确定性解析 OU（不模拟）：二维均匀旋转 OU 共 180 组，精确 endpoint FI≤上述界，浮点最大 excess 7.11e−15；纯可逆 OU 相对误差2.18e−16。非正规二维 OU 24 个正稳定矩阵、480 个正反 endpoint 方向比较；平方互补最大绝对误差 2.22e−15，G_+=G_- 4.44e−15，所有精确 endpoint FI 皆低于界。回归明细 JSON 另存。

重要负对照：κ=1,ω=1,D=1,T=10 的旋转 OU 真实 endpoint FI=2.06115e−9，静态 bound=.20710678。说明静态控制不必捕捉动态切向稳定，不能把该 bound 的常数平台当作真实不衰减，更不能把它的衰减当作未经验证的 θ。真正的下一步为用实际有符号传播切向控制与低模/中间时间频带的时序衰减减少静态残差 a_e−J；这与协作方的真实中性复合源瓶颈一致。物理 white coordinate score 有 σ_phys²/D∼κ² 的因子，不得忽略。

至此：低模 current 与 full forward/reverse arm score 有共同静态证据接口；全部本次核对为代数/解析负对照，零新物理轨迹，不开放确认集，Gate D 不通过。
