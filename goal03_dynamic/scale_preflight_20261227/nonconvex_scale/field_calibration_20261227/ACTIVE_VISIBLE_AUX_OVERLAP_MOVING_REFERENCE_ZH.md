# Balanced-sign 辅助臂的平方判据：不需一致 overlap 下界，显式支付 moving reference

接续实际 collaborator visible.md 与本分支 5d1df37 的 balanced odd 展开。此处处理原本留空的**同号辅助混合分母**，并给出完整 endpoint 方向标签二矩 J 的确定性转移。它不假设两个 moving square-root derivative 自动抵消；也不是已经得到实际固定驱动负幂。

## 1. 一个时刻的真实 shared-sign law

令 ν(dx,dy,dz)=π(dx) m_f(dy|x)m_g(dz|x)，两臂在给定共同 x 后独立。设 u=r_f,v=r_g，均在[-1,1]，且各自 conditional 平均0。定义
  w_+=(1+u)(1+v)/2, w_-=(1−u)(1−v)/2,
  w=w_++w_-=1+uv.
将原 two-sign auxiliary densities 写为 C_±=2∫π m_f m_g w_±（对 x 积分）。R_t=(C_++C_-)/2 是真实 shared-sign mixture 的 movie 边缘，D_t=(C_+−C_-)/2。设 K_± 为协作方实际 antisymmetric drift×score pairing（可先 exact gauge），则
  dot D_t=∫ν(dx|movie) H_odd, H_odd=w_+K_+−w_-K_-，
  dot R_t=∫ν(dx|movie) H_even, H_even=w_+K_++w_-K_-.
严格说这里均是相对于同一时刻 ν_movie 的 Radon–Nikodym density；不对 ν 求导，而使用已证明的实际 auxiliary derivative。定义带 sign 的概率 `Qhat(dx,dy,dz,ε)=ν w_ε`，其无 sign law Q=νw。若 w=0，H_even,H_odd 同时为0，约定比值0。

对 0<η<1，good set w≥η 直接使用前文 odd cancellation：
  ∫_good H_odd²/w dν ≤ η^{-1}||H_odd||²_{L²(ν)}.
坏 overlap B={w<η}，Weighted Cauchy:
  H_odd²/w ≤Σ w_ε K_ε²。
所以对于任意 p>2，s=1−2/p，
  ∫_B H_odd²/w dν ≤ ||K||²_{L^p(Qhat)} Q(B)^s.
坏集合要求 u,v 相反且 |uv|>1−η。保留共享 x 的条件独立性，
  Q(B)≤η ν(B)≤η min(1,E_π[M_f(x)M_g(x)]/(1−η)²),
其中 M_f(x)=E_{m_f|x}r_f²，不能将 E of product 擅换 product of E。

定义 L_p=||K||_{L^p(Qhat)}、O_2=||H_odd||_{L²(ν)}。条件 Jensen 在**同一时刻** marginalize x 后得到
  ||dot D_t/√R_t||²_{L²(movie Lebesgue)}
  ≤ O_2²/η + L_p² [η min(1,E_π M_f M_g/(1−η)²)]^s.
没有要求 w 统一大于某常数。这是实际 shared sign moving reference 的加权 squared norm，不是 endpoint reference。

## 2. 支付 moving reference 得到真正 endpoint J_mov

定义电影边缘 r_t=D_t/R_t，q_t=D_t/√R_t=√R_t r_t。由两条辅助路径交叉换端点，R_0=R_T=m=(p+q)/2，r_T=−r_0=±δ，其中 δ=(p−q)/(p+q)。因此 ||q_T−q_0||₂=2 sqrt(J_mov)，J_mov=E_m δ²。直接微分在正密度区：
  dot q_t = dot D_t/√R_t − (1/2) r_t dot R_t/√R_t.
故真正 endpoint 上界
  sqrt(J_mov) ≤ (1/2)∫||dot D/√R||₂ dt
                   +(1/4)∫||r_t dot R/√R||₂ dt.
后项是 moving reference 的必付成本，不能以 odd cancellation 为由删除。

它无需新密度下界。latent shared sign posterior mean r_lat=(u+v)/(1+uv)。边缘 r_t=E_Q[r_lat|movie]，于是 
  E_R r_t² ≤ E_ν (u+v)²/(1+uv) ≤2 E_π(M_f+M_g).
最后一个 pointwise 不等式：uv≥0 时 denominator≥1 且 (u+v)²≤2(u²+v²)；uv<0 时 (u+v)²/(1+uv)≤u²+v²（因为 u²+v²≤2）。r_t 本身绝对值≤1。又 dot R/R=E_Qhat[K_ε|movie]，故
  ||r_t dot R/√R||²₂
    =E_R[r_t²(dot R/R)²]
    ≤ L_p² [min(1,2 E_π(M_f+M_g))]^s.

组合 §1、§2，给出 complete deterministic endpoint bound：
  sqrt(J_mov) ≤∫ [ .5 sqrt(O_2²/η+L_p²[η min(1,E_π M_fM_g/(1−η)²)]^s)
           +.25 L_p [min(1,2 E_π(M_f+M_g))]^{s/2} ] dt.
η 可随时间或参数选择，所有矩必须在同一真实辅助路径卷取。弱定义可对严格正密度加小量/截断并以 L² 绝对连续或积分界取极限；Gaussian 相机在有限盒通常有严格正边缘密度。

## 3. 对 actual negative-power 目标的条件

若实际 macro gap 内一致 O_2=O(b^-k), L_p=O(b^ell), E(M_f+M_g)=O(b^-m)，不依赖 product gain 的保守选择 η=b^-γ, γ=2(k+ell)/(1+s)（k+ell>0）：
  sqrt(J_mov) 的第一积分被积界 = O(b^{-(s k−ell)/(1+s)}),
  moving reference = O(b^{ell−m s/2}).
所以需 s k>ell 且 m s/2>ell，再付真实记录时长。若条件 product E M_f M_g 有独立衰减，可加强 good/bad 代价。因为 J_mov 是方向标签后验二矩，配合上游 KL tail conversion 可以给真实电影检测界；未认证实际 whitened 高阶矩或 tail 时，不把它直接宣布为 KL 全链。

与 collaborator visible.md Eq13/14 的区别：这里用 D/√R 的 chord 微分而非分别 sqrt(C_±)，精确支付 moving reference，且可以直接使用新 odd numerator；不需要 uniform overlap floor。仍缺 O_2、arm M_f/M_g、L_p 的真实 scale 界。纯确定性转移，未作物理采样、θ>0 和 Gate D 均未通过。
