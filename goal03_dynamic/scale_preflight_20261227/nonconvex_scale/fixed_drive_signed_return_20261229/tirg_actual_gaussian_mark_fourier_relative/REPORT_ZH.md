# 实际 observed Gaussian mark 的相对 L² Fourier 乘子：复平移拓展有限多项式

接续 tirg_actual_gaussian_mark_relative_derivative。原白化 Y=X+N，N 标准独立 Gaussian，实际 latent law ν 任意，m=ν*φ。|g|≤1，M=(gν)*φ，p=||M/m||₂,m。目标是在不使用 latent mark norm 或密度逐点下界的情况下，控制真实 visible non-polynomial Fourier test。此处只对固定真实基准 m 成立。

## 1. 复平移 Hilbert 三线 lemma

任意实单位向量 e，F(z)(y)=M(y+ze)/m(y) 是 L²(m)-valued entire（scalar test 或局部 dominated analytic；先在 compact z 区域按 Gaussian exponential moments 定价）。z=a+i b 时，|φ(N+a+i b)|=e^(b²/2)φ(N+a)，故
    ||F(a+ib)||₂ ≤ exp((a²+b²)/2)
（二阶 Gaussian shift Rényi，真实 ν 被 data processing 消去）。在下边实轴，用已有 observed p-bound：
    ||F(a)||₂ ≤ p^(1−1/q) exp((q+1)a²/4), q>1.
取 c=(q+1)/4≥1/2，G(z)=exp(−c z²)F(z)。在 strip 0≤Im z≤B，
    sup_a ||G(a)||₂≤p^(1−1/q),
    sup_a ||G(a+iB)||₂≤exp((c+1/2)B²).
条带内增长有界，应用 scalar three-lines 于任意 unit Hilbert test（再 supremum）：
    ||F(ib)||₂ ≤ p^[(1−1/q)(1−b/B)] exp[(c+1/2)Bb−c b²],
    0≤b≤B.
p=0 则 M=0 entirety，无需 ln p。

## 2. 实际 latent Fourier mark

直接 Gaussian identity
    E[g(X)e^(i b e·X)|Y]
       =exp(−b²/2) exp(i b e·Y) M(Y+i b e)/m(Y).
故严格
    **||E[g e^(i ξ·X)|Y]||₂
       ≤ p^[(1−1/q)(1−|ξ|/B)] exp[(q+3)|ξ|(B−|ξ|)/4]**
对任意 q>1,B≥|ξ|。固定频带 |ξ|≤K、任意 ε>0，取 q 与 B/K 足够大，即得 C_{K,ε} p^(1−ε)。这不需要多项式 finite-order，也不使用 latent X moments。对于 p=0 结果零（Gaussian convolution injective 或直接 F entire）。
更定量地令 L=log(1/p)，取 B≈sqrt(L/q)，q≈(1+L/(1+K²))^(1/3)（足够大 L/K²，B≥K），可从 exponent 直接上包为
    p exp[C (1+K)^(2/3)(1+L)^(2/3)]
（还可取常数1的平凡界）。所以只要 K=o(sqrt(L))，损失是 exp(o(L))，而不是 polynomial ε 的固定损失。没有声称任意高带宽均可。

## 3. 可积分 visible feature

若 actual test ψ(X)=∫_{|ξ|≤K} e^{i ξ·X} dα(ξ)，signed finite Fourier measure，直接 Minkowski 得
    ||E[g ψ(X)|Y]||₂ ≤ ||α||TV ×上述统一 bound。
二阶 product w E[ψ|Y] ≤p ||α||TV。故真 marked conditional covariance of bandlimited visible feature 在实际 m 下的 relative L² 支付可保留 p ξ_crit^{o(1)}，前提 p finite-power lower、K=o(sqrt(log1/p))、||α||TV subpower。
如果原实际 nonlinear reached feature 可被此类 ψ approximated，必须**另行证明 residual 在同一实际 Marked form 的误差**；普通函数近似误差并不自动乘 p。不能随意截去 Fourier tail 再声称 subpower。与扩展真实窗口 variable V 的情形同前：Gaussian noise independent、同一个 joint baseline m(Y,V)、p 必须是该实际输出上的小 observed norm，不将 hidden V 当作额外相机。
 
以上 relative L² bounds 给 finite visible polynomial/analytic nonpolynomial block 的可用数学工具。实际 C_o+D_o hidden residual、真实 measured p_BJ_B joint matching、KL critical 其他必要项未完成，不是 Gate D PASS，无新 physical samples。
