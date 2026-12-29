# D-B03 补充工具（原十项悬赏之后的主线成果）

不要重新做已付的 visible polynomial TV estimate 或 hidden sign explicit mismatch。领取 B03 后先看：

- [actual Gaussian marked derivative relative L²](https://github.com/starpacker/TIRG/commit/560ea0b808e2db6cdbc0e6565ed7caf5d381dbdf)：verified observed mark norm p，fixed derivatives relative L² 保 p^{1−ε}，不需 pointwise m lower；
- [visible bandlimited Fourier tests via complex shifts](https://github.com/starpacker/TIRG/commit/a524c749b0cf8e08ee1c556cab35f15230caa7f8)：频带可扩到 o(√log1/p)，真 actual output baseline；
- [product baseline vs actual joint 反例 / H self-test](https://github.com/starpacker/TIRG/commit/0faf13b85a63a90048e8613751ae0b34da7d0832)：product relative L² 不能直接等原 m；针对原 w_A 的 sqrt(H_A) self-weight 可以直接把 pJ response 转为 squared H_A；
- [observed polynomial Gram](https://github.com/starpacker/TIRG/commit/1f8abc6dabe0ed9fc5fec26706fccba638be6cd6)：原 Gaussian noise 对 observed Gram 的固定阶 lower，可在条件 b 下逐用；不是 latent Gram lower。

另外，原 Pε=Vε+Cε+Dε 的 algebra 应整合后再做相对范数。按同一个 cut ν_z 定义真实 time-even/odd m_a,n_a,m_b,n_b，V_o=E m_a⊗E n_b−E n_a⊗E m_b，C_o+D_o=Cov(m_a,n_b)−Cov(n_a,m_b)+explicit mismatch。故总
    P_o = E[m_a⊗n_b−n_a⊗m_b] + explicit mismatch .
product of marginal means 与 covariance subtraction 精确消失；不能先对这两块各自取 product relative norm/TV，再推出 actual joint H。隐藏短块的 explicit sign-mismatch exponential tail 已付。新工具希望把有限可见 polynomial 部分的**联合**项定价为真正 original joint relative L²，而非产出不匹配的 independent product denominator。

若打算替换 conditional polynomial basis，明确究竟是在 latent posterior 上投影还是 observed z 的 trial polynomial；前者的 latent Gram lower 仍未自动支付，后者的 residual 必须保留。真实 p_B 与 J_B 应使用同一原 full movie posterior，不可在加入额外 latent conditioning 后自动保称相等。悬赏验收仍遵循原 B03，没有新增物理预算。
