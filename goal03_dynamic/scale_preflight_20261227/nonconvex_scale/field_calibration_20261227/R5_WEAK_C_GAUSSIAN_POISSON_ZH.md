# 独立 R5 连续模型：简单 primal 的弱 C 精确 Gaussian 验证

仅原独立校准的偶被动 Gibbs 参考；所有物理采样停止、确认集封存。并不是原始离散 MH、实际有限主动强度 KL 或临界指数证书。

采用已保存的简单 Gaussian OU primal 与两个旧冻结21项 high-only χ，保持原三相机腿和完整48空间群。真实弱 C 恒等式
C=E[(β+∇χ)·(f∇c−c∇f−∇ψ_G)]。
在归一化 camera Fourier 坐标 z=X_k/S、B closure[-1,1,1]，ψ_G=a f_i c+b c，a=(ω−2λ_i)/(ω+2λ_i)，b=4D_i(1+2a)/ω。所有项是四次/六次 Fourier 多项式。精确分数存储冻结 dual 及 camera 参数，全部空间轨道后再合并；真实复杂 Fourier 直接函数独立 fixture ≤1.85e−17。

|B pair|Gaussian mean|Gaussian SD（两冻结 dual）|
|--|--:|--:|
|2|−.1633326446|.94247/.94263|
|4|−.1778439849|.99305/.99213|
|5|+.3398512618|1.05962/1.06189|

完整有号 Gaussian 真实密度 CV 1.428481 转移仍全部跨零，**直接转移失败**。不可把近似 Gaussian 均值当实际总体。

下一步以真实 Gibbs 零均值控制 L_pφ 引入 Gaussian Poisson inverse：对每个 Wick 单项除以负谱和 λ_t。严格
E_mu C=c−E_mu[(L_p−L_G)φ]。
匹配平均场质量下 (L_p−L_G)φ 的线性项 ℓ=m−r−uΣs/2≈−.001760；余项为真正 Wick cubic drift 与导数乘积。跨 contractions 0,1,2,3 分开。初始 exact unsym envelope 对 pair2、根0将 SD .94247 降至 .25814；mean≈−.15174，整体仍跨零。进一步保留实际 symmetric overlap 结构，通过 residual T 与插入 G=2或3条腿的共同 charge 匹配，分类对称重合0/1/2/3，避免枚举高达 degree8 的所有元组。独立小格 6项完整枚举核对；大格 exact integer和 guarded long-double正在计算。保留所有失败与数值误差，不将尚未完成的整体残差当作最终结论。

实际 b、a_w 的 Gaussian 及真实密度转移单独计算；该阶段仅推进 signed C 的均值，不证明三个残差同时达标，更不宣称 Gate D。
