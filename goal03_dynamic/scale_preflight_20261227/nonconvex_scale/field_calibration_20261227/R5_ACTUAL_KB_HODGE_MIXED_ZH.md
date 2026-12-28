# R5 完整静态弱系数：保留附加秩之间的有号 Wick 内积

前一轮 94361a1 已严格证明 pair5 的两个冻结根为正。此前 C 的高阶 Poisson 残差按相同 Wick 阶数、不同附加卷积秩的三角不等式估计；现在显式计算秩间交叉，保持有号项。混合有序张量叠加的公式按共享变量数 t 组织，使用组合因子 C(G,t)C(k,J−t)/C(n,J)；对六个独立小张量以精确有理数穷举核验。实际 515 模 Fourier 模型输入有理，native long-double signed 绝对质量保护随输出给出。两种独立根的 C 共用同一高模 Gaussian 势，a 的低模误差仍分别计价。二进制物理参数与理想 OU 率偏差维持原严格价格，未混入其他协议。

| 根 | pair2 | pair4 | pair5 |
|---|---|---|---|
| 0 | [-.32155350,.02293667] | [-.32342487,-.01063801] | [.16354116,.47752940] |
| 1 | [-.32150653,.02284709] | [-.32336812,-.01070367] | [.16359973,.47749127] |

完整静态弱系数由 2/6 增至 4/6 严格排零。pair2 仍未判定。此前 and current C 与完整 K_B 的区间均有独立 ledger；不能用 C 排零代替完整 K_B，不能称为有限驱动 KL、跨尺度指数或 Gate D PASS。未新购轨迹，未开启确认数据。

复算：`g++ -O3 -std=c++17 passive_R5_weak_C_mixed_overlap.cpp -o passive_R5_weak_C_mixed_overlap && python passive_R5_weak_C_hodge_cross_exact.py && python passive_R5_C_hodge_mixed_assemble.py`。输出以 JSON 全精度为准。
