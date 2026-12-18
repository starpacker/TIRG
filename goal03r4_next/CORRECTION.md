# 撤回 1461add 的 B 二矩及其派生量

[独立审查](b_noise_review/corrected.py)指出，拒绝余项若用三角不等式分开算，单噪声项二范中 ‖V‖₄ 是一次幂。旧实现把二次幂移到了根号外，低估被动关联价。原 5.5140327321·10⁻⁶ 上端、由此得到的 B 下端、B 试探正交差和宽度 22.97936342 全部撤回。旧运行摘要只用于保留问题来源。A、驱动符号价、B 的一阶矩和事件风险不受此错误影响。

当前[证明第 3 节](b_noise/PROOF.md)把单噪声和纯噪声保留在同一个半轴二矩中。共同反转两腿创新后奇交叉消失。用更新后的表达运行时，旧被动端点断言确实失败。新的独立直接三角界给 m≤3.672183·10⁻⁶，共同半轴给 m≤3.671214·10⁻⁶。后者的原电影 M_B≤5.5142135985·10⁻⁶。原证据 μ≥8.43205617026·10⁻⁶。五项非负级数给 I_B≥.0000257878573521628，宽度 ≤22.97942902。该修正没有使用新样本或任何确认数据。

    python -B -X utf8 goal03r4_next/b_noise/mixed.py
    python -B -X utf8 goal03r4_next/b_noise/edge.py
    python -B -X utf8 goal03r4_next/b_noise_review/corrected.py
    python -B -X utf8 goal03r4_next/b_noise_review/angles.py
    python -B -X utf8 goal03r4_next/second_bounds.py
