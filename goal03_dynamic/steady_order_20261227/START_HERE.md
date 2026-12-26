# TIRG 固定稳态五帧排序 — 服务器接续入口

**I_A < I_B 条件认证通过。** A ≤ 50.16685 μnat，B ≥ 50.73070 μnat。本结果不表示 Gate D 或临界标度通过。

本提交含 35 个逐块 SHA 认证的二进制传输片段、完整研究代码和正式终验回执的可复现数据包。运行（在干净 checkout 中）：

```bash
python3 goal03_dynamic/steady_order_20261227/unpack_replay.py
```

脚本恢复 2781 个文件，并独立验证所有恢复文件、1536 个新计数块、384 个旧统计回执、两套统计归约和最终数值排序；不会运行新采样。只省略 144 个大体积探索性数组及中间矩阵缓存（**不是终验收据**），路径清单在恢复后 EXPLORATORY_ARRAYS_OMITTED.txt 中。完整本地归档另有备份。原冻结的数学报告、审计、算法、代码及负结果保留。运行时共享库需按原脚本编译。

[终验报告](tirg-direct-rank-20261227/TERMINAL_REPORT_ZH.md) · [终验价格](tirg-direct-rank-20261227/joint_terminal_third_tail_price.json) · [下一步讨论方案](NEXT_STEP_ZH.md)。

父基线 ca938c0baba9064417839cfa5b2343be4fcce053。此独立分支不改 main 或其他研究分支。
