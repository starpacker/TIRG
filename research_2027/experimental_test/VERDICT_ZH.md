# 冻结 01 的最终裁决，主预言失败，迁移预言失败

在[预注册](https://github.com/starpacker/TIRG/commit/a4f0418b1212ff4c12a7bdc00be5c98ee83bce32)并[锁定 30 ms](https://github.com/starpacker/TIRG/commit/b64f1fade8959c2f07eb9a8b2447c4fa801d42d2)后才读取去膜组。python frozen.py de、python extract.py de 均直接运行，无格式更改。有效格式 56/56。原始数据来自 [Kage 等](https://zenodo.org/records/15098911)。

|条件|事先门槛|实际|判决|
|---|---:|---:|---|
|活体，预设网格|24/46|33/46|单组达到|
|去膜再激活，预设网格|29/56|15/56|未达，故两组主预言失败|
|去膜再激活，活体锁定的 30 ms|14/56|0/56|迁移失败|

[活体逐条](out/live_all.csv)和[去膜逐条](out/de_all.csv)中的 pass 是单记录结论，按全族 61200 项控制。未过不能判平衡。去膜组事后最好的共同时距是 14 帧 70 ms，仍只有 4/56 条。这不是对迁移的补考。两组来自有限场次且有人工选择。不能将个案相加宣传为跨处理预言通过，不能仅据通过比例的差异断言物理耗散降低。

[去膜校验和、全时距通过数](out/de_summary.json)。任何方法扩展、诊断或其他对照均须单列，不得覆盖此结论。
