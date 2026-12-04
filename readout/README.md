# MRPC 四叠层 Lu NINO 离线前端

在 CEE 使用 Python 3.6.8。发布包含前端模型、选条和校正工具，以及兼容 v2 的实现。冻结 v2 波形、微观库和运行时依赖仍从各自的只读归档读取。

```sh
release=/public/home/zhouyingjie/software/macro/MRPCSim/mrpcsim_releases/signals_v3_4stack_v3_1
/usr/bin/python3 -E -S -B "$release/launch.py" info
/usr/bin/python3 -E -S -B "$release/launch.py" verify
/usr/bin/python3 -E -S -B "$release/launch.py" tune-v3 --help
/usr/bin/python3 -E -S -B "$release/launch.py" tune-v2 --help
```

`tune-v3` 读取单一端接的 v2 原始波形分片，处理全部九条双端信道。默认用双端平均 TOT 最大且两端 TOT 有效的条重建时间。效率分母包含所有通过几何条件的事例，双端触发分子与合格 TOT 时间样本分别计数。时间分辨率及校正保留率按输出中的连续块两个方向及偶训奇测分别读取，训练样本不足或 TOT 不可辨识时会留下原因。G1–G4 使用档案波形的显式 `amp_scale=20` 定标。G5 保留旧 v2 线性前端与旧标定口径。

验证采用同一组 `inclined IDs 0–4999`。5,000 条中，`50 ≤ z ≤ 370 mm` 选出 3,828 条，再加 `5.5 ≤ x ≤ 92.5 mm` 选出 3,403 条。旧 v2 的全量紧凑观测归约与原始波形回放各自保留回归证据。验证产物、裸父账目和独立审计 SHA256 记录于发布清单。科学资格及 43 Ω 实测异常完全解释标志保持为 false。


在 v3.1 中，解析 NINO 数字宽度越过原始采样窗口时继续保留。若最后采样仍高于阈值，模拟宽用末采样计算，为该尾段的窗口内观测下界。输出记录模拟右触和数字越窗的信道数。真实左触无前沿仍无有效 TOT。
