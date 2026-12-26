# Cross-scan spot screen · 跨扫描寻峰初筛

[English overview](../README.md) · [中文概览](../README.zh-CN.md) · [Integration](run.md)

An experimental, read-only check for patterns in a list of harvested spots. It does not read detector pixels, launch instrument software or change a workflow. A candidate is a lead for inspection. The effect on integration remains unverified.

这项实验性检查只读取已记录的寻峰信息，寻找多次扫描中重复出现的几何偏移。它不读像素、不启动仪器软件、不修改精修流程。候选信号需要人工检查，不能用来认定成因或判断积分是否受影响。

## Try two simulated scans · 模拟试跑

Install the current source with the `review` extra. In a separate private directory, run

从当前源码安装 `.[review]`，在独立的私有目录运行

~~~shell
python -m scxrd_flow screen spot-example --demo
python -m scxrd_flow screen spot-example --verify
~~~

Read `spot-example/result.json`. The 24 generated spots include two scans of six grid nodes with a known shift of 0.16 along the first index. Expect 12 matches, one repeated offset and `review_required`. Results contain local coordinates and source line numbers. Keep them private.

示例在两个扫描中各生成 6 个主点和 6 个偏移点。第一维预设偏移 0.16，预期识别 12 组匹配和一个重复偏移候选。输出为 `review_required`。本地结果含坐标及来源行号，请勿上传。

## Read a local integration · 读取本地积分记录

Use a fresh indexing run from this workflow. Keep the SHA-256 of its completed `step-01.json` independently when you accept the integration. Replace `SHA256` below with that 64-character value. Use a separate output folder. Verification uses the same run and digest, even if later stages have been added.

使用本工作流重新定胞并完成积分的运行目录。接受积分时，单独保存 `step-01.json` 的 SHA-256。把以下 `SHA256` 换成当时保存的 64 位摘要。输出目录必须独立。复核时仍需原运行目录和原摘要。

~~~shell
python -m scxrd_flow screen local-spots --run local-run --receipt-sha256 SHA256
python -m scxrd_flow screen local-spots --verify --source-run local-run --receipt-sha256 SHA256
~~~

- The source and integration receipts bind the frame inventory, plan, request, response, indexing file and logs. Frame inventory digests are compared without opening images or RAW files. Keep the indexing `initial.p4p`, the global log and all numbered scan logs from the same prefix. A final orientation, a user-supplied seed, a loose P4P and an HKL table cannot substitute for the indexing record.
- Only the supported fixed-width REF1K layout is accepted. The full cell metric must agree with the orientation. Supported centerings are P, A, B, C, I and F. Scan assignment needs exactly one match to static angles within two thousandths of a degree after rounding to millidegrees. Unassigned spots are counted separately.
- No external software is distributed. The reader and scanner have been tested with artificial fixtures. Real instrument exports can differ in layout, log names or scan numbering. Incompatible inputs stop the check.

程序检查回执链、帧清单摘要、计划、请求、响应、定胞时的 `initial.p4p`、全局日志和同名前缀的全套编号扫描日志。不会重读帧和 RAW 文件。仅接受已支持的 REF1K 固定列，检查晶胞度量与取向矩阵是否一致。扫描归属需与静态角度唯一匹配。单独的种子、整合后的取向或反射表不足以复核原始寻峰。本接口仅经模拟输入验证，仪器软件版本或日志格式不兼容时会停止。

## How to read the flags · 判断边界

Distances are in fractional index coordinates. The defaults are engineering thresholds for this screen.

- A primary point is closer than 0.07 to a permitted node. A nearby candidate must be within 0.55 of that node. Same-scan matching requires separation above 0.08 and an angular difference below 6 degrees. Unpaired offsets are evaluated separately.
- Fixed offsets are pooled up to sign. At most 64 candidate neighborhoods are recounted with a radius of 0.03. At least four distinct signed nodes and two scans are needed. The five strongest candidates are retained. Repeated centering exceptions have their own flag.
- A first-order rotation test uses 1,024 seeded draws and at most 2,048 points for initial scoring. The final support must span three dimensions, six distinct nodes and two scans with a rotation below 0.12 radians. Reverse counts are a control. Candidate sets can overlap.
- `insufficient_evidence` exits unsuccessfully when the main grid lacks coverage. `review_required` calls for inspection. `screened_spots_only` means no flag was raised within this limited search. Weak or missed peaks, nearby clusters, sparse scans and the proposal budget can all affect detection.

距离用分数指数坐标表示。固定偏移候选至少覆盖 4 个节点和 2 个扫描。小角度旋转候选要求至少 6 个节点、2 个扫描和三维覆盖，另报反方向命中数。不同候选的支持点可能重叠。阈值与搜索预算仅用于初筛。覆盖不足会返回失败；未触发警告也不能证明原始帧没有其他信号。
