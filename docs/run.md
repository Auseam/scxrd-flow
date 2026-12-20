# Native run guide · 本地运行指南

[English overview](../README.md) · [中文介绍](../README.zh-CN.md) · [Generated input](../examples/README.md)

All paths below are examples relative to the private working directory. Use a new run name for each plan. Do not work inside the source repository.

以下路径相对于个人工作目录。每个计划请用新目录，将工作目录与代码仓库分开。

## 1. Local tools · 本地工具

```shell
scxrd-flow template local
```

This creates `local/tools.json` and `local/plan.json`. Supply absolute paths only in the tool file. Do not add activation codes, tokens or other credentials. Use a machine where you already have permission to run the programs. Edit these private files locally.

命令生成两个本地文件。工具配置只填写本机绝对路径。请在已经获得软件使用授权的环境中运行，不在配置中填写激活码、令牌或其他凭据。

| Key | English | 中文 |
| --- | --- | --- |
| `apex_home` | Installation root used for the local environment | 本机软件安装根目录 |
| `apex_python` | Interpreter belonging to that installation | 该安装配套的 Python 解释器 |
| `apex_src` | Import root containing the local automation packages | 本地自动化模块的导入根目录 |
| `shelxt` | Solver executable | 求解程序 |
| `shelxl` | Refinement executable | 精修程序 |

For HKL-only work, remove all three APEX keys. Tools are invoked as local programs without a shell. Select only trusted files. The APEX bridge uses a separate interpreter with its own module set and offscreen Qt. These hooks are version-sensitive. The following probe checks the program paths and imports. It does not test activation or launch integration.

只使用反射表时，删除三个 APEX 字段。只选择可信的程序与模块。桥接进程使用安装方的解释器和非交互 Qt 接口，兼容性随版本变化。以下检查只核对路径和导入能力，不检查激活状态或运行积分。

```shell
scxrd-flow doctor probe --tools local/tools.json
```

## 2. Freeze decisions · 冻结计划

Edit `local/plan.json`. Never copy an example's numeric settings into a new experiment without an independent decision.

编辑 `local/plan.json`。示例中的数值只供演练，请为实验独立确定参数。

| Setting | Meaning · 说明 |
| --- | --- |
| `integration.sigma` | Positive spot threshold factor · 正数，寻峰阈值因子 |
| `integration.index_resolution` | Positive indexing limit in Å. Remove for a seed run · 定胞分辨率，使用已有 P4P 时删除 |
| `integration.resolution` | Positive SAINT integration limit in Å, checked per scan · 每个扫描核对的积分分辨率 |
| `integration.hardware` | Boolean hardware refinement control · 是否启用硬件参数精修 |
| `integration.seconds` | Positive integer timeout, maximum 85,000 · 超时秒数 |
| `integration.box`, `integration.refine_box` | Optional positive initial width and boolean box refinement · 可选初始宽度及是否精修积分框 |
| `scaling.lattice` | Exact lattice label returned by the local APEX interface · 与积分输出一致的本机晶格标签 |
| `scaling.point_group` | Point group accepted by the installed SADABS interface · 本机校正接口接受的点群 |
| `solve` | Boolean, run SHELXT first or provide an initial model · 是否先求解 |
| `trials` | One to 32 distinct control changes · 一至三十二组明确的对照设置 |

When starting with a table, remove `integration` and `scaling`. Each trial is an object containing one or more supported keys. `cycles` sets the least-squares cycle count. `weights` takes two numbers. `resolution` takes the larger then smaller d-spacing in Å. `extinction` takes a starting value or `null` to remove an existing term. Controls with unsupported extra arguments cannot be replaced. Review the trial order in [the example generator](../examples/generate.py).

直接从反射表开始时，删除 `integration` 和 `scaling`。每组对照可组合多个字段。`cycles` 表示最小二乘循环次数，`weights` 为两个权重参数，`resolution` 为先大后小的两个晶面间距，单位 Å，`extinction` 表示消光初值，设为 `null` 可取消已有项。命令有不支持的额外参数时将拒绝替换。

## 3. Frames to a table · 原始帧到反射表

Use a dedicated directory containing exactly the selected SFRM files at its top level. The run needs space for **two frame copies** and native outputs. Input is copied and checked for changes. No acquisition is launched.

请在独立目录的第一层只放选中的 SFRM。预留两份帧副本和原生输出的空间。程序不启动仪器采集。

```shell
scxrd-flow start experiment --plan local/plan.json --frames selected
scxrd-flow step experiment integrate --tools local/tools.json
scxrd-flow status experiment
```

For a reviewed same-acquisition P4P, remove `index_resolution` and add `--seed approved.p4p` to `start`. Confirm its provenance yourself. Check the grouping, effective settings, output cell and integration logs before requesting scaling. If the lattice or settings disagree, start a new run.

若使用已核对来自同次采集的 P4P，删除 `index_resolution`，在 `start` 命令加 `--seed approved.p4p`。来源需自行核对。校正前检查扫描分组、实际设置、晶胞和积分日志。如晶格标签或设置不符，请重新建运行目录。

```shell
scxrd-flow step experiment scale --tools local/tools.json
```

The preview expects one distinct RAW file per scan. It checks an external SAINT INI, completion log and P4P. Scaling requests unmerged output. Check the ABS log, point group, batch identifiers, rejection statistics and merge state manually. Counts are reconciled using the first 32 columns of the supported RAW layout and HKLF 4 output, keyed by exact indices and batch. Missing occurrences of duplicate keys can be ambiguous. A count match alone cannot prove processing completeness.

预览版要求每个扫描有一个独立 RAW，检查外部 INI、完成日志和 P4P。校正请求未合并输出。请人工检查 ABS、点群、批次、剔除情况及实际合并状态。工具读取受支持 RAW 格式的前 32 列，按指数和批次号逐项对照 HKLF 4 输出。重复键部分缺失时不会推定具体来源。计数一致不能证明处理完整。

## 4. Solution and refinement · 求解与精修

Prepare a reviewed self-contained instruction file after scaling. Compare its cell, wavelength and axis setting with the integrated P4P and HKL. `--confirm-cell` records your check. There is no automatic change of basis. Never confirm a mismatch. The supported instruction subset uses a single `UNIT` line and a plain `HKLF 4` card without external includes.

核对指令文件中的晶胞、波长和定轴与 P4P、HKL 一致后，再通过 `--confirm-cell` 记录人工核对。程序不会自动转换基矢。只支持独立的指令文件、单行 `UNIT` 和普通 `HKLF 4`，不支持外部引用。

```shell
scxrd-flow step experiment solve --tools local/tools.json --instructions reviewed.ins --confirm-cell
scxrd-flow status experiment
scxrd-flow step experiment refine --solution 1 --tools local/tools.json
```

Review the numbered solution list first. Replace 1 with the intended solution. If `solve` is false, skip the solution step and give `--instructions reviewed.ins --confirm-cell` to `refine` instead of a solution number. When starting from `--hkl`, provide `--instructions` at `start` and omit `--confirm-cell`. See the [HKL example](../examples/README.md).

先查看候选文件及编号。若不先求解，在 `refine` 阶段提供已审核模型及 `--confirm-cell`，省略候选编号。若直接从 `--hkl` 开始，在 `start` 提供指令，后续无需 `--confirm-cell`。

## 5. Robustness and analysis · 压力测试和分析

```shell
scxrd-flow step experiment stress --tools local/tools.json
scxrd-flow step experiment analyse
scxrd-flow status experiment
```

Every trial starts from the same baseline instructions and exact table, using the same SHELXL executable digest. The workflow sets LIST 4 for comparison. A trial changes only explicitly requested supported controls. It never starts from another trial. Confirm native outputs before interpreting any trend.

每组对照从同一基准指令和同一反射表独立启动，核对 SHELXL 程序摘要。为了可比，统一使用 LIST 4 输出。对照只修改明确指定的受支持控制项，不沿用上一组的结果。解读变化前请检查原生输出。

The JSON and Markdown reports compare literal indices marked `o` in every fit. RMS uses the difference between measured and calculated squared amplitudes divided by the listed standard uncertainty. For paired residuals, the two reported uncertainties are combined in quadrature. These descriptive quantities measure residual disagreement. A model interpretation requires additional evidence. The tool does not transform symmetry equivalents, reconcile differing model scales or establish statistical significance. Different observed values or uncertainties are counted explicitly. Native R factors can reflect different coverage.

报告取所有拟合共同标为 `o` 的同指数记录。RMS 使用实测与计算振幅平方之差除以对应标准不确定度。成组残差的分母为两项不确定度的平方和开方。这些量只描述残差差异，模型解释需要额外证据。工具不进行对称等价变换、跨模型尺度校正或显著性判定。实测值或不确定度不一致时单独计数。原生 R 因子还受覆盖范围影响。

At analysis, optionally add `--alerts report.txt` for an existing UTF-8 checkCIF text report. It is tracked by digest and remains unassociated with any fit. The workflow makes no network calls of its own.

分析时可加 `--alerts report.txt` 整理已有的 UTF-8 checkCIF 文本。工具只按摘要记录来源，不推断报告所属模型，不主动联网。

### Recovery · 失败恢复

Use a single writer per run. After a failure check the latest private attempt and make sure external programs have exited. Retry the same named step only after reviewing the cause. A new attempt directory preserves prior results. Changes to inputs, plans or completed outputs require a fresh run. Hashes can identify unintended file changes. They do not authenticate a source or prove scientific validity.

每个运行目录同一时间只允许一个执行者。失败后先确认本地程序已经退出，查看最近一次尝试的输出，再按名称重试。旧目录保留。更改输入、计划或已完成结果后需重新建目录。文件摘要用于发现意外改动，不能证明来源真实或结论有效。
