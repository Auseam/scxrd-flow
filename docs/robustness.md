# Post-fit review · 精修后复核

Use the observation review to ask which analysis choices move an estimate. A separate native supplement checks results from one completed workflow. Each uses its own data and units. Never average the two estimates.

观测表复核用于检查哪些处理选择会改变估计值。原生复核单独读取一套已结束的工作流。两路输入和单位相互独立，不能合并估计值。所有结果均留给人工复核。

## Quick start · 本地运行

~~~shell
python -m pip install ".[review]"
python -m scxrd_flow suite example-review --demo
python -m scxrd_flow suite example-review --verify
python -m scxrd_flow suite repeated --input example-review/input.json
~~~

Run in a private work area after installation. Each calculation needs a new output folder. The generated example has four scans, 48 frame records, 288 invented targets, a response coefficient of 0.34 and one deliberately shifted channel. Use `--seed 613` for the default sequence. The input declaration is retained on replay. Only `--demo` generates the table here.

安装后在仓库外的私有目录运行。每次计算使用新目录。演示数据含 4 组扫描、48 条帧记录、288 个虚构目标，设定响应系数为 0.34，并故意扰动其中一组的一个通道。回放外部输入时，程序只记录提供者对数据来源的声明。

## Reading the result · 14 个阶段

| # | Question | Evidence | 复核要点 |
|---|---|---|---|
| 1 | Can scans be connected? | Frame continuity, angular order, shared targets, range | 检查扫描连通、帧号与量程 |
| 2 | Does merging depend on order or one scan? | Weighted merging, per-scan disagreement, reversal, each scan omitted | 核对覆盖、冗余、剔除及逐扫描影响 |
| 3 | Is the fit identifiable? | Analytic derivatives, convergence, covariance, decay | 核对收敛、参数相关和有效范围 |
| 4 | Where are large residuals? | Mask, sampled amplitude projection, extrema and coordinates | 同一掩码下定位残差峰谷 |
| 5 | Which model choice matters? | Separate weight and response corrections | 每次只改一项，重拟合其余参数 |
| 6 | What changes with support? | Threshold, retained count, effective limit, new fit | 检查截断后的实际范围和估计 |
| 7 | Which groups drive the fit? | Both source sets, leverage, standardized residual | 找到高杠杆组和异常组，保留原值 |
| 8 | How much does the estimator matter? | Weighted and robust slopes, deletion, resampling, bias and recovery | 区分噪声、筛选门槛及响应假设的影响 |
| 9 | What survives exact matching? | Shared group IDs and same-method refits | 用共同组重算，量化样本选择影响 |
| 10 | Are solutions start-dependent? | Free starts and two fixed endpoints | 比较多起点、端点和越界结果 |
| 11 | How does cost vary on a grid? | Nuisance refits at each fixed value, failures retained | 看曲线形状、网格边界及失败点 |
| 12 | Are residuals concentrated? | Two-dimensional slices, contributing frames, RMS | 检查选定截面的局部偏差 |
| 13 | What moves after recalibration? | Same ordered readings, one changed setting, full and common comparisons | 单因素重校正再拟合，核对数据范围 |
| 14 | What still needs checking? | Missing evidence, flags, alternative models | 汇总不确定性和待复核项，不自动定案 |

`result.json` stores numerical evidence. `executed` means evidence was produced. `not_triggered` is reserved for an explicit plan exclusion in stages 11–13. An `incomplete` stage makes the command exit unsuccessfully. Invalid input or a failed essential fit can stop the run before a report exists. `--verify` checks the local receipt. For observation reviews it also recomputes the result from the saved input and compares each CSV, SVG and report byte for byte. Use the same numerical environment for replay. Older reviews require their original software. Retain the original receipt separately for comparison. This check cannot authenticate an edited folder and a replaced receipt.

`executed` 只说明有计算记录。11 至 13 阶段可在计划里逐项关闭，结果写明未触发。计划要求的证据不齐会标为 `incomplete` 并返回失败。核心输入或拟合无效可直接中止。数值复核会重算并逐份回验图表和报告，请保留原数值环境。旧目录需用原版本检查。回执用于发现文件变化，回执与文件同时被改写时无法证明来源。建议将原回执独立保存。

## Numeric input · 数值表约定

Use the emitted `input.json` as the example. The schema is strict. Keep local sample names, filenames and settings outside these arrays. Target rows are indexed from zero.

- `frames` contains scan ID, frame ID, ordered angle, exposure, calibrated gain, geometry error and range limit.
- `targets` contains group ID, channel 0 or 1, three integer grid indices, positive support coordinate, two positive template predictions and phase in radians.
- `readings` contains target row number, scan ID, frame ID, reading, positive standard error and a 0 or 1 inclusion flag. Use one reading per target per frame. Set the flag before fitting.
- `reference` provides scale and decay for the paired estimator. `plan` supplies numerical settings and branch decisions. `synthetic` is a declaration. Use false for externally observed data.

三个表分别描述帧元数据、目标与读数。目标序号从零开始，每帧每个目标只允许一条读数。通道顺序和参考模型在比较中必须保持一致。合并后按预设目标表计算覆盖率。这里没有探测器像素、完整倒易空间枚举或仪器标定，不能据此判定实测完整度和像素饱和。

### Numerical conventions · 数值解释

The observation model divides readings and errors by the same gain power and merges by inverse variance. It fits a scaled linear combination of templates with exponential decay. A free coefficient can fall outside [0, 1]. The optional intensity correction divides the prediction by the square root of one plus the correction times its absolute value. A fixed-grid run re-estimates scale and decay. A projected residual is a real part of a discrete transform on a periodic 20 by 20 by 20 grid in relative units. Aliased indices can coincide. Compare equal masks and definitions only.

The group estimator fits channel differences relative to the first template with a free intercept. It uses diagonal errors and a fixed reference. The second estimator fits Student errors with five degrees of freedom and an estimated scale. Its approximate 95% profile is restricted to [0, 1] with a likelihood-ratio cutoff of 3.84. The raw estimate is retained. Boundary behavior, dependence and a misspecified response can change coverage. A group bootstrap uses 400 draws. Gaussian recovery uses 200 null and 200 nonzero artificial draws. The null count uses a positive lower endpoint of a two-sided 95% interval. It measures just one direction under this noise model.

The leverage screen uses 4 divided by the group count and the outlier screen uses three reported errors. Threshold comparisons use the absolute difference in template contrast divided by paired error. The response sweep preserves the two-channel total. The scan-offset trial adds 1.5 to each raw reading of the lowest contributing scan ID and propagates its exact weight. Other changes include a global multiplier, a constant difference offset, a channel-dependent shift and independent template changes. These settings are illustrative. They do not estimate actual calibration error.

全表拟合会重估尺度和衰减。成组拟合采用给定参考，另估截距。稳健区间采用近似似然比并限定到预设范围，原始估计不截断。区间取决于误差假设，不能消除共享误差。删组、重采样和共同子集都复用了同一份输入。模拟恢复率不代表真实实验性能。截面图仅描述已采样的网格，离散投影使用相对单位。

## Ordered channels · 成组观测图表

In a new observation review, open `channels/review.md`. For each branch, compare `full` (every complete group in that branch) with `shared` (exactly the same ordered group IDs across all branches). Each CSV retains every eligible group and both source rows. Check `summary.json` for regressions, group counts, missing information, source digests and exclusions. At stages 7 and 9 the workflow records the baseline and matched views. Stage 14 still ends with a human decision.

打开 `channels/review.md` 查看各分支的图表。先比较同一分支的完整组和共同组，再比较不同分支在完全相同的组上的变化。CSV 保留完整配对、来源行和两侧数值。汇总文件记录每个视图的拟合、分组、排除原因及来源。第 7 和第 9 阶段纳入检查，第 14 阶段仍由人工判断。

- Each branch uses its own predictions, observations and errors. The mean is half the sum. The difference is channel 1 minus channel 0. For independent errors the variance of the difference is the sum of the variances and the mean has one quarter of that variance. The covariance is half the difference of the two variances in the same order.
- Plot panels show linear and log means, differences, differences alongside twice the mean, differences divided by means, and residuals. Log axes require positive values. Green points require both doubled means to fit inside the displayed difference range. Only the ratio requires a positive predicted mean and an observed mean strictly above 1% of the largest observed mean and above zero. Its uncertainty uses derivatives with respect to both original channels.
- Discrepancy is the absolute residual sum divided by the sum of absolute observations. A zero denominator gives `null`. The weak group has observed mean below the largest absolute observed difference. This definition is independent of the plot window.
- The mean and difference each have an inverse-variance fit with a free intercept. Standard errors use the fitted residual scale. The slopes describe model agreement and differ from the response estimate in stage 8. The shared view refits these lines on matched rows, keeping the original branch predictions. A leverage above 4/n or an absolute standardized residual above 3 flags a group. The CSV records the change in slope on leaving it out. No flagged row is automatically removed.
- A fit with fewer than four groups, inadequate predictor range or a singular deletion cannot establish stability. Missing evidence is reported. Large previews sample each color separately. Use CSV for full counts.

均值取两通道之和的一半，差值固定为通道 1 减通道 0。比值用两侧误差传播，保留均值与差值的相关项。比值和对数图的筛选只影响对应统计和显示。两次加权直线拟合均保留截距，斜率用于检查预测与观测的一致性。高杠杆组及较大标准化残差会被标记并保留。分母为零时报空，支持不足时不能认定结果稳定。大样本图分颜色抽样，完整记录以 CSV 为准。

### Native ordered rows · 原生有序观测

For an existing native run whose LIST 4 files contain separate observed rows at opposite indices, add `--channels` to a read-only review. The ordinary generated HKL example has no such coverage. Use `suite --demo` for a complete numeric example.

~~~shell
python -m scxrd_flow suite paired-check --run completed-run --channels
python -m scxrd_flow suite paired-check --verify --source-run completed-run
~~~

The first channel uses the lexicographically negative index, the second its positive counterpart. Only literal matches with status `o` are used. There is no symmetry expansion or search for a better order. Each baseline and stress trial must have a consistent local file set, the same input HKL, the same program identity and the planned instructions. An active EXTI control, including a zero starting value, is recorded on input and output. Each branch keeps its printed values and errors together. No correction is inferred from raw intensities. Inspect the basis and processing history yourself.

This mode covers only the completed baseline and original stress trials. Run any additional axis or scaling trials separately. A missing or indeterminate comparison makes a requested channel review incomplete. Source files are required for native channel verification. Neither verification nor screening reruns the external programs.

若已完成的原生流程在 LIST 4 中保留相反指数的独立观测，可用上方命令做只读复核。按字典序固定通道方向，仅采用状态为 `o` 的字面配对，不做对称扩展。逐分支核对同名输入输出、程序标识、对照计划和消光控制。每个分支保留自身打印的观测值与误差，程序不从原始强度推断校正。请自行复核坐标基准与处理历史。

该模式只覆盖基准和原计划中的对照。另加的参数或缩放试验须单独运行。缺少可用配对会使所请求的检查不完整。随附的普通 HKL 示例没有这类配对，可用 `suite --demo` 体验完整数值流程。原生图表核验要提供原运行目录，核验不会启动外部软件。

## Native supplement · 原生补充复核

~~~shell
python -m scxrd_flow suite local-check --run completed-run
python -m scxrd_flow suite local-trials --run completed-run --tools tools.json --axis axis.json
python -m scxrd_flow suite local-trials --verify
~~~

The first command checks a completed native workflow and its recorded controls, listing, reflection indices, high-resolution limit and residuals. The second runs new local refinements. The interface simulation is refused. Inspect warnings and shifts even when R1 is unchanged. A final absolute shift/error above 0.1 is flagged for review. Displacement checks cover simple isotropic and six-term records. Inspect unresolved, constrained or unfamiliar records manually.

The following invented plan illustrates a single free coordinate on one unique, active, single-line record. Adapt the label and values to a reviewed model. Column numbers count numeric fields from 1. Use only a parameter whose native fixed value is written with an offset of 10. The result checks that exactly one free parameter was removed, compares the printed value with a tolerance of 0.000001 and retains failed points. Uncertainty is read only from recognized final tables. Inspect unavailable values locally.

~~~json
{
  "card": "X7",
  "column": 2,
  "starts": [0.21, 0.22, 0.23],
  "endpoints": [0.20, 0.24],
  "grid": [0.21, 0.215, 0.22, 0.225, 0.23]
}
~~~

An optional `response` object supplies a local `label` and `values` with three numeric terms per row. Each additional row must change exactly one term relative to the first. Use a supported, locally reviewed DISP setting. Compare within this control group. The first row may differ from the program defaults.

For a verified frame workflow using an already reviewed model and no solution step, `--run completed-run --tools tools.json --scaling VALUE` requests a single alternative point group for scaling. The raw input order must agree. Refitting requires an explicit point group label in both local listings and a changed output table. This route was exercised with interface fixtures only. Confirm the scaling software version independently. The replay checks the refinement executable and compares the multiset of index, batch, intensity and error values in the two output tables. Different programs can normalize reported intensities differently even on common indices. Inspect the reported counts of changed measurements and errors.

原生补充复核要求已完成的工作流。仅提供 `--run` 时只读核对原结果。增加本机配置和 `--axis` 后才启动新精修。示例字段必须替换为本地审核过的模型参数。选定列从记录名后的第一个数值开始计数，固定点逐一检查实际数值及自由参数个数。残差相近仍要检查末轮位移和约束。原生帧校正重放需要可核对的设置记录、相同的原始输入顺序及基准模型。该路径仅完成模拟接口验证，比较按索引、批次、强度、误差与重复次数进行。校正软件版本和采集数据需另行验证。

Keep the entire working folder private. Inputs, receipts, logs, executable identities, frame metadata and output coordinates may reveal confidential information. Share only a freshly generated example after a separate review.

工作目录中可能包含模型、坐标、原生程序日志、路径、软件指纹和采集记录。不要直接分享运行目录。对外示例应重新生成并单独检查。
