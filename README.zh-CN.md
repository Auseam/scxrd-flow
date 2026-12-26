# SCXRD Flow

[English](README.md) · [运行指南](docs/run.md) · [模拟数据与复现](examples/README.md) · [稳定版安装包 v0.2.0](https://github.com/Auseam/scxrd-flow/releases/tag/v0.2.0)

从单晶衍射原始帧出发，在本地依次完成定胞、积分、校正、结构求解、精修压力测试与结果比较。流程连接使用者自己安装的 APEX、SAINT、SADABS、SHELXT 和 SHELXL。已有 HKLF 4 反射表时，也可以直接从求解或精修开始。

**验证范围。** 本机已验证 APEX 相关接口可导入。原始帧至反射表的控制流程已通过模拟接口测试，尚未用实测探测器帧验证原生 SAINT 和 SADABS 全链。由生成器产生的虚构 HKL 已在原生 SHELXT 和 SHELXL 上完成求解、基准精修与四组独立对照。以上验证只涉及软件行为，不构成对真实结构的科学判定。

## 14 阶段精修后复核

[复核指南](docs/robustness.md)介绍扫描质量、模型重拟合、影响较大的观测和处理设置敏感性。11 个基础阶段和 3 个条件阶段分别记录计算证据，最终交由人工复核。使用 Python 3.11 或更高版本，在源码目录运行

```shell
python -m pip install ".[review]"
```

然后在仓库外的私有工作目录运行示例。

```shell
python -m scxrd_flow suite review-example --demo
python -m scxrd_flow suite review-example --verify
```

打开 `review-example/channels/review.md`，查看预测与观测的均值、差值和相对差值。CSV 保留逐组数值和不确定度。每个分支各有两张 SVG，分别用于检查完整数据以及所有分支共有的观测。核验时程序从输入重算并逐份比对这些文件。

另可运行 `python -m scxrd_flow screen spot-example --demo`，用模拟寻峰表试用[跨扫描重复偏移初筛](docs/screen.md)。这些新功能位于 `main` 分支（0.3.0.dev0）。旧复核目录请用 v0.2.0 和[对应指南](https://github.com/Auseam/scxrd-flow/blob/v0.2.0/docs/robustness.md)核验。请将运行目录留在本地。

## 不装仪器软件，先试跑稳定版流程

下载 [Python 安装包](https://github.com/Auseam/scxrd-flow/releases/download/v0.2.0/scxrd_flow-0.2.0-py3-none-any.whl) 到当前目录。在 Python 3.11 或更高版本的环境中运行

```shell
python -m pip install --no-index ./scxrd_flow-0.2.0-py3-none-any.whl
python -m scxrd_flow demo walkthrough
python -m scxrd_flow status walkthrough/run
```

在本地阅读 `walkthrough/run/analyse-0001/review.md`。演示通过占位文件展示阶段和审核记录，报告明确标注模拟状态，不会调用外部软件。占位帧不包含探测器图像。有本地求解和精修程序时，请使用[随机生成的反射表示例](examples/README.md)复现原生计算。

## 流程中可以检查什么

| 阶段 | 操作和证据 |
| --- | --- |
| `start` | 复制选定输入、冻结计划、记录帧清单及文件摘要 |
| `integrate` | 重新定胞或读入同次采集的 P4P，调用 SAINT，核对帧覆盖、每个扫描的 INI 分辨率、RAW 文件、全局日志和输出 P4P |
| `scale` | 使用自行确认的点群调用 SADABS，请求未合并输出，按反射指数和批次号与 RAW 核对，保留 ABS 与校正诊断 |
| `solve` | 可选 SHELXT 求解，每个候选分别保留配套的反射文件 |
| `refine` | 人工指定候选或直接使用已审核模型，完成 SHELXL 基准精修，保留日志、参数和 LIST 4 FCF |
| `stress` | 独立运行各组 SHELXL 对照，允许按计划改变权重、消光、分辨率范围或循环次数 |
| `analyse` | 汇总 R1、wR2、拟合优度、可用的残余峰谷、共同反射和成组残差，可附加 checkCIF 文本告警统计 |

每次按名称执行一个原生阶段。失败的目录保留，`status` 在继续前核对已有结果。终点为人工复核 `human_review`，程序不会根据最低残差自动选定结构。

## 使用边界和隐私

- 使用者需自行准备获授权的软件环境。参见[本地配置、执行与故障排查](docs/run.md)。本项目不分发商业程序、凭据、激活信息或实验数据。
- 请将工作目录放在源码仓库外的私有位置。运行目录包含输入副本、结构文件、原生日志、元数据，可能还含本机路径。请保密，不要将整个目录附在公开问题中。
- APEX 桥接使用了随版本变化的本地 Python 接口。用于科研前请检查本机运行环境和原始输出。帧数或文件数吻合不能证明校正或模型合理。
- 指令文件和科学参数由使用者审核后提供。程序不推断成分、不确定最终空间群、不为改善指标删除观测，也不向 checkCIF 提交文件。

## 开发

流程本身使用 Python 标准库。在源码目录用 `python -m pip install ".[test]"` 安装测试依赖，运行 `python -m pytest -q`。外部程序单独安装。模拟反射表生成器依赖 Gemmi 和 NumPy，复核模块依赖 NumPy 和 SciPy。

[源码](src/scxrd_flow/) · [测试](tests/) · [外部程序与来源说明](NOTICE.md) · [MIT](LICENSE-MIT) 或 [Apache-2.0](LICENSE-APACHE)
