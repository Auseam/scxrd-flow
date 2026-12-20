# Generated observations · 虚构反射表

[Download the synthetic inputs / 下载模拟输入](https://github.com/Auseam/scxrd-flow/releases/download/v0.2.0/scxrd-flow-example-0.2.0.zip) · [Setup / 本机配置](https://github.com/Auseam/scxrd-flow/blob/v0.2.0/docs/run.md)

The generator uses a fictional cell, randomly placed points and reproducible noise to test file handling and numerical processing. The example has no chemical interpretation.

示例使用虚构晶胞、随机点和固定种子的噪声，供测试文件传递与数值处理使用，不作化学解释。

Unpack the archive into the working directory to obtain `generated/start.ins`, `generated/table.hkl` and `generated/plan.json`. Alternatively, regenerate the input from the source checkout in a fresh directory.

解压后可得到 `generated` 文件夹中的初始指令、反射表和对照计划。也可以在源码根目录运行以下命令，重新生成同名新目录。

```shell
python -m pip install gemmi numpy
python examples/generate.py generated
```

Use your own local SHELXT and SHELXL executables. Create `local/tools.json` as described in the setup guide, with only `shelxt` and `shelxl`. The following commands start a **native calculation** on fictional data.

按运行指南在本地准备 `local/tools.json`，只保留 `shelxt` 和 `shelxl` 两项，分别填写本机程序绝对路径。以下命令用虚构输入调用**原生程序**。

```shell
scxrd-flow start trial --plan generated/plan.json --instructions generated/start.ins --hkl generated/table.hkl
scxrd-flow step trial solve --tools local/tools.json
scxrd-flow status trial
```

Check `trial/solve-0001/solutions.json`. The example below selects solution 1. Use the intended choice if the local solver produced more than one solution.

检查 `trial/solve-0001/solutions.json` 和相应文件。以下仅以第一个候选为例。若本机求解产生多个解，请先确认候选编号。

```shell
scxrd-flow step trial refine --solution 1 --tools local/tools.json
scxrd-flow step trial stress --tools local/tools.json
scxrd-flow step trial analyse
scxrd-flow status trial
```

The example has 8,249 observations. Look for a baseline and four additional fits in `trial/analyse-0001/review.md`. Compare the paired indices and coverage in `review.json`. Solver results may depend on the local software and solution chosen. No target residual is prescribed.

此例含 8,249 条模拟观测。复核报告应有一组基准和四组独立精修，具体指标可能随程序版本和所选解而变。查看 `review.json` 中的共同指数和覆盖差异，不设目标残差。这些对照参数没有用于新实验的推荐含义。
