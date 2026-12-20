"""Read back final SHELXL statistics and compare LIST 4 reflection sets."""

from collections import Counter
import math
import re
from statistics import fmean
from .records import digest, file, require, read, save, number
from .checks import alerts, hkl
from .checks.common import read_lines


def table(path, *, simulated=False):
    with file(path).open(encoding="utf-8-sig") as stream:
        def validated():
            marker = False
            for line in read_lines(stream):
                if line and "SIMULATION ONLY" in line.upper():
                    marker = True
                yield line
            require(marker == simulated, "Unexpected simulation marker")
        result = hkl.check(validated(), mode="fixed")
    require(result["rows"] and not result["review"], "Review the HKLF 4 input")
    return result


def summary(res, lst, *, simulated=False):
    text = file(res).read_text(encoding="latin-1")
    log = file(lst).read_text(encoding="latin-1")
    if simulated:
        require(log.startswith("SIMULATION ONLY") and text.startswith("SIMULATION ONLY"),
                "Missing simulation marker")
    else:
        require("SIMULATION ONLY" not in (text + log).upper()
                and re.search(r"(?im)^\s*\+\s+model\s+finished at\s+\d+:\d+:\d+.*Total elapsed", log)
                and re.search(r"(?im)^\s*CELL\s", text)
                and re.search(r"(?im)^\s*HKLF\s+4\s*$", text)
                and re.search(r"(?im)^\s*END\s*$", text), "Incomplete refinement listing")
    fields = {
        "r1_observed": r"REM\s+R1\s*=\s*([0-9.]+)",
        "r1_all": r"REM\s+R1\s*=.*?\band\s+([0-9.]+)\s+for all",
        "wr2": r"REM\s+wR2\s*=\s*([0-9.]+)",
        "gof": r"REM\s+wR2\s*=.*?GooF\s*=\s*(?:S\s*=\s*)?([0-9.]+)",
        "peak": r"REM\s+Highest difference peak\s+([-+0-9.]+)",
        "hole": r"deepest hole\s+([-+0-9.]+)",
    }
    values = {}
    for key, pattern in fields.items():
        matches = re.findall(pattern, text, re.I)
        values[key] = number(float(matches[-1])) if matches else None
    require(all(values[k] is not None for k in ("r1_observed", "wr2", "gof")),
            "Final refinement statistics not found")
    values["warnings"] = len(re.findall(
        r"non[- ]positive definite|not positive definite|singular matrix|"
        r"negative occupancy|extinction parameter.*negative|divergence", log, re.I))
    return values


def reflections(path):
    """Load exactly one documented reflection loop. No inference from column order."""
    needed = ("index_h", "index_k", "index_l", "f_squared_calc",
              "f_squared_meas", "f_squared_sigma", "observed_status")
    headers, data = [], {}
    found = active = tags = False
    with file(path).open(encoding="latin-1") as stream:
        for raw in stream:
            line = raw.strip().lower()
            if not line or line.startswith("#"):
                continue
            if line == "loop_":
                tags, active, headers = True, False, []
                continue
            if tags and line.startswith("_"):
                headers.append(line.split()[0])
                continue
            if tags:
                tags = False
                if "_refln_index_h" in headers:
                    require(not found and len(set(headers)) == len(headers)
                            and all("_refln_" + name in headers for name in needed),
                            "Expected one complete LIST 4 loop")
                    found = active = True
                    positions = [headers.index("_refln_" + name) for name in needed]
            if line.startswith(("_", "data_", "stop_")):
                active = False
            if not active:
                continue
            tokens = line.split()
            require(len(tokens) == len(headers), "Malformed FCF row")
            h, k, l, calc, obs, sigma, status = (tokens[i] for i in positions)
            index = (int(h), int(k), int(l))
            require(index not in data and status in ("o", "x", "<", "f", "h", "l", "-"),
                    "Duplicate index or unknown FCF status")
            data[index] = (number(float(calc)), number(float(obs)),
                           number(float(sigma), True), status)
    require(data, "Missing LIST 4 observations")
    return data


def residuals(data, keys):
    """Descriptive residuals for a specified set of literal indices."""
    require(keys, "No shared reflections")
    residual = [(data[i][1] - data[i][0]) / data[i][2] for i in keys]
    denom = sum(math.sqrt(max(data[i][1], 0)) for i in keys)
    total = sum(abs(math.sqrt(max(data[i][1], 0)) - math.sqrt(max(data[i][0], 0)))
                for i in keys)
    return {"count": len(keys), "amplitude_residual": total / denom if denom else None,
            "rms_standardized": math.sqrt(fmean(v*v for v in residual)),
            "mean_standardized": fmean(residual),
            "abs_over_3": sum(abs(v) > 3 for v in residual)}


def compare(folders, *, simulated=False):
    tables = [reflections(p / "model.fcf") for p in folders]
    valid = [{key for key, row in rows.items() if row[3] == "o"} for rows in tables]
    common = sorted(set.intersection(*valid))
    require(common, "No common observed reflection indices")
    pairs = [i for i in common if i > (0, 0, 0) and tuple(-v for v in i) in valid[0]
             and all(tuple(-v for v in i) in members for members in valid)]
    comparisons = []
    for i, (directory, rows, subset) in enumerate(zip(folders, tables, valid)):
        values = summary(directory / "model.res", directory / "model.lst", simulated=simulated)
        result = {"fit": i, "native": values,
                  "status_counts": dict(Counter(v[3] for v in rows.values())),
                  "common": residuals(rows, common), "outside_common": len(subset)-len(common),
                  "different_measured_or_sigma": sum(
                      rows[key][1:3] != tables[0][key][1:3] for key in common),
                  "opposite_pairs": len(pairs)}
        if pairs:
            differences = []
            for key in pairs:
                a, b = rows[key], rows[tuple(-v for v in key)]
                diff = (a[1] - b[1]) - (a[0] - b[0])
                differences.append(diff / math.hypot(a[2], b[2]))
            result["pair_rms"] = math.sqrt(fmean(x*x for x in differences))
        comparisons.append(result)
    return comparisons


def report(work, steps, folders, alert_path=None, *, simulated=False, generated=False):
    rows = compare(folders, simulated=simulated)
    result = {"state": "human_review", "simulated": simulated,
              "generated_example": generated, "fits": rows}
    if "scale" in steps:
        result["scaling"] = read(steps["scale"] / "quality.json")
    if alert_path:
        result["alert_text_sha256"] = digest(alert_path)
        with file(alert_path).open(encoding="utf-8-sig") as stream:
            result["alerts"] = alerts.summarize(read_lines(stream))
    lines = ["# Refinement review · 精修复核", "",
             "Human review required · 须人工判断", "",
             "| Fit | R1 obs | wR2 | GoF | Peak | Hole | Common | RMS | Warnings |",
             "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for row in rows:
        native, common = row["native"], row["common"]
        fields = [row["fit"], native["r1_observed"], native["wr2"], native["gof"],
                  native["peak"], native["hole"], common["count"],
                  round(common["rms_standardized"], 5), native["warnings"]]
        lines.append("| " + " | ".join(str(x) if x is not None else "—" for x in fields) + " |")
    lines += ["", "Fit 0 is the baseline. Other rows follow the approved trial order.",
              "第 0 行为基准，其余按预先指定的对照顺序排列。", "",
              "RMS uses shared observed indices. Check differences in measured values and "
              "uncertainties in review.json before interpreting a comparison.",
              "RMS 使用共同观测指数。在比较前请核对 JSON 中实测值或标准不确定度的差异。"]
    lines += ["", "| Fit | Outside common · 交集外 | Changed values or sigma · 数值差异 |",
              "| --- | --- | --- |"]
    for row in rows:
        lines.append(f"| {row['fit']} | {row['outside_common']} | "
                     f"{row['different_measured_or_sigma']} |")
    if "scaling" in result:
        lineage = result["scaling"]["lineage"]
        lines += ["", "Scaling · 核对校正日志及未合并输出", "",
                  f"RAW {lineage['raw_count']} · HKL {lineage['scaled_count']} · "
                  f"Missing {lineage['missing_count']} · Ambiguous {lineage['ambiguous_missing']}"]
    if "alerts" in result:
        alert = result["alerts"]
        lines += ["", "checkCIF · supplied text, not linked to a fit · 外部文本，未绑定模型",
                  "", str(alert["levels"]), "", "Parsing issues · 解析问题 " + str(alert["issues"])]
    if generated:
        lines.insert(0, "**GENERATED INPUT · 虚构输入**\n")
    if simulated:
        lines.insert(0, "**SIMULATION ONLY · 仅为模拟**\n")
    save(work / "review.json", result)
    with (work / "review.md").open("x", encoding="utf-8") as out:
        out.write("\n".join(lines) + "\n")
