"""Optional local replay on one verified refinement. No example input is assumed."""

import math
from decimal import Decimal
import re
import itertools
import numpy as np

from .. import workflow, analysis, engine
from ..records import require, Stop, keys, read, file, digest, number, outside, save
from .observed import stamp

NUM = r"([-+]?\d*\.?\d+)"


def tokens(text):
    for i, line in enumerate(text.splitlines()):
        words = line.partition("!")[0].split()
        if words and words[0].upper() in ("HKLF", "END"):
            break
        if words:
            yield i, words


def displacement(text):
    """Read basic isotropic and six-term records. Do not infer missing tensors."""
    values, tensors, skipped = [], [], 0
    rows = list(tokens(text))
    for k, (_, parts) in enumerate(rows):
        if len(parts) < 7 or not parts[1].isdigit() or not int(parts[1]):
            continue
        if not re.fullmatch("[A-Za-z][A-Za-z0-9_]*", parts[0]) or parts[0].upper() in (
                "UNIT", "CELL", "ZERR", "SFAC", "REM", "TITL", "FVAR", "PLAN",
                "WGHT", "SHEL", "LIST", "ACTA", "SIZE", "GRID", "FMAP", "DISP",
                "LATT", "HKLF", "TEMP", "BOND", "OMIT", "SYMM", "MPLA"):
            continue
        try:
            for token in parts[2:6]:
                number(float(token))
            if parts[-1] == "=" or len(parts) == 12:
                ext = parts[6:-1]+rows[k+1][1] if parts[-1] == "=" else parts[6:]
                a, b, c, d, e, g = map(float, ext)
                vals = np.linalg.eigvalsh([[a, g, e], [g, b, d], [e, d, c]])
                tensors.append(float(vals[0]))
            else:
                if len(parts) != 7:
                    skipped += 1
                    continue
                v = number(float(parts[6]))
                if v < 0 or v > 5:
                    skipped += 1
                else:
                    values.append(v)
        except (IndexError, ValueError, np.linalg.LinAlgError):
            skipped += 1
    combined = tensors+values
    return {"scalar_count": len(values), "tensor_count": len(tensors), "unresolved": skipped,
            "scalar_range": [min(values), max(values)] if values else None,
            "nonpositive": sum(x <= 0 for x in combined) if combined else None}


def correlations(log):
    _, found, tail = log.rpartition("Largest correlation matrix elements")
    if not found:
        return []
    block = tail.strip().partition("\n\n")[0]
    return [abs(float(v)) for v in re.findall(
        r"(?<!\S)(-?0\.\d+|1\.000)\s+\S+(?: +\S+)? +/ +\S+", block)]


def audit(folder):
    def load(ext):
        return file(folder / ("model."+ext)).read_text(encoding="latin-1")

    requested = dict(engine.active(load("ins")))
    res, log = load("res"), load("lst")
    actual = dict(engine.active(res))
    for k in requested:
        a, b = requested[k], actual[k]
        require(len(a) == len(b) and (k == "EXTI" or all(
            math.isclose(s, t, abs_tol=1e-6) for s, t in zip(a, b))), "Control readback differs")
    shifts = re.findall(r"Mean shift/esd\s*=.*?Maximum\s*=\s*"+NUM, log, re.I)
    sizes = re.findall(r"(\d+)\s+data and\s+\d+\s*/\s*(\d+)\s+parameters", log, re.I)
    require(shifts and sizes and requested["L.S."][0] > 0, "Missing positive-cycle evidence")
    points = {}
    for key in ("Highest peak", "Deepest hole"):
        positions = re.findall(key+r"\s+"+NUM+r"\s+at\s+"+r"\s+".join([NUM]*3), log, re.I)
        points[key] = list(map(float, positions[-1])) if positions else None
    corr = correlations(log)
    fcf = analysis.reflections(folder/"model.fcf")
    dmin = re.findall(r"(?im)^\s*_reflns_d_resolution_high\s+"+NUM, load("fcf"))
    listed = number(float(dmin[0]), True) if len(dmin) == 1 else None
    damping = [row[1:] for _, row in tokens(res) if row[0].upper() == "DAMP"]
    flags = []
    if abs(float(shifts[-1])) > .1:
        flags.append("review_last_shift")
    if damping:
        flags.append("check_damping")
    if not all(points.values()):
        flags.append("missing_extrema")
    if requested["SHEL"] and (listed is None or listed < requested["SHEL"][-1]-.001):
        flags.append("check_resolution")
    adp = displacement(res)
    if adp["nonpositive"] != 0 or adp["unresolved"]:
        flags.append("review_displacements")
    if read(folder/"metrics.json")["warnings"]:
        flags.append("inspect_listing")
    used = sorted(k for k, v in fcf.items() if v[3] == "o")
    return {"metrics": read(folder/"metrics.json"), "input_controls": requested,
            "output_controls": actual, "observed_mask": stamp(used), "observed": len(used),
            "indices": len(fcf), "parameters": int(sizes[-1][1]),
            "data_count": int(sizes[-1][0]), "max_shift_over_error": abs(float(shifts[-1])),
            "listed_correlation_max": max(corr) if corr else None,
            "displacement": adp, "listed_extrema": points, "flags": flags,
            "resolution_high": listed, "explicit_damping": bool(damping),
            "same_stem_files": {ext: digest(folder/("model."+ext))
                                for ext in ("hkl", "ins", "res", "lst", "fcf")}}


def validate_axis(axis):
    fields = {"card", "column", "starts", "endpoints", "grid"}
    keys(axis, fields | {"response"}, fields)
    require(isinstance(axis["card"], str) and re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,11}",
            axis["card"]) and type(axis["column"]) is int and 1 <= axis["column"] <= 12,
            "Invalid parameter selection")
    require(axis["card"].upper() not in {
        "LIST", "END", "UNIT", "TITL", "REM", "LATT", "SHEL", "WGHT", "CGLS", "HKLF",
        "DISP", "DAMP", "ACTA", "BOND", "FVAR", "FMAP", "TEMP", "SFAC", "SIZE", "ZERR",
        "OMIT", "PLAN", "CELL", "GRID", "SYMM", "MERG"}, "Choose a model parameter")
    for name, lower, upper in (("starts", 2, 16), ("endpoints", 2, 2), ("grid", 3, 64)):
        values = axis[name]
        require(isinstance(values, list) and lower <= len(values) <= upper and
                all(0 <= number(x) <= 1 for x in values) and
                all(abs(a-b) > 2.1e-6 for a, b in itertools.combinations(values, 2)), "Invalid axis values")
    low, high = axis["endpoints"]
    require(low < high and all(low <= x <= high for x in axis["grid"]+axis["starts"]),
            "Grid or start outside interval")
    if "response" in axis:
        response = axis["response"]
        keys(response, {"label", "values"}, {"label", "values"})
        require(isinstance(response["label"], str) and
                re.fullmatch(r"[A-Za-z]{1,2}", response["label"]), "Invalid response selector")
        cases = response["values"]
        require(isinstance(cases, list) and 2 <= len(cases) <= 12 and all(
            isinstance(row, list) and len(row) == 3 and all(abs(number(v)) < 10 for v in row)
            for row in cases), "Invalid response values")
        require(all(max(abs(x-y) for x, y in zip(a, b)) > 2.1e-6
                    for a, b in itertools.combinations(cases, 2)) and all(
            sum(a != b for a, b in zip(row, cases[0])) == 1 for row in cases[1:]),
            "Vary one response term relative to the first case")


def select(text, axis):
    matching = [(i, words) for i, words in tokens(text) if words[0].upper() == axis["card"].upper()]
    col = axis["column"]
    require(len(matching) == 1 and len(matching[0][1]) > col and
            matching[0][1][-1] != "=", "Expected a unique single-line parameter")
    i, words = matching[0]
    value = number(float(words[col]))
    return i, words, value


def prepare(text, axis, kind, value):
    lines = text.splitlines()
    if kind == "response":
        label = axis["response"]["label"]
        rows = list(tokens(text))
        require(not any(row[0].upper() == "DISP" and row[1].upper() == label.upper()
                        for _, row in rows), "Duplicate response selector")
        require(any(row[0].upper() == "SFAC" and label.upper() in map(str.upper, row[1:])
                    for _, row in rows), "Response selector absent")
        pos = next(i for i, row in rows if row[0].upper() == "UNIT")
        lines.insert(pos, f"DISP {label} {value[0]:.7f} {value[1]:.7f} {value[2]:.7f}")
    else:
        i, words, raw = select(text, axis)
        require(-5 < raw < 5, "Expected an initially free parameter")
        words[axis["column"]] = f"{value + (0 if kind == 'starts' else 10):.7f}"
        lines[i] = " ".join(words)
    return "\n".join(lines)+"\n"


def check_axis(folder, axis, kind, requested, counts):
    res = (folder/"model.res").read_text(encoding="latin-1")
    if kind == "response":
        sel = axis["response"]["label"].upper()
        readback = [list(map(float, row[2:])) for _, row in tokens(res)
                    if row[0].upper() == "DISP" and row[1].upper() == sel]
        require(len(readback) == 1 and len(readback[0]) == len(requested) and
                np.allclose(requested, readback[0], rtol=0, atol=1e-6) and counts == 0,
                "Response control not confirmed")
        return readback[0]
    fixed = kind != "starts"
    _, _, raw = select(res, axis)
    require(counts == int(fixed), "Unexpected free parameter count")
    if fixed:
        actual = Decimal(str(raw))-10
        require(abs(actual-Decimal(str(requested))) <= Decimal("0.000001"),
                "Fixed parameter readback failed")
        raw = float(actual)
    else:
        require(abs(raw) < 5, "Unexpected encoding on a free parameter")
    return raw


def axis_error(folder, axis):
    """Read an uncertainty only for a recognized final parameter or coordinate row."""
    log = (folder/"model.lst").read_text(encoding="latin-1")
    name, col = axis["card"].upper(), axis["column"]
    if col in (2, 3, 4):
        block = re.split(r"(?im)^\s*ATOM\s+x\s+y\s+z\s+sof\s+", log)
        if len(block) > 1:
            lines = block[-1].splitlines()
            for i, row in enumerate(lines[:-1]):
                fields = row.split()
                if fields and fields[0].upper() == name:
                    following = lines[i+1].split()
                    if (len(following) == len(fields) >= 6 and
                            all(re.fullmatch(NUM, x) for x in following)):
                        error = number(float(following[col-1]))
                        return error if error > 0 else None
                    return None
    sections = re.split(r"(?i)value\s+esd\s+shift/esd\s+parameter", log)
    if len(sections) == 1:
        return None
    section = sections[-1]
    for row in section.partition("Mean shift/esd")[0].splitlines():
        fields = row.split()
        if (len(fields) == 5 and fields[0].isdigit() and fields[4].upper() == name and col == 1):
            return number(float(fields[2]), True)
    return None


def replay(root, base, tools, axis, main):
    validate_axis(axis)
    save(root/"axis.json", axis)
    text = (base/"model.ins").read_text(encoding="latin-1")
    select(text, axis)
    select((base/"model.res").read_text(encoding="latin-1"), axis)
    program = read(base/"program.json")["sha256"]
    require(engine.identity(tools) == program, "Refinement program changed")
    observations = base/"model.hkl"
    require(digest(observations) == main["same_stem_files"]["hkl"], "Input differs")
    result, failed = [], []
    for kind in ("starts", "endpoints", "grid", "response"):
        if kind not in axis:
            continue
        values = axis[kind]["values"] if kind == "response" else axis[kind]
        for j, value in enumerate(values):
            trial = root/f"{kind}-{j+1:02d}"
            trial.mkdir()
            summary = {"kind": kind, "index": j+1, "requested": value}
            result.append(summary)
            try:
                original = trial/"start.ins"
                changed = prepare(text, axis, kind, value)
                with original.open("x", encoding="latin-1", newline="\n") as f:
                    f.write(changed)
                if kind != "response":
                    actual_input = select(engine.prepare(changed, {}), axis)[-1]
                    require(abs(actual_input-value-(0 if kind == "starts" else 10)) <= 1e-7,
                            "Starting value mismatch")
                work = trial/"refit"
                work.mkdir()
                engine.refine(tools, work, original, observations, {})
                row = audit(work)
                require((work/"model.ins").read_text(encoding="latin-1") == engine.prepare(changed, {}),
                        "Instruction readback failed")
                require(row["same_stem_files"]["hkl"] == main["same_stem_files"]["hkl"] and
                        read(work/"program.json")["sha256"] == program, "Trial input changed")
                actual = check_axis(work, axis, kind, value, main["parameters"]-row["parameters"])
                if kind == "starts":
                    summary["standard_error"] = axis_error(work, axis)
                    summary["at_or_outside_interval"] = not axis["endpoints"][0] < actual < axis["endpoints"][1]
                    if summary["standard_error"] is None:
                        row["flags"].append("uncertainty_unavailable")
                summary.update(actual=actual, evidence=row, status="executed",
                               same_mask=row["observed_mask"] == main["observed_mask"])
            except (Stop, ValueError, ArithmeticError, IndexError, np.linalg.LinAlgError):
                summary.update(status="incomplete")
                failed.append([kind, j+1])
    require(engine.identity(tools) == program, "Refinement program changed")
    return {"trials": result, "failed": failed}


def review_inputs(run):
    """Reopen a completed run without invoking any programs."""
    steps, info, plan, stage = workflow.context(run)
    require(stage == "human_review" and not info["simulated"], "Need completed native workflow")
    last = run/f"step-{len(steps)-1:02d}.json"
    receipt = digest(last)
    baseline = steps["refine"]
    folders = [baseline]+sorted(steps["stress"].glob("trial-*"))
    require(len(folders) == len(plan["trials"])+1, "Unexpected trial count")
    source = digest(baseline/"model.hkl")
    tool = read(baseline/"program.json")["sha256"]
    entries = []
    for folder, settings in zip(folders, [{}]+plan["trials"]):
        require(read(folder/"program.json")["sha256"] == tool and digest(folder/"model.hkl") == source,
                "Different observations or refinement program")
        require(read(folder/"controls.json") == settings, "Unplanned changes")
        if folder != baseline:
            template = (baseline/"model.ins").read_text(encoding="latin-1")
            require((folder/"model.ins").read_text(encoding="latin-1") == engine.prepare(template, settings),
                    "Controls differ from plan")
        row = audit(folder)
        row["changed"] = sorted(settings)
        row["one_factor"] = len(settings) == 1
        entries.append(row)
    comparisons = analysis.compare(folders)
    for entry, comparison in zip(entries, comparisons):
        native = comparison["native"]
        require(all(native[k] == entry["metrics"][k] for k in native), "Metrics differ from listing")
        entry.update(common=comparison["common"], different_values=comparison["different_measured_or_sigma"])
    return steps, info, plan, receipt, folders, entries


def channel_views(folders, entries, receipt, files):
    """Use only observed rows with a literal partner, consistently ordered across trials."""
    from . import channels, channel_report

    series = {}
    provenance = {"source_receipt": receipt, "order": "negative then positive lexicographically",
                  "branches": {}}
    for i, (folder, entry) in enumerate(zip(folders, entries, strict=True)):
        name = "baseline" if i == 0 else f"trial-{i:02}"
        bound = entry["same_stem_files"]
        require(set(bound) == {"ins", "res", "hkl", "fcf", "lst"} and
                all(digest(folder/("model."+ext)) == value for ext, value in bound.items()),
                "Local source set has changed")
        # Treat a zero initial value as an active control. Use both values and
        # errors as printed in this branch. Never change the sign of a model alone.
        controls = {}
        for ext, key in (("ins", "input_controls"), ("res", "output_controls")):
            text = file(folder/("model."+ext)).read_text(encoding="latin-1")
            cards = dict(engine.active(text))
            require(stamp(cards) == stamp(entry[key]), "Different active controls")
            controls[ext] = cards["EXTI"]
        require(len(controls["ins"]) == len(controls["res"]) <= 1, "Correction readback differs")
        values = analysis.reflections(folder/"model.fcf")
        indices = {h for h, row in values.items() if row[3] == "o"}
        rows = {}
        for h in sorted(indices):
            other = tuple(-v for v in h)
            if h > (0, 0, 0) and other in indices:
                key = "_".join(map(str, h))
                rows[key] = channels.pair(key, (*values[other][:3], "_".join(map(str, other)), []),
                                         (*values[h][:3], key, []))
        series[name] = rows
        provenance["branches"][name] = dict(files=bound, correction=controls,
                                             unmatched=len(indices)-2*len(rows))
    return channel_report.build(series, provenance, files)


def verify_channels(source, result, files):
    steps, info, _, receipt, folders, entries = review_inputs(source)
    acquisition = acquisition_metadata(steps) if info["from_frames"] else None
    require(result["generated_example"] is info["generated_example"] and
            stamp(result["acquisition"]) == stamp(acquisition) and
            result["replay"] is None and result["scaling"] is None,
            "Native review provenance differs")
    require(receipt == result["source_receipt"] and stamp(entries) == stamp(result["comparisons"]),
            "Native review belongs to another source")
    summary = channel_views(folders, entries, receipt, files)
    require(workflow.context(source)[0] == steps and
            digest(source/f"step-{len(steps)-1:02d}.json") == receipt, "Workflow changed")
    require(stamp(summary) == stamp(result["channels"]), "Native channel summary differs")


def supplement(root, run, tools, axis, scaling=None, *, files=None):
    """Compare existing native outputs, optionally carrying out new refits."""
    require(files is None or (axis is None and scaling is None and tools is None),
            "Use a separate review for new native trials")
    outside(root, run)
    steps, info, plan, receipt, folders, entries = review_inputs(run)
    baseline = folders[0]
    last = run/f"step-{len(steps)-1:02d}.json"
    views = channel_views(folders, entries, receipt, files) if files is not None else None
    root.mkdir()
    trials = replay(root, baseline, tools, axis, entries[0]) if axis is not None else None
    alternate = None
    if scaling is not None:
        from .scaling import rescale
        alternate = rescale(root, steps, plan, tools, scaling)
    acquisition = acquisition_metadata(steps) if info["from_frames"] else None
    require(workflow.context(run)[0] == steps and digest(last) == receipt, "Workflow changed")
    return {"schema": 2, "channels": views, "kind": "native_supplement", "generated_example": info["generated_example"],
            "native": True, "source_receipt": receipt, "comparisons": entries, "replay": trials,
            "acquisition": acquisition, "scaling": alternate,
            "complete_as_planned": (views is None or not views["indeterminate"]) and
                                   (trials is None or not trials["failed"]) and
                                   (alternate is None or alternate["status"] == "executed"),
            "decision": "human_review"}


def acquisition_metadata(steps):
    meta = read(steps["integrate"]/"integration.json")
    settings = read(steps["source"]/"plan.json")["integration"]
    quality = read(steps["scale"]/"quality.json")
    return {"source_frames": meta["frame_counts"], "scans": meta["scans"],
            "requested_resolution": settings["resolution"], "readback": meta["resolution"],
            "ordered_inputs": [digest(workflow.inside(steps["integrate"], path, ".raw"))
                               for path in meta["raw"]],
            "quality": {k: quality[k] for k in ("rejected_percent", "transmission_ratio",
                                                "redundancy", "lineage")},
            "pixel_saturation_verified": False}
