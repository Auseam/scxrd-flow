"""An optional, one-control scaling replay for a reviewed native frame run."""

import re
from collections import Counter
from .. import workflow, analysis, engine
from ..records import require, read, file, digest, number
from .native import audit


def group_readback(text):
    """Only accept an explicit, unique point group label from the local listing."""
    matches = re.findall(
        r"(?im)^[ \t]*point[ \t]+group[ \t]*[:=][ \t]*([a-z0-9_/+.-]{1,24})[ \t]*$", text)
    return matches[0] if len(set(matches)) == 1 else None


def validate_request(plan, alternative):
    require("scaling" in plan and not plan["solve"],
            "Replay requires frame input and a reviewed model without a basis change")
    original = plan["scaling"]["point_group"]
    revised = dict(plan, scaling=dict(plan["scaling"], point_group=alternative))
    workflow.plan_check(revised, True)
    require(original.lower() != alternative.lower(), "Choose one different scaling control")
    return revised


def observations(path):
    """Compare values and repeat counts independent of row order and footer text."""
    records = Counter()
    with file(path).open(encoding="latin-1") as rows:
        for row in rows:
            if not row.strip():
                continue
            index = tuple(int(row[i:i+4]) for i in (0, 4, 8))
            if index == (0, 0, 0):
                break
            intensity = number(float(row[12:20]))
            sigma = number(float(row[20:28]), True)
            batch = int(row[28:32])
            records[index+(batch, intensity, sigma)] += 1
    require(records, "No scaling observations")
    return records


def rescale(root, steps, plan, tools, alternative):
    revised = validate_request(plan, alternative)
    baseline = steps["refine"]
    program = read(baseline/"program.json")["sha256"]
    require(engine.identity(tools) == program, "Different refinement program")
    previous = steps["scale"]

    def data(folder):
        return workflow.inside(folder, read(folder/"scaled.json")["table"], ".hkl")

    original = data(previous)
    require(digest(original) == digest(baseline/"model.hkl"), "Different model basis")
    raw = read(steps["integrate"]/"integration.json")["raw"]

    def ordered(folder):
        request = read(folder/"request.json")
        require(request["stage"] == "scale" and request["settings"]["raw"] == raw,
                "Unexpected scan order")
        return [digest(workflow.inside(folder, name, ".raw")) for name in raw]

    alt = root/"calibration"
    alt.mkdir()
    workflow.scale(alt, steps["source"], steps["integrate"], revised, engine, tools)
    require(ordered(previous) == ordered(alt), "Integration sources differ")
    outputs = [original, data(alt)]
    requested = [plan["scaling"]["point_group"], alternative]
    readback = [group_readback(file(p.with_suffix(".abs")).read_text(encoding="latin-1"))
                for p in outputs]
    result = {"status": "incomplete", "control": "point_group", "requested": requested,
              "readback": readback, "ordered_sources": ordered(alt),
              "quality": [read(folder/"quality.json") for folder in (previous, alt)],
              "scaling_software_identity_verified": False,
              "changed_table": observations(outputs[0]) != observations(outputs[1])}
    if requested != readback or not result["changed_table"]:
        result["reason"] = "review listing or unchanged output"
        return result
    work = root/"refitted"
    work.mkdir()
    engine.refine(tools, work, baseline/"model.ins", outputs[1], {})
    require(read(work/"program.json")["sha256"] == program and
            digest(work/"model.ins") == digest(baseline/"model.ins"),
            "Refit controls or program changed")
    result.update(refit=audit(work), status="executed",
                  shared=analysis.compare([baseline, work]))
    return result
