"""Review-gated flow. A successful stage adds one immutable receipt."""

from pathlib import Path
import re

from . import analysis, engine, observations
from .records import (attempt, commit, copy, digest, file, keys, number, outside,
                      read, require, save, verify)


def plan_check(plan, frames):
    required = {"solve", "trials"}
    if frames:
        required.update({"integration", "scaling"})
    keys(plan, required, required)
    require(isinstance(plan["solve"], bool), "Specify whether to solve")
    trials = plan["trials"]
    require(isinstance(trials, list) and 1 <= len(trials) <= 32, "Specify 1 to 32 trials")
    for i, change in enumerate(trials):
        require(change and change not in trials[:i], "Empty or repeated trial")
        engine.prepare("UNIT 1\nHKLF 4\nEND", change)
    if frames:
        cfg = plan["integration"]
        fields = {"sigma", "resolution", "hardware", "seconds"}
        keys(cfg, fields | {"box", "refine_box", "index_resolution"}, fields)
        for name in ("sigma", "resolution", "index_resolution", "box"):
            if name in cfg:
                number(cfg[name], True)
        require(type(cfg["seconds"]) is int and 1 <= cfg["seconds"] <= 85000,
                "Integration timeout out of range")
        for name in ("hardware", "refine_box"):
            require(isinstance(cfg.get(name, False), bool), "Expected boolean setting")
        scaling = plan["scaling"]
        keys(scaling, {"point_group", "lattice"}, {"point_group", "lattice"})
        for value in scaling.values():
            require(isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9_/+.-]{1,24}", value),
                    "Set a local point group and lattice")


def generated_input(path):
    with path.open(encoding="latin-1") as handle:
        return any("GENERATED EXAMPLE" in line.upper() for line in handle)


def start(run, plan, instructions, *, frames=None, seed=None, hkl=None, simulated=False):
    require((frames is None) != (hkl is None), "Choose one source")
    plan_check(plan, frames is not None)
    require(instructions or frames, "Provide model or solution instructions")
    if instructions:
        if not simulated:
            engine.validate_input(file(instructions).read_text(encoding="latin-1"))
        require(instructions.suffix.lower() in (".ins", ".res"), "Use reviewed instructions")
    if frames is not None:
        outside(run, frames)
        require(frames.is_dir() and not frames.is_symlink(), "Expected one frame directory")
        selection = sorted(p for p in frames.iterdir() if p.suffix.lower() == ".sfrm")
        require(selection and len({p.name.casefold() for p in selection}) == len(selection),
                "No frames or conflicting names")
        require(bool(seed) != ("index_resolution" in plan["integration"]),
                "Specify either a same-acquisition seed or indexing resolution")
    else:
        require(not seed and hkl.suffix.lower() == ".hkl", "Expected an HKL file")
        analysis.table(hkl, simulated=simulated)
    run.mkdir()
    work = attempt(run, "source")
    generated = False
    if instructions:
        copy(instructions, work / "input.ins")
        generated = generated_input(work / "input.ins")
    save(work / "plan.json", plan)
    info = {"simulated": simulated, "generated_example": generated,
            "from_frames": bool(frames)}
    if frames:
        folder = work / "frames"
        folder.mkdir()
        for path in selection:
            copy(path, folder / path.name)
        require(sorted(p.name for p in frames.iterdir() if p.suffix.lower() == ".sfrm")
                == sorted(p.name for p in selection), "Frame selection changed")
        for path in selection:
            require(digest(path) == digest(folder / path.name), "Frame changed")
        info["count"] = len(selection)
        if seed:
            require(seed.suffix.lower() == ".p4p", "Expected a P4P seed")
            copy(seed, work / "seed.p4p")
    else:
        copy(hkl, work / "input.hkl")
        info["generated_example"] |= generated_input(work / "input.hkl")
    save(work / "mode.json", info)
    commit(run, {}, "source", work)


def context(run):
    steps = verify(run)
    require("source" in steps, "Run has no input record")
    source = steps["source"]
    info, plan = read(source / "mode.json"), read(source / "plan.json")
    plan_check(plan, info["from_frames"])
    sequence = ["source"]
    if info["from_frames"]:
        sequence += ["integrate", "scale"]
    if plan["solve"]:
        sequence.append("solve")
    sequence += ["refine", "stress", "analyse"]
    require(list(steps) == sequence[:len(steps)], "Wrong stage order")
    stage = sequence[len(steps)] if len(steps) < len(sequence) else "human_review"
    return steps, info, plan, stage


def inside(work, name, suffix):
    path = work / name
    require(path.resolve().is_relative_to(work.resolve())
            and path.suffix.lower() == suffix, "Unexpected artifact path")
    return file(path)


def integrate(work, source, plan, info, backend, tools):
    folder = work / "frames"
    folder.mkdir()
    for p in (source / "frames").iterdir():
        copy(p, folder / p.name)
    seed = (source / "seed.p4p").is_file()
    if seed:
        copy(source / "seed.p4p", work / "seed.p4p")
    settings = dict(plan["integration"], count=info["count"], seed=seed)
    result = backend.apex(tools, "integrate", settings, work)
    if seed:
        require(digest(work / "seed.p4p") == digest(source / "seed.p4p"), "Seed changed")
    require(result["scans"] > 0 and len(result["resolution"]) == result["scans"]
            and all(abs(r - settings["resolution"]) <= max(1e-7, r * 1e-6)
                    for r in result["resolution"]),
            "Resolution readback mismatch")
    require(len(result["frame_counts"]) == result["scans"]
            and sum(result["frame_counts"]) == info["count"], "Incomplete frame coverage")
    require(result["raw"] and len(set(result["raw"])) == len(result["raw"]) == result["scans"],
            "No unique integration outputs")
    for name in result["raw"]:
        inside(work, name, ".raw")
    file(work / "integrated.p4p")
    for p in (source / "frames").iterdir():
        require(digest(p) == digest(folder / p.name), "Staged frame changed")
    save(work / "integration.json", result)


def scale(work, source, integrated, plan, backend, tools):
    meta = read(integrated / "integration.json")
    settings = dict(plan["scaling"])
    require(meta["lattice"] == settings["lattice"], "Review lattice before scaling")
    copy(integrated / "integrated.p4p", work / "input.p4p")
    copy(sorted((source / "frames").iterdir())[0], work / "first.sfrm")
    settings["raw"] = []
    for name in meta["raw"]:
        p = inside(integrated, name, ".raw")
        copy(p, work / p.name)
        settings["raw"].append(p.name)
    inputs = {p: digest(p) for p in work.iterdir()}
    result = backend.apex(tools, "scale", settings, work)
    require(all(digest(p) == stamp for p, stamp in inputs.items()), "Scaling inputs changed")
    data = inside(work, result["table"], ".hkl")
    file(data.with_suffix(".abs"))
    quality = analysis.table(data, simulated=backend is not engine)
    quality["lineage"] = observations.audit([work / p for p in settings["raw"]], data)
    require(quality["lineage"]["scaled_count"] == quality["rows"],
            "Scaled output row counts disagree")
    for key in ("rejected_percent", "redundancy", "transmission_ratio"):
        quality[key] = number(result[key])
    require(0 <= quality["rejected_percent"] <= 100 and quality["redundancy"] > 0
            and quality["transmission_ratio"] > 0, "Review scaling metrics")
    save(work / "quality.json", quality)
    save(work / "scaled.json", {"table": result["table"]})


def advance(run, requested, tools, *, solution=None, alerts=None, simulation=False,
            confirm_cell=False, instructions=None):
    steps, info, plan, stage = context(run)
    require(stage == requested and stage != "human_review", "Check the next stage with status")
    require(info["simulated"] == simulation, "Simulation and native runs cannot be mixed")
    require((solution is not None) == (stage == "refine" and plan["solve"]),
            "Give a solution number only at refinement after solving")
    require(not alerts or stage == "analyse", "Provide report text at analysis only")
    handoff = (info["from_frames"] and not simulation and
               (stage == "solve" or (stage == "refine" and not plan["solve"])))
    require(handoff == confirm_cell, "Verify cell, wavelength and basis, then use --confirm-cell")
    require(not instructions or handoff, "Provide instructions only at the frame handoff")
    backend = engine
    if simulation:
        from . import simulation as backend

    source = steps["source"]
    work = attempt(run, stage)
    if stage == "integrate":
        integrate(work, source, plan, info, backend, tools)
    elif stage == "scale":
        scale(work, source, steps["integrate"], plan, backend, tools)
    elif stage in ("solve", "refine"):
        if "scale" in steps:
            scaled = steps["scale"]
            data = inside(scaled, read(scaled / "scaled.json")["table"], ".hkl")
        else:
            data = source / "input.hkl"
        model = source / "input.ins"
        if handoff:
            if instructions:
                require(not model.exists() and instructions.suffix.lower() in (".ins", ".res"),
                        "Instruction file was already frozen or has an invalid suffix")
                model = work / "reviewed.ins"
                copy(instructions, model)
            require(not generated_input(file(model)), "No generated model on a frame run")
            save(work / "cell-review.json", {
                "user_confirmed": True, "cell_sha256": digest(steps["integrate"] / "integrated.p4p"),
                "instructions_sha256": digest(model), "table_sha256": digest(data)})
        if stage == "solve":
            backend.solve(tools, work, model, data)
        else:
            if solution is not None:
                solved = steps["solve"]
                choices = read(solved / "solutions.json")
                require(1 <= solution <= len(choices), "Unknown solution")
                stem = choices[solution-1]["stem"]
                model = inside(solved, stem + ".res", ".res")
                data = inside(solved, stem + ".hkl", ".hkl")
                save(work / "selection.json", {"solution": solution})
            analysis.table(data, simulated=simulation)
            backend.refine(tools, work, model, data, {})
    elif stage == "stress":
        baseline = steps["refine"]
        engine.distinct(baseline / "model.ins", plan["trials"])
        if not simulation:
            expected = read(baseline / "program.json")["sha256"]
            require(engine.identity(tools) == expected, "Refinement program changed")
        for i, changes in enumerate(plan["trials"], 1):
            trial = work / f"trial-{i:02}"
            trial.mkdir()
            model = baseline / "model.ins"
            data = baseline / "model.hkl"
            backend.refine(tools, trial, model, data, changes)
            if not simulation:
                require(read(trial / "program.json")["sha256"] == expected,
                        "Refinement program changed")
            require(digest(trial / "model.hkl") == digest(data), "Trial input mismatch")
            require(digest(trial / "model.ins") != digest(model), "Trial did not change inputs")
    else:
        folders = [steps["refine"]] + sorted(steps["stress"].glob("trial-*"))
        require(len(folders) == len(plan["trials"])+1, "Trial set incomplete")
        for folder in folders:
            require(digest(folder / "model.hkl") == digest(folders[0] / "model.hkl"),
                    "Observation sets changed")
        analysis.report(work, steps, folders, alerts, simulated=simulation,
                        generated=info["generated_example"])
    commit(run, steps, stage, work)
    return work
