"""A traceable interface simulation. No program is launched and no pixels are read."""

from . import workflow
from .engine import prepare
from .records import save, copy

INPUT = "TITL SIMULATION ONLY\nUNIT 1\nL.S. 2\nHKLF 4\nEND\n"
MARKER = "SIMULATION ONLY\n"
TRIALS = [{"cycles": 3}, {"weights": [0.1, 0.2]},
          {"extinction": 0.001}, {"resolution": [10.0, 1.0]}]


def put(path, body=MARKER):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(body)


def template():
    return {"integration": {"hardware": False, "index_resolution": None,
                            "sigma": None, "resolution": None, "seconds": 3600},
            "scaling": {"lattice": "", "point_group": ""},
            "solve": True, "trials": []}


def fake_table():
    return "".join(f"{i:4d}{0:4d}{0:4d}{i*i:8.2f}{1:8.2f}{1:4d}\n"
                   for i in (1, -1, 2, -2, 0)) + MARKER


def apex(tools, stage, settings, work):
    if stage == "integrate":
        put(work / "integrated.p4p")
        put(work / "scan.raw", fake_table())
        return {"raw": ["scan.raw"], "resolution": [settings["resolution"]],
                "lattice": "demo", "scans": 1, "frame_counts": [settings["count"]]}
    put(work / "out.hkl", fake_table())
    put(work / "out.abs")
    return {"table": "out.hkl", "rejected_percent": 0, "redundancy": 2,
            "transmission_ratio": 1}


def solve(tools, work, model, data):
    copy(model, work / "model_a.res")
    copy(data, work / "model_a.hkl")
    save(work / "solutions.json", [{"stem": "model_a", "rows": 4}])


def refine(tools, work, model, data, changes):
    put(work / "model.ins", prepare(model.read_text(encoding="utf-8"), changes))
    copy(data, work / "model.hkl")
    put(work / "model.lst", MARKER + "simulator finished at end of input\n")
    put(work / "model.res", MARKER + "REM R1 = 0.1 for 4 data and 0.1 for all 4 data\n"
        "REM wR2 = 0.2, GooF = S = 1.0\nREM Highest difference peak 0.2, deepest hole -0.1\n")
    header = "data_demo\nloop_\n" + "".join("_refln_" + name + "\n" for name in (
        "index_h", "index_k", "index_l", "F_squared_calc", "F_squared_meas",
        "F_squared_sigma", "observed_status"))
    indices = (1, -1) if "resolution" in changes else (1, -1, 2, -2)
    put(work / "model.fcf", header + "".join(
        f"{i} 0 0 {i*i + 0.1} {i*i} 1 o\n" for i in indices))
    save(work / "controls.json", changes)


def demo(folder):
    folder.mkdir()
    frames = folder / "frames"
    frames.mkdir()
    put(frames / "frame_001.sfrm")
    put(frames / "frame_002.sfrm")
    put(folder / "example.ins", INPUT)
    put(folder / "alerts.txt", "DEMO123_ALERT_2_C invented\n1 ALERT level C\n")
    plan = template()
    plan["integration"].update(sigma=2, resolution=1, index_resolution=2)
    plan["scaling"].update(lattice="demo", point_group="demo")
    plan["trials"] = TRIALS
    run = folder / "run"
    workflow.start(run, plan, folder / "example.ins", frames=frames, simulated=True)
    for stage in ("integrate", "scale", "solve", "refine", "stress", "analyse"):
        workflow.advance(run, stage, {}, solution=1 if stage == "refine" else None,
                         alerts=folder / "alerts.txt" if stage == "analyse" else None,
                         simulation=True)
    workflow.context(run)
    return run
