import pytest

from scxrd_flow import engine, simulation as sim, workflow as flow
from scxrd_flow.cli import main
from scxrd_flow.records import Stop, read


def inputs(tmp_path, raw=True, solve=True):
    run = tmp_path / "run"
    script = tmp_path / "input.ins"
    sim.put(script, sim.INPUT)
    plan = {"solve": solve, "trials": sim.TRIALS}
    if raw:
        frames = tmp_path / "frames"
        frames.mkdir()
        sim.put(frames / "test.sfrm")
        plan.update(integration={"sigma": 1, "hardware": False, "seconds": 120,
                                 "resolution": 1, "index_resolution": 2},
                    scaling={"point_group": "demo", "lattice": "demo"})
        source = {"frames": frames}
    else:
        table = tmp_path / "in.hkl"
        sim.put(table, sim.fake_table())
        source = {"hkl": table}
    return run, script, plan, source


def step(run, name, **opts):
    return flow.advance(run, name, {}, simulation=True, **opts)


def test_simulation_isolated(tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("external program")
    monkeypatch.setattr(engine.subprocess, "run", forbidden)
    run = sim.demo(tmp_path / "example")
    stages, info, plan, state = flow.context(run)
    assert len(stages) == 7 and state == "human_review"
    assert info["simulated"]
    report = read(stages["analyse"] / "review.json")
    assert report["simulated"] and len(report["fits"]) == 5
    assert report["alerts"]["levels"]["C"] == 1
    assert report["fits"][0]["common"]["count"] == 2
    assert report["fits"][0]["outside_common"] == 2
    assert report["fits"][0]["opposite_pairs"] == 1
    assert "SIMULATION" in (stages["analyse"] / "review.md").read_text(encoding="utf-8")


def test_seed(tmp_path):
    run, script, plan, source = inputs(tmp_path)
    seed = tmp_path / "cell.p4p"
    sim.put(seed)
    with pytest.raises(Stop):
        flow.start(run, plan, script, seed=seed, **source)
    del plan["integration"]["index_resolution"]
    flow.start(run, plan, script, seed=seed, **source, simulated=True)
    assert (step(run, "integrate") / "seed.p4p").read_bytes() == seed.read_bytes()


@pytest.mark.parametrize("stage", ["scale", "solve", "refine", "stress", "analyse"])
def test_cannot_jump(tmp_path, stage):
    run, script, plan, source = inputs(tmp_path)
    flow.start(run, plan, script, **source, simulated=True)
    with pytest.raises(Stop):
        step(run, stage)
    with pytest.raises(Stop):
        flow.advance(run, "integrate", {})
    assert flow.context(run)[-1] == "integrate"


def test_failed_attempt_preserved(tmp_path, monkeypatch):
    run, script, plan, source = inputs(tmp_path)
    flow.start(run, plan, script, **source, simulated=True)
    with monkeypatch.context() as m:
        m.setattr(sim, "apex", lambda *args: {"scans": 1, "resolution": [5]})
        with pytest.raises(Stop):
            step(run, "integrate")
    assert (run / "integrate-0001").is_dir()
    assert step(run, "integrate").name == "integrate-0002"
    assert flow.context(run)[-1] == "scale"


def test_altered_input_blocks_continuation(tmp_path):
    run, script, plan, source = inputs(tmp_path, raw=False)
    flow.start(run, plan, script, **source, simulated=True)
    work = step(run, "solve")
    with (work / "model_a.hkl").open("a", encoding="ascii") as f:
        f.write("changed")
    with pytest.raises(Stop):
        step(run, "refine", solution=1)


def test_manual_solution_selection(tmp_path):
    run, script, plan, source = inputs(tmp_path, raw=False)
    flow.start(run, plan, script, **source, simulated=True)
    step(run, "solve")
    for bad in (None, 0, 2, -1):
        with pytest.raises(Stop):
            step(run, "refine", solution=bad)
    step(run, "refine", solution=1)
    step(run, "stress")
    assert read(step(run, "analyse") / "review.json")["state"] == "human_review"


def test_direct_refinement(tmp_path):
    run, script, plan, source = inputs(tmp_path, raw=False, solve=False)
    flow.start(run, plan, script, **source, simulated=True)
    step(run, "refine")
    step(run, "stress")
    step(run, "analyse")
    assert len(flow.context(run)[0]) == 4


def test_refuse_unknown_settings(tmp_path):
    run, script, plan, source = inputs(tmp_path)
    plan["unexpected"] = "OpaqueMarker"
    with pytest.raises(Stop):
        flow.start(run, plan, script, **source)
    with pytest.raises(Stop):
        engine.tool({"shelxl": "example", "other": "OpaqueMarker"}, "shelxl")


def test_no_run_in_source(tmp_path):
    _, script, plan, source = inputs(tmp_path)
    with pytest.raises(Stop):
        flow.start(source["frames"] / "inside", plan, script, **source)


def test_commands(tmp_path, capsys):
    folder = tmp_path / "demo"
    assert main(["demo", str(folder)]) == 0
    assert main(["status", str(folder / "run")]) == 0
    assert main(["demo", str(folder)]) == 2
    assert main(["template", str(tmp_path / "setup")]) == 0
    assert main(["status", str(tmp_path / "OpaqueMarker")]) == 1
    log = capsys.readouterr()
    assert "SIMULATION" in log.out and "human_review" in log.out
    assert "OpaqueMarker" not in log.err and str(tmp_path) not in log.out + log.err


def test_duplicate_config_fields(tmp_path):
    path = tmp_path / "options.json"
    sim.put(path, '{"solve":false,"solve":true}')
    with pytest.raises(Stop):
        read(path)



def test_unchanged_control_is_rejected(tmp_path):
    p = tmp_path / "test.ins"
    sim.put(p, "UNIT 1\nL.S. 5\nWGHT 0.10 0.20\nHKLF 4\nEND\n")
    for trial in ([{"weights": [0.1, 0.2]}], [{"cycles": 5}],
                  [{"weights": [1, 1]}, {"weights": [1, 1], "cycles": 5}]):
        with pytest.raises(Stop):
            engine.distinct(p, trial)


def test_reject_simulated_native_table(tmp_path):
    run, script, plan, source = inputs(tmp_path, raw=False)
    alternate = tmp_path / "native.ins"
    sim.put(alternate, "TITL Other\nUNIT 1\nHKLF 4\nEND\n")
    with pytest.raises(Stop, match="simulation marker"):
        flow.start(run, plan, alternate, **source)


def test_conflicting_source_versions(tmp_path, monkeypatch):
    run, script, plan, source = inputs(tmp_path)
    flow.start(run, plan, script, **source, simulated=True)
    step(run, "integrate")
    original = sim.apex

    def changed(tools, stage, settings, work):
        with (work / "input.p4p").open("a", encoding="ascii") as handle:
            handle.write("changed")
        return original(tools, stage, settings, work)

    monkeypatch.setattr(sim, "apex", changed)
    with pytest.raises(Stop):
        step(run, "scale")



def test_generated_table_without_original_title(tmp_path):
    run, _, plan, _ = inputs(tmp_path, raw=False)
    script = tmp_path / "other.ins"
    sim.put(script, "TITL Other\nUNIT 1\nHKLF 4\nEND\n")
    data = tmp_path / "new.hkl"
    sim.put(data, sim.fake_table().replace("SIMULATION ONLY", "GENERATED EXAMPLE"))
    flow.start(run, plan, script, hkl=data)
    assert flow.context(run)[1]["generated_example"]


def test_frame_run_can_defer_instructions(tmp_path):
    run, _, plan, source = inputs(tmp_path)
    flow.start(run, plan, None, **source)
    assert flow.context(run)[-1] == "integrate"


def test_frame_handoff_requires_confirmation(tmp_path, monkeypatch):
    run, _, plan, source = inputs(tmp_path)
    flow.start(run, plan, None, **source)
    steps, info, _, _ = flow.context(run)
    monkeypatch.setattr(flow, "context", lambda directory: (steps, info, plan, "solve"))
    with pytest.raises(Stop, match="confirm-cell"):
        flow.advance(run, "solve", {})
