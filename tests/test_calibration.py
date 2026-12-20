"""Exercise the optional replay boundary with generated files only."""

from scxrd_flow import simulation
from scxrd_flow.records import save, copy
from scxrd_flow.robustness import scaling
import pytest


@pytest.mark.parametrize("confirmed,changed", [(False, True), (True, False), (True, True)])
def test_ordered_replay(tmp_path, monkeypatch, confirmed, changed):
    steps = {name: tmp_path/name for name in ("refine", "integrate", "source", "scale")}
    for folder in steps.values():
        folder.mkdir()
    raw = ["first.raw", "second.raw"]
    save(steps["integrate"]/"integration.json", {"raw": raw})
    original = simulation.fake_table()
    alternate = original.replace("    4.00", "    5.00", 1)
    base = steps["refine"]
    save(base/"program.json", {"sha256": "generated"})
    simulation.put(base/"model.ins")
    simulation.put(base/"model.hkl", original)
    plan = {"solve": False, "integration": {"sigma": 2, "resolution": 1,
            "seconds": 30, "hardware": False}, "trials": [{"cycles": 2}],
            "scaling": {"lattice": "X", "point_group": "1"}}

    def populate(folder, name, body):
        for i, part in enumerate(raw):
            simulation.put(folder/part, str(i))
        save(folder/"request.json", {"stage": "scale", "settings": {"raw": raw}})
        save(folder/"scaled.json", {"table": "data.hkl"})
        save(folder/"quality.json", {"rejected_percent": 1})
        simulation.put(folder/"data.hkl", body)
        simulation.put(folder/"data.abs", "Point group = "+name)

    def scale(folder, source, integrated, revised, backend, tools):
        assert revised["scaling"]["point_group"] == "2"
        populate(folder, "2" if confirmed else "1", alternate if changed else original+"extra text")

    def refine(tools, work, model, observations, changes):
        assert confirmed and changed and not changes
        copy(model, work/"model.ins")
        save(work/"program.json", {"sha256": "generated"})

    populate(steps["scale"], "1", original)
    monkeypatch.setattr(scaling.workflow, "scale", scale)
    monkeypatch.setattr(scaling.engine, "identity", lambda tools: "generated")
    monkeypatch.setattr(scaling.engine, "refine", refine)
    monkeypatch.setattr(scaling, "audit", lambda folder: {"generated": True})
    monkeypatch.setattr(scaling.analysis, "compare", lambda folders: [{"generated": True}])
    report = scaling.rescale(tmp_path, steps, plan, {}, "2")
    assert (report["status"] == "executed") == (confirmed and changed)
    assert (tmp_path/"refitted").is_dir() == (confirmed and changed)
    assert len(report["ordered_sources"]) == 2


def test_measurement_multiset_includes_batch_and_repeats(tmp_path):
    text = simulation.fake_table().splitlines(keepends=True)
    records, tail = text[:4], text[4:]
    for i, rows in enumerate([records, records[::-1], records + [records[0]],
                              [records[0][:28]+"   2\n"]+records[1:]]):
        simulation.put(tmp_path/str(i), "".join(rows+tail))
    a, b, c, d = (scaling.observations(tmp_path/str(i)) for i in range(4))
    assert a == b and a != c and a != d
