"""Contract tests with invented files and simple local stand-ins."""

from pathlib import Path
import sys
from types import SimpleNamespace as Object
import pytest

from scxrd_flow import apex_bridge as bridge, observations, simulation as sim
from scxrd_flow.records import Stop


def test_coverage(tmp_path):
    group = Object(filepat=str(tmp_path / "scan_%03d"), ext=".sfrm", numbers=[1, 2])
    selected = [tmp_path / f"scan_{i:03d}.sfrm" for i in (1, 2)]
    assert bridge.coverage([group], selected) == [2]
    for bad in (selected[:1], selected*2, []):
        with pytest.raises(RuntimeError):
            bridge.coverage([group], bad)


def test_readback(tmp_path):
    path = tmp_path / "runtime.ini"
    sim.put(path, "[INTEGRATE]\nRESMAX=1.0,1.0\n")
    assert bridge.runtime_limits(path, 2, 1.) == [1., 1.]
    with pytest.raises(RuntimeError):
        bridge.runtime_limits(path, 1, 1.)
    with pytest.raises(RuntimeError):
        bridge.runtime_limits(path, 2, 2.)


@pytest.mark.parametrize("seed", [False, True])
def test_integration_contract(tmp_path, monkeypatch, seed):
    monkeypatch.chdir(tmp_path)
    frames = tmp_path / "frames"
    frames.mkdir()
    sim.put(frames / "run_001.sfrm")
    group = Object(filepat=str(frames / "run_%03d"), ext=".sfrm", numbers=[1])
    sim.put(tmp_path / "seed.p4p")
    fake = Object(lsqp=Object(GetBravaisLattice=lambda: "demo"),
                  toP4P=lambda: Object(write=lambda path: sim.put(Path(path))))
    monkeypatch.setattr(bridge, "setup", lambda path: fake)
    monkeypatch.setattr(bridge, "load_cell", lambda *args: None)

    class Cell:
        def __init__(self, **kwargs):
            assert not seed and not kwargs["collect"]

        def perform(self, params):
            params.scangroups = [group]

    class Worker:
        def __init__(self, **kwargs):
            pass

        def _configure(self, params):
            return {"INTEGRATE": {}}, None

        def _integrate(self, params, **kwargs):
            ini, _ = self._configure(params)
            assert float(ini["INTEGRATE"]["RESMAX"]) == 1.0
            path = tmp_path / "settings.ini"
            sim.put(path, "[INTEGRATE]\nRESMAX=1.0\n")
            sim.put(tmp_path / "scan.raw", sim.fake_table())
            sim.put(tmp_path / "run_0m._ls", "End global unit cell refinement")
            params.rawfns = ["scan.raw"]
            self._SaintMixin__ini = Object(p4pFile=lambda: "initial.p4p")
            self._SaintMixin__saint = Object(
                _Integration__inifn=path, state=lambda: 0, ProcessState=Object(NotRunning=0),
                normalExit=lambda: True, exitCode=lambda: 0)

    monkeypatch.setitem(sys.modules, "automation2", Object())
    monkeypatch.setitem(sys.modules, "automation2.integration", Object(SaintOffline=Worker))
    monkeypatch.setitem(sys.modules, "automation2.unitcell", Object(
        UnitCell=Cell, scangroups=Object(scanDirectoryForImageFiles=lambda **kw: [group])))
    result = bridge.integrate({"seed": seed, "index_resolution": 2, "resolution": 1,
                               "hardware": False, "sigma": 1, "seconds": 10, "count": 1})
    assert result["frame_counts"] == [1] and result["raw"] == ["scan.raw"]


def test_scaling_contract(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for name in ("first.sfrm", "input.p4p", "one.raw"):
        sim.put(tmp_path / name)
    fake = Object(lsqp=Object(GetBravaisLattice=lambda: "demo"))
    monkeypatch.setattr(bridge, "setup", lambda path: fake)
    monkeypatch.setattr(bridge, "load_cell", lambda *args: None)

    class Local:
        def __init__(self, *args):
            pass

        def generateHklFile(self, *args, **kwargs):
            assert kwargs["fileType"] == "unmerged"
            sim.put(tmp_path / "output.hkl", sim.fake_table())
            sim.put(tmp_path / "output.abs")

        def runSadabs(self, files, group, **kwargs):
            assert files == ["one.raw"] and group == "demo"
            self.generateHklFile("output", fileType=None)
            return Object(ok=True, hklFile="output.hkl", redundancy=1,
                          transRatio=1, totalPercentRejected=0)

    monkeypatch.setitem(sys.modules, "PyQt5", Object(
        QtWidgets=Object(QApplication=Object(instance=lambda: True))))
    monkeypatch.setitem(sys.modules, "interface", Object(sadabs2=Object(Sadabs=Local)))
    monkeypatch.setitem(sys.modules, "automation2", Object(scaling=Object(
        SilentQuestion=lambda: None, progressdialog=Object(ProgressDialog=lambda *a, **k: None))))
    result = bridge.scale({"lattice": "demo", "raw": ["one.raw"], "point_group": "demo"})
    assert result["table"] == "output.hkl"


def test_duplicate_key_is_ambiguous(tmp_path):
    table = tmp_path / "output.hkl"
    raw = tmp_path / "input.raw"
    sim.put(table, sim.fake_table())
    sim.put(raw, sim.fake_table().splitlines()[0] + "\n" + sim.fake_table())
    info = observations.audit([raw], table)
    assert info["missing_count"] == 1 and info["ambiguous_missing"] == 1


def test_batch_cannot_be_invented(tmp_path):
    table = tmp_path / "output.hkl"
    raw = tmp_path / "input.raw"
    sim.put(table, sim.fake_table())
    sim.put(raw, sim.fake_table().replace("   1\n", "   2\n"))
    with pytest.raises(Stop):
        observations.audit([raw], table)
