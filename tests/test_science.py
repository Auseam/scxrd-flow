import pytest

from scxrd_flow import analysis, engine, simulation as sim
from scxrd_flow.records import Stop

MODEL = "TITL Example\nUNIT 1\nL.S. 5\nWGHT 0.10 0.20\nHKLF 4\nEND\nWGHT 9 9\n"


@pytest.mark.parametrize("setting", [
    {"cycles": 0}, {"cycles": 1.5}, {"weights": [1]}, {"weights": [1, float("nan")]},
    {"resolution": [1, 2]}, {"resolution": [-1, -2]}, {"resolution": [1]},
    {"extinction": "value"}, {"arbitrary": True}, {"weights": [True, 1]},
])
def test_invalid_controls(setting):
    with pytest.raises(Stop):
        engine.prepare(MODEL, setting)


def test_control_changes_are_local():
    altered = engine.prepare(MODEL, {"cycles": 4, "weights": [0.2, 0.3],
                                     "resolution": [10, 1], "extinction": 0.001})
    assert "SHEL 10 1" in altered and "EXTI 0.001" in altered
    assert "L.S. 4" in altered and "L.S. 5" not in altered
    assert altered.count("WGHT") == 1 and "WGHT 9" not in altered
    assert altered.count("LIST 4") == 1
    assert "EXTI" not in engine.prepare(altered, {"extinction": None})


@pytest.mark.parametrize("text", ["+outside", "++other", "LIST 4\nLIST 4"])
def test_reject_ambiguous_input(text):
    with pytest.raises(Stop):
        engine.prepare(text + "\n" + MODEL, {})


def test_hkl_mode():
    with pytest.raises(Stop):
        engine.prepare(MODEL.replace("HKLF 4", "HKLF 5"), {})


def test_unfinished_listing(tmp_path):
    res, lst = tmp_path / "m.res", tmp_path / "m.lst"
    sim.put(res, "CELL 1 2 3 4 90 90 90\nHKLF 4\nREM R1 = 0.1\n"
            "REM wR2 = 0.1, GooF = S = 1.0\nEND\n")
    sim.put(lst, "job not finished at timeout\n")
    with pytest.raises(Stop):
        analysis.summary(res, lst)
    complete = tmp_path / "complete.lst"
    sim.put(complete, "+ model finished at 12:00:00   Total elapsed time\n")
    assert analysis.summary(res, complete)["gof"] == 1.0


def test_empty_table_rejected(tmp_path):
    path = tmp_path / "empty.hkl"
    sim.put(path, "   0   0   0\n")
    with pytest.raises(Stop):
        analysis.table(path)


@pytest.mark.parametrize("tail", ["1 0 0 1 1 1 o\n1 0 0 1 1 1 o", "1 0 0 1 1 0 o",
                                   "1 0 0 1 1 1", "1 0 0 1 1 1 invalid"])
def test_malformed_fcf(tmp_path, tail):
    f = tmp_path / "table.fcf"
    sim.put(f, "data_test\nloop_\n" + "".join("_refln_" + s + "\n" for s in (
        "index_h", "index_k", "index_l", "F_squared_calc", "F_squared_meas",
        "F_squared_sigma", "observed_status")) + tail)
    with pytest.raises(Stop):
        analysis.reflections(f)


def test_fcf_reordered_columns(tmp_path):
    f = tmp_path / "test.fcf"
    sim.put(f, "loop_\n_refln_index_k\n_refln_index_l\n_refln_index_h\n"
            "_refln_observed_status\n_refln_F_squared_sigma\n_refln_F_squared_meas\n"
            "_refln_F_squared_calc\n0 1 2 o 2 3 4\n")
    assert analysis.reflections(f) == {(2, 0, 1): (4, 3, 2, "o")}


def test_common_residual_calculation():
    rows = {(1, 0, 0): (4, 9, 2, "o"), (2, 0, 0): (9, 9, 1, "o")}
    result = analysis.residuals(rows, [(1, 0, 0)])
    assert result["rms_standardized"] == 2.5
    assert result["amplitude_residual"] == pytest.approx(1/3)



@pytest.mark.parametrize("line,changed", [
    ("L.S. 5 1 2", {"cycles": 3}),
    ("WGHT 0.1 0.2 0.3", {"weights": [0.1, 0.3]}),
])
def test_no_silent_reset_of_extra_controls(line, changed):
    with pytest.raises(Stop, match="Extended control"):
        engine.prepare("UNIT 1\n" + line + "\nHKLF 4\nEND\n", changed)
