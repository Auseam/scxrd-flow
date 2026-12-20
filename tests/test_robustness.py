"""Post-fit checks use generated values, isolated folders and no executables."""

from copy import deepcopy
import numpy as np
import pytest

from scxrd_flow import cli, simulation
from scxrd_flow.records import Stop, read, save
from scxrd_flow.robustness import estimates as est, models, observed as obs, suite


@pytest.fixture(scope="module")
def data():
    d = obs.example()
    t, r, f = obs.validate(d)
    v = obs.reduce_table(t, r, f, 1.)
    return d, t, r, f, v, est.pairs(t, v, d["reference"])


@pytest.fixture(scope="module")
def report(data):
    d = data[0]
    before = deepcopy(d)
    result = suite.evaluate(d, True)
    assert before == d
    assert result["decision"] == "human_review"
    assert result["complete_as_planned"] and not result["native"]
    assert [s["id"] for s in result["stages"]] == list(range(1, 15))
    assert all(s["status"] == "executed" for s in result["stages"])
    return {s["id"]: s["results"] for s in result["stages"]}


def test_scans_and_reduction(report):
    assert report[1]["connected"] and len(report[1]["overlap"]) == 6
    assert report[2]["accepted"] + report[2]["rejected"] == 864
    assert report[2]["coverage"] == 1
    assert len(report[2]["reversed_then_omissions"]) == 5
    assert abs(report[2]["reversed_then_omissions"][0]["delta"]) < 1e-7


def test_fit_masks_and_convergence(report):
    m = report[3]
    assert abs(m["estimate"]-.34) < 2*m["standard_error"]
    assert m["support"] == report[4]["mask"]
    assert not report[4]["absolute_density"]
    assert report[4]["peak"] > 0 > report[4]["hole"]
    assert [x["changed"] for x in report[5]["cases"]] == ["weight", "saturation"]
    assert all(x["same_mask"] for x in report[5]["cases"])
    assert all(not x["same_mask"] and x["fit"]["effective_limit"] <= x["fit"]["limit"]
               for x in report[6]["cases"])


def test_estimators_have_separate_random_streams(report):
    s = report[8]
    assert s["bootstrap_seed"] == 613 and s["recovery_seed"] == 614
    assert s["bootstrap_success"] == s["bootstrap_attempts"] == 400
    assert s["student"]["bounded_profile_95"][0] < .34 < s["student"]["bounded_profile_95"][1]
    assert s["recovery"][0]["attempts"] == 200 and abs(s["recovery"][1]["bias"]) < .01
    assert len(s["bias_cases"]) == 4 and len(s["response_sweep"]) == 8
    assert len(s["template_changes"]["trials"]) == 4
    assert report[7]["count"] == 144 and report[7]["outliers_over_3"] > 0
    assert all(len(x["scans"]) == 2 for x in report[7]["sources"])


def test_exact_deletion_matches_brute_force(data, report):
    rows = data[-1]["data"]
    refits = [est.gaussian(np.delete(rows, i, axis=0))["estimate"] for i in range(len(rows))]
    assert np.allclose(report[8]["leave_one_out"], [min(refits), max(refits)], atol=1e-12)


def test_scan_shift_matches_raw_replay(data, report):
    d, t, r, f, _, _ = data
    recalculated = r.copy()
    recalculated[recalculated[:, 1] == 0, 3] += 1.5
    group = est.pairs(t, obs.reduce_table(t, recalculated, f, 1.), d["reference"])
    value = report[8]["bias_cases"]["scan_offset"]["estimate"]
    assert abs(value - est.gaussian(group["data"])["estimate"]) < 1e-12
    ff, rr = f.copy(), r.copy()
    ff[:, 0] += 9
    rr[:, 1] += 9
    renamed = est.pairs(t, obs.reduce_table(t, rr, ff, 1.), d["reference"])
    cases = est.perturbations(renamed, 613)
    assert cases["scan_offset"]["scan"] == 9
    assert cases["bias_cases"]["scan_offset"]["estimate"] == pytest.approx(value)


def test_intersection_and_replay(report):
    shared = report[9]
    assert shared["shared"] == len(set(shared["ids"])) == 92
    assert len({row["data_digest"] for row in shared["fits"]}) == 1
    assert shared["fits"][0]["removed"] == 52
    assert report[13]["input_digest"] == report[2]["input_digest"]
    assert report[13]["matched"]["shared"] == 144
    assert abs(report[13]["matched_delta"]) > 1e-6
    assert not report[14]["systematic_effects_resolved"]


def test_grid_and_planes(report):
    assert report[10]["spread"] < 1e-6
    assert len(report[10]["edges"]) == 2
    assert len(report[11]["refits"]) == 10 and not report[11]["failed"]
    assert len(set(x["scale"] for x in report[11]["refits"])) > 1
    assert report[11]["best_grid_value"] == .34
    assert all(s["selected_frame_ids"] and s["count"] == len(s["planes"])
               for s in report[12]["slices"])


def test_incompatible_conventions_and_unidentifiable_model(data):
    _, t, _, _, v, group = data
    with pytest.raises(Stop):
        est.common([group, dict(group, basis="other")])
    bad = t.copy()
    bad[:, 7] = bad[:, 6]*1.01
    with pytest.raises(Stop):
        models.fit(bad, v)


def test_interval_does_not_replace_raw_estimate(data):
    rows = data[-1]["data"].copy()
    rows[:, 1] -= rows[:, 0]
    assert est.gaussian(rows)["estimate"] < 0
    result = est.robust_profile(rows)
    assert result["estimate"] < 0 and result["bounded_profile_95"][0] == 0


def test_disconnected_and_extreme_readings(data):
    _, t, r, f, _, _ = data
    isolated = r[r[:, 1] != 3]
    assert not obs.acquisition(t, isolated, f)["connected"]
    d = obs.example()
    d["plan"]["other_gain"] = 1e5
    assert not suite.evaluate(d)["complete_as_planned"]


@pytest.mark.parametrize("case", ["duplicate", "bad_frame", "negative", "unknown", "nan", "schema"])
def test_invalid_observations(case):
    d = obs.example()
    if case == "duplicate":
        d["readings"] *= 2
    if case == "bad_frame":
        d["readings"][0][2] = 999
    if case == "negative":
        d["readings"][0][4] = -1
    if case == "unknown":
        d["description"] = "extra"
    if case == "nan":
        d["frames"][1][-1] = float("nan")
    if case == "schema":
        d["schema"] = True
    with pytest.raises(Stop):
        obs.validate(d)


def test_explicit_skips_have_reasons():
    d = obs.example()
    d["plan"]["conditions"] = dict.fromkeys(d["plan"]["conditions"], False)
    stages = suite.evaluate(d)["stages"]
    assert all(x["status"] == "not_triggered" and x["results"]["reason"] for x in stages[10:13])
    assert stages[-1]["results"]["not_triggered"] == [11, 12, 13]


def test_missing_support_no_effect_and_repeated_masks():
    d = obs.example()
    d["plan"].update(slices=[777], cuts=[.82, .8200000001])
    for row in d["frames"]:
        row[4] = 1.
    result = suite.evaluate(d)
    assert not result["complete_as_planned"]
    assert result["stages"][-1]["results"]["missing"] == [6, 12, 13]


def test_preserve_failed_grid(data, monkeypatch):
    _, t, _, _, v, _ = data
    fit = models.fit

    def interrupted(*args, fixed):
        if fixed == .25:
            raise Stop("test")
        return fit(*args, fixed=fixed)

    monkeypatch.setattr(models, "fit", interrupted)
    result = models.profile(t, v, [0., .25, .5])
    assert result["failed"] == [.25] and len(result["refits"]) == 2


def test_cli_demo_input_and_receipt(tmp_path):
    run = tmp_path/"demo"
    assert cli.main(["suite", str(run), "--demo"]) == 0
    assert cli.main(["suite", str(run), "--verify"]) == 0
    other = tmp_path/"replay"
    assert cli.main(["suite", str(other), "--input", str(run/"input.json")]) == 0
    first, second = suite.verify(run), suite.verify(other)
    assert first["generated_here"] and not second["generated_here"]
    assert first["stages"] == second["stages"]
    save(run/"extra.json", {})
    assert cli.main(["suite", str(run), "--verify"]) == 1
    with (other/"result.json").open("a", encoding="utf-8") as stream:
        stream.write(" ")
    with pytest.raises(Stop):
        suite.verify(other)


def test_supplement_rejects_orchestration_mock(tmp_path):
    run = simulation.demo(tmp_path/"simulation")
    target = tmp_path/"review"
    assert cli.main(["suite", str(target), "--run", str(run)]) == 1
    assert not target.exists()


def test_inconsistent_receipt_kind(tmp_path):
    suite.seal(tmp_path, {"kind": "other", "native": True, "decision": "human_review"})
    with pytest.raises(Stop):
        suite.verify(tmp_path)
