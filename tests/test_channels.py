"""Synthetic regression checks for ordered channels, uncertainty and replay."""

import math
from xml.etree import ElementTree

import pytest

from scxrd_flow import cli, engine
from scxrd_flow.records import Stop, inventory, save
from scxrd_flow.robustness import channels, channel_report, native, observed, suite


def pair(i, a, b, s=1., t=2.):
    return channels.pair(i, (10+i, a, s, 2*i, [1]), (13+i*i, b, t, 2*i+1, [3]))


def test_unequal_errors_and_independent_channels():
    item = pair(0, 3., 7., 2., 5.)
    stats, (r,) = channels.review([item])
    assert "ratio_obs" not in item
    assert r["mean_obs"] == 5 and r["diff_obs"] == 4
    assert r["mean_sigma"] == pytest.approx(math.sqrt(29)/2)
    assert r["covariance"] == 10.5
    assert r["ratio_obs"] == .8
    assert r["ratio_sigma"] == pytest.approx(math.hypot(14, 15)/25)
    assert stats["status"] == "indeterminate"


def test_threshold_and_no_denominator():
    items = [pair(i, x, x) for i, x in enumerate([100., 1., 1.01, 0., -5.])]
    stats, rows = channels.review(items)
    assert stats["discrepancy"]["diff"] is None and stats["discrepancy"]["ratio"] is None
    assert stats["status"] == "indeterminate" and stats["log_count"] == 3
    assert [r["group"] for r in rows if not r["ratio_exclusion"]] == [0, 2]
    assert rows[1]["ratio_sigma"] is None
    assert channels.review([])[0]["status"] == "indeterminate"
    with pytest.raises(Stop):
        pair(2, 2., 3., 0.)


@pytest.mark.parametrize("key", ["mean", "diff"])
def test_influence_is_exact_refit(key):
    items = [pair(i, 10+i, 14+i*i+(i == 4)*30, i+1.) for i in range(10)]
    stats, rows = channels.review(items)
    fit = stats["fits"][key]
    assert stats["status"] == "human_review"
    assert 4 in fit["flagged"] and len(rows) == 10
    for j, row in enumerate(rows):
        other = channels.line(rows[:j]+rows[j+1:], key)
        assert row[key+"_slope_change"] == pytest.approx(other["slope"]-fit["slope"], abs=1e-12)


def test_nonidentifiable_branch_cannot_pass():
    points = {i: pair(i, 2+i, 17-i) for i in range(6)}
    for row in points.values():
        row["diff_model"] = 0.
    result = channel_report.build({"baseline": points}, {}, {})
    assert result["indeterminate"] == ["baseline-full", "baseline-shared"]


def test_restrict_to_exact_group_intersection():
    points = {i: pair(i, i+3, 13+i*i) for i in range(12)}
    other = {i: pair(i, i+5, 13+i*i*.5) for i in range(6, 18)}
    files = {}
    report = channel_report.build({"baseline": points, "cut": other}, {}, files)
    assert report["shared_count"] == 6
    assert report["shared_digest"] == observed.stamp(list(range(6, 12)))
    assert len(files["baseline-shared.csv"].splitlines()) == 7
    assert files["baseline-shared.csv"] != files["cut-shared.csv"]
    for name, data in files.items():
        if name.endswith(".svg"):
            assert ElementTree.fromstring(data).tag.endswith("svg")


def test_fresh_receipt_cannot_hide_modified_plot(tmp_path):
    d = observed.example()
    files = {}
    result = suite.evaluate(d, True, files=files)
    assert result["channels"]["shared_count"] == 92
    assert result["channels"]["baseline"]["count"] == 144
    assert len(result["stages"]) == 14
    save(tmp_path/"input.json", d)
    files["weight-shared.svg"] = files["weight-full.svg"]
    channel_report.deliver(tmp_path, files)
    suite.seal(tmp_path, result)
    with pytest.raises(Stop, match="does not reproduce"):
        suite.verify(tmp_path)


def test_changed_result_is_detected_even_when_sealed(tmp_path):
    src = observed.example()
    files = {}
    result = suite.evaluate(src, files=files)
    result["stages"][2]["results"]["estimate"] += .05
    save(tmp_path/"input.json", src)
    channel_report.deliver(tmp_path, files)
    suite.seal(tmp_path, result)
    assert cli.main(["suite", str(tmp_path), "--verify"]) == 1


def test_native_evidence_uses_each_printed_order_and_file(tmp_path):
    tags = ["index_h", "index_k", "index_l", "F_squared_calc", "F_squared_meas",
            "F_squared_sigma", "observed_status"]
    fcf = ["loop_"] + ["_refln_"+t for t in tags]
    for i in range(1, 9):
        fcf.extend([f"{i} 0 0 {12+i*i} {14+i*i} 1 o", f"-{i} 0 0 {10+i} {9+i} 2 o"])
    fcf.extend(["9 0 0 70 72 1 o", "-9 0 0 61 62 1 x"])
    controls = "EXTI 0\nHKLF 4\n"
    for ext in ("ins", "res", "hkl", "lst", "fcf"):
        (tmp_path/("model."+ext)).write_text("\n".join(fcf) if ext == "fcf" else controls,
                                            encoding="ascii")
    cards = dict(engine.active(controls))
    entry = {"same_stem_files": {k.split(".")[1]: v for k, v in inventory(tmp_path).items()},
             "input_controls": cards, "output_controls": cards}
    files = {}
    result = native.channel_views([tmp_path], [entry], "example", files)
    assert result["shared_count"] == 8 and not result["indeterminate"]
    assert b'"unmatched": 1' in files["summary.json"]
    assert b'"correction"' in files["summary.json"]
    other = dict(entry, output_controls=dict(cards, EXTI=()))
    with pytest.raises(Stop):
        native.channel_views([tmp_path], [other], "example", {})
    with (tmp_path/"model.hkl").open("a", encoding="ascii") as stream:
        stream.write("changed")
    with pytest.raises(Stop):
        native.channel_views([tmp_path], [entry], "example", {})


def test_flags_cannot_be_silently_ignored(tmp_path):
    out = tmp_path/"review"
    assert cli.main(["suite", str(out), "--demo", "--channels"]) == 1
    assert cli.main(["suite", str(out), "--demo", "--source-run", "other"]) == 1
    assert not out.exists()


def test_preview_samples_each_layer_separately():
    _, rows = channels.review([pair(2, 2., 3.), pair(3, 8., 70.)])
    points = rows[:1]*3000 + rows[1:]
    svg = channel_report.plot(points, "illustration", 100.)
    assert b"#00865c" in svg and b"Preview" in svg


@pytest.mark.parametrize("changed", [{"generated_example": True}, {"acquisition": {"scans": 4}}])
def test_review_must_preserve_source_declaration(changed, monkeypatch):
    mode = dict(generated_example=False, from_frames=False)
    monkeypatch.setattr(native, "review_inputs", lambda src: ({}, mode, {}, "receipt", [], []))
    review = dict(generated_example=False, acquisition=None, replay=None, scaling=None)
    with pytest.raises(Stop, match="provenance"):
        native.verify_channels(None, {**review, **changed}, {})


def test_non_object_receipt_is_a_controlled_failure(tmp_path):
    save(tmp_path/"receipt.json", [])
    assert cli.main(["suite", str(tmp_path), "--verify"]) == 1
