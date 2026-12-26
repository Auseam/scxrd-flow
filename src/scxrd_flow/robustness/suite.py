"""A review after model fitting. No stage makes a scientific decision."""

import numpy as np
from ..records import Stop, require, save, read, digest, file, inventory
from . import observed as obs, models as model, estimates as est, channels, channel_report


def scan_trials(t, r, f, power, baseline):
    """Reverse row order, then remove scans individually and reduce afresh."""
    m = baseline[0]
    rows = []
    for scan in [None, *sorted({int(v) for v in f[:, 0]})]:
        subset = r[::-1] if scan is None else r[r[:, 1] != scan]
        try:
            reduced = obs.reduce_table(t, subset, f, power)
            result = model.fit(t, reduced)[0]
            rows.append({"omit": scan, "estimate": result["estimate"],
                         "count": result["count"], "same_mask": result["support"] == m["support"],
                         "delta": result["estimate"]-m["estimate"],
                         "agreement": reduced["audit"]["agreement"]})
        except (Stop, ValueError, ArithmeticError, np.linalg.LinAlgError):
            rows.append({"omit": scan, "unavailable": True})
    return rows


def evaluate(d, generated=False, *, files=None):
    with np.errstate(over="raise", divide="raise", invalid="raise", under="ignore"):
        return _evaluate(d, generated, files)


def _evaluate(d, generated, files):
    original = obs.stamp(d)
    t, r, f = obs.validate(d)
    p, ref = d["plan"], d["reference"]
    if generated:
        require(d["synthetic"] and obs.stamp(obs.example(d["seed"])) == original,
                "Generated example mismatch")
    ordered = obs.stamp([d["readings"], d["frames"], d["targets"]])
    entries, flags = [], []

    def record(label, result, status="executed"):
        entries.append({"id": len(entries)+1, "name": label, "status": status, "results": result})

    def conditional(label, control, compute):
        if not p["conditions"][control]:
            record(label, {"reason": "excluded by explicit input plan",
                           "plan_digest": obs.stamp(p)}, "not_triggered")
            return
        try:
            evidence = compute()
        except (Stop, ValueError, ArithmeticError, np.linalg.LinAlgError):
            record(label, {"reason": "insufficient support or numerical failure"}, "incomplete")
        else:
            record(label, evidence, "incomplete" if evidence.get("failed") else "executed")

    acquisition = obs.acquisition(t, r, f)
    record("scan_health", acquisition)
    if not acquisition["connected"]:
        flags.append("disconnected_scans")
    if acquisition["above_reference_limit"] or any(
            s["frame_gaps"] or s["nonincreasing_angles"] for s in acquisition["scans"]):
        flags.append("inspect_frames")

    reduced = obs.reduce_table(t, r, f, p["gain_power"])
    baseline = model.fit(t, reduced)
    m = baseline[0]
    scans = scan_trials(t, r, f, p["gain_power"], baseline)
    incomplete = any(row.get("unavailable") for row in scans)
    if incomplete or abs(scans[0]["delta"]) > 1e-6:
        flags.append("check_scan_processing")
    record("reduction", {**reduced["audit"], "input_digest": ordered,
                         "reversed_then_omissions": scans},
           "incomplete" if incomplete else "executed")
    record("reference_fit", m)
    if m["nonpositive_decay"] or m["parameter_correlation_max"] > .95:
        flags.append("check_nuisance_parameters")
    record("residual_projection", model.map_summary(t, reduced, baseline))

    series = {"baseline": channels.observation_rows(t, reduced, baseline)}

    def compare(name, **control):
        solution = model.fit(t, reduced, **control)
        series[name] = channels.observation_rows(t, reduced, solution)
        result = solution[0]
        return {"changed": next(iter(control)), "fit": result,
                "delta": result["estimate"]-m["estimate"],
                "same_mask": m["support"] == result["support"],
                "projection": model.map_summary(t, reduced, solution)}

    variants = [compare("weight", weight=p["weight"]),
                compare("saturation", saturation=p["saturation"])]
    record("one_factor_refits", {"cases": variants})
    cuts = [compare(f"cut-{i:02}", limit=v) for i, v in enumerate(p["cuts"], 1)]
    masks = len({row["fit"]["support"] for row in cuts})
    if masks < len(cuts):
        flags.append("duplicate_support")
    record("support_refits", {"cases": cuts, "distinct_masks": masks},
           "executed" if masks == len(cuts) else "incomplete")
    if any(abs(row["delta"]) > m["standard_error"] for row in variants+cuts):
        flags.append("model_control_shift")

    group = est.pairs(t, reduced, ref)
    stats = est.quality(group)
    stats["unused_targets"] = len(reduced["ids"])-2*stats["count"]
    record("group_information", stats)
    if stats["outliers_over_3"] or stats["high_leverage"]:
        flags.append("inspect_influential_groups")
    stability = est.sensitivity(group, d["seed"])
    stability.update(est.perturbations(group, d["seed"]))
    stability["template_changes"] = model.response_trials(t, reduced)
    failed = (stability["failed_deletions"] or
              any(row.get("unavailable") for row in stability["thresholds"]))
    record("estimator_sensitivity", stability, "incomplete" if failed else "executed")
    overlap = est.common([group]+[est.pairs(t, reduced, ref, v) for v in p["cuts"]])
    record("matched_support", {"limits": [None]+p["cuts"], **overlap})
    free = model.free_and_edges(t, reduced, p["starts"])
    record("starts_and_endpoints", free)
    if free["spread"] > max(m["standard_error"], 1e-6) or m["at_or_beyond_edge"]:
        flags.append("check_fit_range")

    conditional("fixed_grid", "profile", lambda: model.profile(t, reduced, p["grid"]))
    conditional("index_planes", "planes", lambda: model.planes(t, r, f, reduced, baseline, p["slices"]))

    def calibrate():
        alternate = obs.reduce_table(t, r, f, p["other_gain"])
        require(not (np.allclose(alternate["mean"], reduced["mean"], atol=1e-12, rtol=1e-12)
                     and np.allclose(alternate["sigma"], reduced["sigma"], atol=1e-12, rtol=1e-12)),
                "Calibration had no effect")
        other = model.fit(t, alternate)
        alternate_group = est.pairs(t, alternate, ref)
        shared = est.common([group, alternate_group])
        series["calibration"] = channels.observation_rows(t, alternate, other)
        a, b = [row["common"]["estimate"] for row in shared["fits"]]
        delta = other[0]["estimate"]-m["estimate"]
        if abs(delta) > m["standard_error"] or abs(b-a) > stability["gaussian"]["standard_error"]:
            flags.append("calibration_shift")
        return {"control": "gain_power", "input_digest": ordered,
                "original": reduced["audit"], "alternate": alternate["audit"],
                "refit": other[0], "delta": delta, "matched": shared, "matched_delta": b-a,
                "residual_projection": model.map_summary(t, alternate, other)}

    conditional("calibration_replay", "calibration", calibrate)
    views = channel_report.build(series, {"input_digest": original, "order": [0, 1]}, files)
    require(views["shared_digest"] == obs.stamp(overlap["ids"]),
            "Channel intersection differs from the matched fit")
    stats["channels"] = views["baseline"]
    entries[8]["results"]["channel_views"] = views["views"]
    if any(fit.get("flagged") for fit in views["baseline"]["fits"].values()):
        flags.append("inspect_channel_residuals")
    for name in views["indeterminate"]:
        stage = 7 if name == "baseline-full" else 9
        entries[stage-1]["status"] = "incomplete"
    if entries[10]["results"].get("minimum_on_edge"):
        flags.append("grid_edge")
    missing = [row["id"] for row in entries if row["status"] == "incomplete"]
    excluded = [row["id"] for row in entries if row["status"] == "not_triggered"]
    require(obs.stamp(d) == original, "Source changed during review")
    limits = stability["student"]["bounded_profile_95"]
    if not stability["scan_offset"]["affected_groups"]:
        flags.append("scan_offset_cancels")
    record("review", {"missing": missing, "not_triggered": excluded, "flags": flags,
                      "free_spread": free["spread"], "student_limits": limits,
                      "zero_inside_student_profile": limits[0] <= 0 <= limits[1],
                      "common_groups": overlap["shared"], "input_unchanged": True,
                      "independent_replication": False, "systematic_effects_resolved": False,
                      "remaining_questions": ["systematic bias", "model ambiguity",
                                              "independent replication"],
                      "next_action": "inspect flags, source records and alternative models",
                      "decision": "human_review"})
    return {"schema": 2, "kind": "observation_model", "channels": views,
            "synthetic_declared": d["synthetic"],
            "generated_here": generated, "input_digest": original, "native": False,
            "stages": entries, "complete_as_planned": not missing, "decision": "human_review"}


def seal(folder, result):
    save(folder / "result.json", result)
    save(folder / "receipt.json", {"files": inventory(folder), "schema": 2})


def verify(folder, source_run=None):
    receipt = read(file(folder / "receipt.json"))
    contents = inventory(folder)
    contents.pop("receipt.json")
    require(isinstance(receipt, dict) and receipt.get("schema") == 2, "Use the original software for an older review")
    require(receipt == {"files": contents, "schema": 2}, "Review files changed")
    result = read(file(folder / "result.json"))
    require(result["kind"] in ("observation_model", "native_supplement") and
            result["decision"] == "human_review" and
            result["native"] is (result["kind"] == "native_supplement"),
            "Unexpected review type")
    require(result["schema"] == 2, "Different review version")
    files = {}
    if result["kind"] == "observation_model":
        require(source_run is None, "An observation review takes no native source")
        source = read(file(folder / "input.json"))
        require(obs.stamp(source) == result["input_digest"], "Input differs from review")
        require([r["id"] for r in result["stages"]] == list(range(1, 15)),
                "Incomplete stage list")
        require(all(row["status"] in ("executed", "incomplete", "not_triggered") and
                    (row["status"] != "not_triggered" or row["id"] in (11, 12, 13))
                    for row in result["stages"]), "Unexpected stage status")
        incomplete = [row["id"] for row in result["stages"] if row["status"] == "incomplete"]
        require(incomplete == result["stages"][-1]["results"]["missing"], "Missing stage mismatch")
        expected = evaluate(source, result["generated_here"], files=files)
        require(obs.stamp(expected) == obs.stamp(result), "Observation review does not reproduce")
    else:
        require(result["comparisons"] and result["source_receipt"], "Missing workflow evidence")
        replay = result["replay"]
        if replay is not None:
            failures = [[row["kind"], row["index"]] for row in replay["trials"]
                        if row["status"] != "executed"]
            require(failures == replay["failed"], "Unreported failed refit")
        if result["channels"] is not None:
            from .native import verify_channels
            require(source_run is not None, "Provide --source-run to check local channel evidence")
            verify_channels(source_run, result, files)
        else:
            require(source_run is None, "No local channel evidence was requested")
        incomplete = ((result["channels"] and result["channels"]["indeterminate"]) or
                      (replay and replay["failed"]) or
                      (result["scaling"] and result["scaling"]["status"] != "executed"))
    require(result["complete_as_planned"] is (not incomplete), "Review state mismatch")
    if files:
        channel_report.deliver(folder, files, verify=True)
    else:
        require(not (folder/"channels").exists(), "Unexpected channel evidence")
    require(receipt["files"] == {k: v for k, v in inventory(folder).items() if k != "receipt.json"}
            and read(file(folder/"receipt.json")) == receipt, "Review changed during replay")
    return result


def execute(args):
    root = args.directory.absolute()
    require(not args.channels or (args.run and args.tools is None and args.axis is None and
                                  args.scaling is None), "Use --channels only with --run alone")
    require(not args.source_run or args.verify, "Use --source-run only with --verify")
    files = {}
    if args.verify:
        require(not args.tools and not args.axis and args.scaling is None and args.seed is None, "Verification is read only")
        result = verify(root, args.source_run)
    elif args.run:
        from .native import supplement
        require(args.seed is None and bool(args.tools) == (args.axis is not None or args.scaling is not None),
                "Use a tool file and a trial plan together for new native refits")
        result = supplement(root, args.run.absolute(), read(args.tools) if args.tools else None,
                            read(args.axis) if args.axis else None, args.scaling,
                            files=files if args.channels else None)
    else:
        require(not args.tools and not args.axis and args.scaling is None and (args.demo or args.seed is None),
                "Unexpected setting for an observation review")
        if args.demo:
            d = obs.example(613 if args.seed is None else args.seed)
        else:
            before = digest(args.input)
            d = read(args.input)
        result = evaluate(d, args.demo, files=files)
        if args.input:
            require(digest(args.input) == before, "Input changed during review")
        root.mkdir()
        save(root / "input.json", d)
    if not args.verify:
        if files:
            channel_report.deliver(root, files)
        seal(root, result)
    if result["channels"]:
        print("Channel report: channels/review.md | shared groups:", result["channels"]["shared_count"])
    if result["kind"] == "observation_model":
        print("GENERATED" if result["generated_here"] else "SUPPLIED", "OBSERVATION MODEL")
        for row in result["stages"]:
            print(row["id"], row["name"], row["status"])
    else:
        print("NATIVE SUPPLEMENT", "GENERATED" if result["generated_example"] else "LOCAL")
    print("Human review required. Keep run folders private.")
    require(result["complete_as_planned"], "Missing planned evidence. Inspect result.json")
