"""A review after model fitting. No stage makes a scientific decision."""

import numpy as np
from ..records import Stop, require, save, read, digest, file, inventory
from . import observed as obs, models as model, estimates as est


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


def evaluate(d, generated=False):
    with np.errstate(over="raise", divide="raise", invalid="raise", under="ignore"):
        return _evaluate(d, generated)


def _evaluate(d, generated):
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

    def compare(**control):
        solution = model.fit(t, reduced, **control)
        result = solution[0]
        return {"changed": next(iter(control)), "fit": result,
                "delta": result["estimate"]-m["estimate"],
                "same_mask": m["support"] == result["support"],
                "projection": model.map_summary(t, reduced, solution)}

    variants = [compare(weight=p["weight"]), compare(saturation=p["saturation"])]
    record("one_factor_refits", {"cases": variants})
    cuts = [compare(limit=v) for v in p["cuts"]]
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
        shared = est.common([group, est.pairs(t, alternate, ref)])
        a, b = [row["common"]["estimate"] for row in shared["fits"]]
        delta = other[0]["estimate"]-m["estimate"]
        if abs(delta) > m["standard_error"] or abs(b-a) > stability["gaussian"]["standard_error"]:
            flags.append("calibration_shift")
        return {"control": "gain_power", "input_digest": ordered,
                "original": reduced["audit"], "alternate": alternate["audit"],
                "refit": other[0], "delta": delta, "matched": shared, "matched_delta": b-a,
                "residual_projection": model.map_summary(t, alternate, other)}

    conditional("calibration_replay", "calibration", calibrate)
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
    return {"schema": 1, "kind": "observation_model", "synthetic_declared": d["synthetic"],
            "generated_here": generated, "input_digest": original, "native": False,
            "stages": entries, "complete_as_planned": not missing, "decision": "human_review"}


def seal(folder, result):
    save(folder / "result.json", result)
    save(folder / "receipt.json", {"files": inventory(folder), "schema": 1})


def verify(folder):
    receipt = read(file(folder / "receipt.json"))
    contents = inventory(folder)
    contents.pop("receipt.json")
    require(receipt == {"files": contents, "schema": 1}, "Review files changed")
    result = read(file(folder / "result.json"))
    require(result["kind"] in ("observation_model", "native_supplement") and
            result["decision"] == "human_review" and
            result["native"] is (result["kind"] == "native_supplement"),
            "Unexpected review type")
    if result["kind"] == "observation_model":
        source = read(file(folder / "input.json"))
        require(obs.stamp(source) == result["input_digest"], "Input differs from review")
        require([r["id"] for r in result["stages"]] == list(range(1, 15)),
                "Incomplete stage list")
        require(all(row["status"] in ("executed", "incomplete", "not_triggered") and
                    (row["status"] != "not_triggered" or row["id"] in (11, 12, 13))
                    for row in result["stages"]), "Unexpected stage status")
        incomplete = [row["id"] for row in result["stages"] if row["status"] == "incomplete"]
        require(incomplete == result["stages"][-1]["results"]["missing"], "Missing stage mismatch")
    else:
        require(result["comparisons"] and result["source_receipt"], "Missing workflow evidence")
        replay = result["replay"]
        if replay is not None:
            failures = [[row["kind"], row["index"]] for row in replay["trials"]
                        if row["status"] != "executed"]
            require(failures == replay["failed"], "Unreported failed refit")
        incomplete = ((replay and replay["failed"]) or
                      (result["scaling"] and result["scaling"]["status"] != "executed"))
    require(result["complete_as_planned"] is (not incomplete), "Review state mismatch")
    return result


def execute(args):
    root = args.directory.absolute()
    if args.verify:
        require(not args.tools and not args.axis and args.scaling is None and args.seed is None, "Verification is read only")
        result = verify(root)
    elif args.run:
        from .native import supplement
        require(args.seed is None and bool(args.tools) == (args.axis is not None or args.scaling is not None),
                "Use a tool file and a trial plan together for new native refits")
        result = supplement(root, args.run.absolute(), read(args.tools) if args.tools else None,
                            read(args.axis) if args.axis else None, args.scaling)
        seal(root, result)
    else:
        require(not args.tools and not args.axis and args.scaling is None and (args.demo or args.seed is None),
                "Unexpected setting for an observation review")
        if args.demo:
            d = obs.example(613 if args.seed is None else args.seed)
        else:
            before = digest(args.input)
            d = read(args.input)
        result = evaluate(d, args.demo)
        if args.input:
            require(digest(args.input) == before, "Input changed during review")
        root.mkdir()
        save(root / "input.json", d)
        seal(root, result)
    if result["kind"] == "observation_model":
        print("GENERATED" if result["generated_here"] else "SUPPLIED", "OBSERVATION MODEL")
        for row in result["stages"]:
            print(row["id"], row["name"], row["status"])
    else:
        print("NATIVE SUPPLEMENT", "GENERATED" if result["generated_example"] else "LOCAL")
    print("Human review required. Keep run folders private.")
    require(result["complete_as_planned"], "Missing planned evidence. Inspect result.json")
