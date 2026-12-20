"""Paired response analysis. Every estimate is conditional on its input design."""

import math
import numpy as np
from scipy.optimize import brentq
from scipy.stats import t as student
from ..records import require, Stop
from .observed import stamp


def pairs(t, reduced, reference, limit=None):
    by_id = {}
    contributions = reduced["scan_contributions"]
    shares = []
    for k in reduced["ids"]:
        row = t[k]
        if limit is None or row[5] <= limit:
            by_id.setdefault(int(row[0]), {})[int(row[1])] = int(k)
    ids, data, sources, indices, reference_rows = [], [], [], [], []
    for key, members in sorted(by_id.items()):
        if set(members) != {0, 1}:
            continue
        a, b = members[0], members[1]
        design = t[[a, b], 6:8] * reference["scale"] * np.exp(
            -reference["decay"]*t[[a, b], 5:6])
        reference_rows.append(design)
        x0, x1 = design[1] - design[0]
        values = reduced["mean"][[a, b]]
        ed = math.hypot(*reduced["sigma"][[a, b]])
        ids.append(key)
        indices.extend((a, b))
        data.append([x1-x0, values[1]-values[0]-x0, ed, x0, x1, *values])
        shares.append([contributions[a], contributions[b]])
        sources.append([sorted(reduced["sources"][k]) for k in (a, b)])
    require(len(ids) >= 6, "Insufficient paired data")
    return {"shares": shares, "keys": ids, "data": np.asarray(data), "design": np.asarray(reference_rows), "scans": sources,
            "basis": stamp([reference, t[:, :8].tolist()]), "members": indices}


def line(x, y, w):
    total = w.sum()
    cx, cy = float(w@x / total), float(w@y / total)
    spread = float(w@(x-cx)**2)
    require(spread > 1e-12 and math.isfinite(spread), "Unidentifiable response slope")
    slope = float((w*(x-cx))@(y-cy) / spread)
    return slope, cy-slope*cx, spread


def gaussian(data):
    x, y, sig = data[:, :3].T
    require(len(x) >= 4 and np.all(sig > 0), "Invalid uncertainty array")
    w = 1/sig**2
    value, offset, spread = line(x, y, w)
    z = (y - offset - x*value)/sig
    error = math.sqrt(float(z@z)/((len(x)-2)*spread))
    radius = float(student.ppf(.975, len(x)-2))*error
    return {"estimate": value, "offset": offset, "standard_error": error,
            "interval_95": [value-radius, value+radius], "count": len(x),
            "outside_range": not 0 <= value <= 1, "residual_rms": float(np.sqrt(z@z/len(z)))}


def heavy(data, fixed=None):
    """Student location fit with a nuisance intercept and unknown error scale."""
    x, y, sig = data[:, :3].T
    w = 1/sig**2
    slope, offset, _ = line(x, y, w)
    if fixed is not None:
        slope = fixed
        offset = float(w@(y-x*slope)/w.sum())
    scale = max(.05, float(np.median(abs((y-slope*x-offset)/sig))/.67449))
    df = 5
    for _ in range(300):
        z = (y-slope*x-offset)/(sig*scale)
        u = (df+1)/(df+z*z)
        previous = (slope, offset, scale)
        if fixed is None:
            slope, offset, _ = line(x, y, w*u)
        else:
            offset = float((w*u)@(y-x*slope)/(w@u))
        r = (y-slope*x-offset)/sig
        scale = max(1e-8, math.sqrt(float(u@(r*r))/len(x)))
        if max(abs(a-b) for a, b in zip(previous, (slope, offset, scale))) < 1e-8:
            break
    else:
        raise Stop("Robust iteration did not converge")
    cost = len(x)*math.log(scale) + .5*(df+1)*float(np.log1p((r/scale)**2/df).sum())
    return {"estimate": slope, "offset": offset, "scale": scale, "cost": cost,
            "df": df, "outside_range": not 0 <= slope <= 1}


def robust_profile(data):
    fit = heavy(data)
    midpoint = min(1., max(0., fit["estimate"]))
    minimum = heavy(data, midpoint)["cost"]

    def objective(v):
        return 2*(heavy(data, v)["cost"] - minimum) - 3.841458820694124

    limits = []
    for end in (0., 1.):
        limits.append(end if objective(end) <= 0 else float(brentq(objective, *sorted([end, midpoint]))))
    fit["bounded_profile_95"] = limits
    return fit


def quality(group):
    d = group["data"]
    x, y, sigma = d[:, :3].T
    w = 1/sigma**2
    value, offset, spread = line(x, y, w)
    lever = w/w.sum() + w*(x-float(w@x/w.sum()))**2/spread
    z = (y-value*x-offset)/sigma
    return {"count": len(x), "distinct_groups": len(set(group["keys"])),
            "high_leverage": int(np.sum(lever > 4/len(x))), "max_leverage": float(max(lever)),
            "outliers_over_3": int(np.sum(abs(z) > 3)),
            "index_digest": stamp(group["keys"]), "basis": group["basis"],
            "sources": [{"id": i, "scans": s, "leverage": float(h), "residual": float(r)}
                        for i, s, h, r in zip(group["keys"], group["scans"], lever, z)]}


def common(groups):
    require(len(groups) >= 2 and len({g["basis"] for g in groups}) == 1,
            "Common fit requires a single reference convention")
    shared = sorted(set.intersection(*(set(g["keys"]) for g in groups)))
    require(len(shared) >= 6, "Insufficient common support")
    results = []
    for group in groups:
        pos = {key: i for i, key in enumerate(group["keys"])}
        require(len(pos) == len(group["keys"]), "Repeated group identifier")
        rows = group["data"]
        cut = rows[[pos[key] for key in shared]]
        results.append({"full": gaussian(rows), "common": gaussian(cut),
                        "full_t": heavy(rows), "common_t": heavy(cut),
                        "removed": len(rows)-len(cut), "data_digest": stamp(cut.tolist())})
    return {"shared": len(shared), "ids": shared, "basis": groups[0]["basis"],
            "fits": results}


def sensitivity(group, seed):
    data = group["data"]
    full = gaussian(data)
    robust = robust_profile(data)
    x, y, sig = data[:, :3].T
    dropped = []
    failures = []
    weight = 1/sig**2
    total = weight.sum()
    center = float(weight@x/total)
    spread = weight@(x-center)**2
    hat = weight/total + weight*(x-center)**2/spread
    residual = y-full["offset"]-full["estimate"]*x
    for i, h in enumerate(hat):
        if h >= 1-1e-12:
            failures.append(int(group["keys"][i]))
        else:
            dropped.append(float(full["estimate"] -
                                 weight[i]*(x[i]-center)*residual[i]/((1-h)*spread)))
    require(dropped, "No leave-one-out estimates")
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(400):
        try:
            draws.append(gaussian(data[rng.integers(0, len(data), len(data))])["estimate"])
        except Stop:
            continue
    require(len(draws) >= 360, "Too few valid resamples")
    thresholds = []
    for z in (0.5, 1., 2.):
        cut = data[np.abs(x/sig) >= z]
        try:
            thresholds.append({"threshold": z, "fit": gaussian(cut)})
        except Stop:
            thresholds.append({"threshold": z, "unavailable": True, "count": len(cut)})
    return {"bootstrap_seed": seed, "method_version": 2, "gaussian": full, "student": robust,
            "leave_one_out": [min(dropped), max(dropped)], "failed_deletions": failures,
            "bootstrap_95": np.percentile(draws, [2.5, 97.5]).tolist(),
            "bootstrap_success": len(draws), "bootstrap_attempts": 400, "thresholds": thresholds,
            "independent_experiments": False}


def perturbations(group, seed):
    """Vary predictions or a temporary numerical copy, never the input data."""
    data = group["data"]
    x, y, sig, x0, x1, a, b = data.T
    probe = []
    for factor in (.5, .75, .9, 1., 1.1, 1.25, 1.5, 2.):
        changed = data.copy()
        design = group["design"]
        center = design.mean(axis=1, keepdims=True)
        updated = center + factor*(design-center)
        require(np.allclose(updated.sum(axis=1), design.sum(axis=1)), "Response totals changed")
        first, second = (updated[:, 1, :]-updated[:, 0, :]).T
        changed[:, 0] = second-first
        changed[:, 1] = (b-a)-first
        fit = gaussian(changed)
        probe.append({"multiplier": factor, "fit": fit, "sum_preserved": True})
    def crossing(key):
        for row in sorted(probe, key=lambda r: abs(1-r["multiplier"])):
            fit = row["fit"]
            low, high = fit["interval_95"] if key == "interval" else (fit["estimate"],)*2
            if low <= 0 or high >= 1:
                return {"status": "reached", "tested_factor": row["multiplier"],
                        "edge": 0 if low <= 0 else 1}
        return {"status": "not_reached", "tested_range": [.5, 2.]}

    biases = {}
    first_scan = min(i for pair in group["scans"] for side in pair for i in side)
    response = np.asarray([b.get(first_scan, 0.)-a.get(first_scan, 0.)
                           for a, b in group["shares"]])
    for mode, delta in (
        ("shared_scale", .03*(b-a)), ("uniform_offset", np.ones(len(data))*.5),
        ("channel_response", .01*(b+a)), ("scan_offset", 1.5*response)):
        changed = data.copy()
        changed[:, 1] += delta
        biases[mode] = gaussian(changed)
    rng = np.random.default_rng(seed+1)
    runs = []
    for known in (0., .35):
        values, positives = [], 0
        for _ in range(200):
            trial = data.copy()
            trial[:, 1] = known*x + rng.normal(0, sig)
            fit = gaussian(trial)
            values.append(fit["estimate"])
            positives += int(fit["interval_95"][0] > 0)
        runs.append({"known": known, "attempts": 200, "failed": 0,
                     "bias": float(np.mean(values))-known,
                     "fraction_lower_bound_above_zero": positives/len(values)})
    return {"response_sweep": probe, "center_limit": crossing("center"),
            "scan_offset": {"scan": first_scan, "raw_delta": 1.5,
                            "affected_groups": int(np.count_nonzero(np.abs(response) > 1e-12))},
            "interval_limit": crossing("interval"), "bias_cases": biases, "recovery": runs,
            "null_false_positive_rate": runs[0]["fraction_lower_bound_above_zero"],
            "recovery_seed": seed+1, "noise": "independent normal with the supplied errors",
            "physical_calibration_identified": False}
