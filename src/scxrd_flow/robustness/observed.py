"""A neutral observation table and a repeatable synthetic acquisition."""

import hashlib
import itertools
import json
import math
import numpy as np

from ..records import require, keys, number


def stamp(value):
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def example(seed=613):
    """Create repeated readings of artificial targets on a rectangular grid."""
    rng = np.random.default_rng(seed)
    targets, readings, frames = [], [], []
    scans = range(4)
    for s in scans:
        for j in range(12):
            gain = 0.74 + 0.06*s + 0.03*math.sin(j)
            frames.append([s, j, 10*j + 2*s, 1.0, gain, 0.4+0.03*s, 4096])
    cells = list(itertools.product(range(1, 7), range(-3, 4), range(-4, 5)))
    rng.shuffle(cells)
    for i in range(144):
        base = rng.uniform(52, 155)
        driver = rng.normal(0, 12)
        q = rng.uniform(.06, 1.30)
        for c in range(2):
            k = 2*i + c
            u, v, w = cells[k]
            a = base + rng.normal(0, 3)
            b = a + (driver if c else -0.6*driver) + rng.normal()
            phase = rng.uniform(-math.pi, math.pi)
            targets.append([i, c, u, v, w, q, a, b, phase])
            mean = 1.05 * math.exp(-0.18*q) * (a + 0.34*(b-a))
            for s in scans:
                if (k+s) % 4 == 0:
                    continue
                j = (i + 3*s + c) % 12
                gain = frames[12*s+j][4]
                sigma = 1.5 + rng.random()
                raw = mean * gain + rng.normal(0, sigma)
                if i == 17 and c == 1:
                    raw += 13
                accepted = int((k*3+s) % 89 != 1)
                readings.append([k, s, j, raw, sigma, accepted])
    return {"schema": 1, "synthetic": True, "seed": seed, "frames": frames,
            "targets": targets, "readings": readings,
            "reference": {"scale": 1.05, "decay": 0.18},
            "plan": {"gain_power": 1.0, "weight": 0.012, "saturation": 0.0005,
                     "cuts": [1.02, .82], "starts": [.1, .5, .9],
                     "grid": [0, .15, .25, .3, .34, .38, .45, .65, .85, 1],
                     "slices": [0, 2], "other_gain": .8,
                     "conditions": {"profile": True, "planes": True, "calibration": True}}}


def matrix(rows, width, lower=1):
    require(isinstance(rows, list) and lower <= len(rows) <= 500000
            and all(isinstance(r, list) and len(r) == width for r in rows),
            "Invalid numeric table dimensions")
    for r in rows:
        for value in r:
            number(value)
    return np.asarray(rows, dtype=float)


def integers(table, cols):
    values = table[:, cols]
    require(np.all(values == np.rint(values)) and np.max(np.abs(values)) < 10**8,
            "Expected bounded integer identifiers")


def validate(d):
    names = {"schema", "seed", "synthetic", "targets", "readings", "frames",
             "reference", "plan"}
    keys(d, names, names)
    require(type(d["schema"]) is int and d["schema"] == 1 and type(d["seed"]) is int and 0 <= d["seed"] < 2**32
            and type(d["synthetic"]) is bool, "Invalid data declaration")
    t, r, f = matrix(d["targets"], 9, 12), matrix(d["readings"], 6), matrix(d["frames"], 7)
    integers(t, [0, 1, 2, 3, 4])
    integers(r, [0, 1, 2, 5])
    integers(f, [0, 1])
    require(len(set(map(tuple, t[:, :2]))) == len(t) and np.all(np.isin(t[:, 1], [0, 1]))
            and np.all(t[:, 5:8] > 0), "Invalid or repeated target")
    require(len(set(map(tuple, r[:, :3]))) == len(r), "Repeated target in one scan and frame")
    require(np.all(r[:, 0] >= 0) and np.all(r[:, 0] < len(t))
            and np.all(r[:, 4] > 0) and np.all(np.isin(r[:, 5], [0, 1])),
            "Invalid reading")
    require(len(set(map(tuple, f[:, :2]))) == len(f) and np.all(f[:, 3:5] > 0)
            and np.all(f[:, 5] >= 0) and np.all(f[:, 6] > 0)
            and set(map(tuple, r[:, 1:3])) <= set(map(tuple, f[:, :2])),
            "Missing or invalid frame metadata")
    require(2 <= len(set(f[:, 0])) <= 64, "Need two to 64 scans")
    ref = d["reference"]
    keys(ref, {"scale", "decay"}, {"scale", "decay"})
    number(ref["scale"], True)
    number(ref["decay"])
    p = d["plan"]
    expected = set(example_plan_fields())
    keys(p, expected, expected)
    cond = p["conditions"]
    fields = {"profile", "planes", "calibration"}
    keys(cond, fields, fields)
    require(all(type(v) is bool for v in cond.values()), "Expected explicit branch decisions")
    for k in ("gain_power", "weight", "saturation", "other_gain"):
        number(p[k], True)
    require(p["gain_power"] != p["other_gain"], "Identical calibration settings")
    for k, minimum in (("starts", 2), ("cuts", 1), ("grid", 3), ("slices", 1)):
        values = p[k]
        require(isinstance(values, list) and minimum <= len(values) <= 64,
                "Expected finite trial settings")
        for x in values:
            number(x)
        require(len(set(values)) == len(values), "Repeated trial value")
    require(all(0 <= v <= 1 for v in p["starts"]+p["grid"])
            and all(v > 0 for v in p["cuts"])
            and all(type(v) is int for v in p["slices"]), "Invalid trial coordinates")
    return t, r, f


def example_plan_fields():
    return ("gain_power", "weight", "saturation", "other_gain", "cuts",
            "starts", "grid", "slices", "conditions")


def acquisition(t, r, f):
    groups, scans, edges = {}, [], []
    for s in sorted(set(f[:, 0].astype(int))):
        subset = f[f[:, 0] == s]
        rows = r[r[:, 1] == s]
        ids = set(rows[rows[:, 5] == 1, 0].astype(int))
        groups[s] = ids
        ordered = subset[subset[:, 1].argsort()]
        gaps = int(np.sum(np.diff(ordered[:, 1]) != 1))
        shifts = np.diff(ordered[:, 2])
        scans.append({"scan": int(s), "frames": len(subset), "accepted_targets": len(ids),
                      "frame_gaps": gaps, "nonincreasing_angles": int((shifts <= 0).sum()),
                      "exposure_range": [float(min(subset[:, 3])), float(max(subset[:, 3]))],
                      "geometry_max": float(max(subset[:, 5]))})
    for a, b in itertools.combinations(groups, 2):
        edges.append([int(a), int(b), len(groups[a] & groups[b])])
    connected = {int(scans[0]["scan"])}
    for _ in groups:
        for a, b, n in edges:
            if n and (a in connected or b in connected):
                connected.update((a, b))
    table = {(s, i): cap for s, i, *_, cap in f}
    return {"scans": scans, "overlap": edges, "connected": len(connected) == len(groups),
            "range": [float(min(r[:, 3])), float(max(r[:, 3]))],
            "above_reference_limit": sum(int(x >= table[s, j]) for _, s, j, x, _, _ in r),
            "pixel_saturation_verified": False}


def reduce_table(t, r, f, power):
    """Correct by a single calibrated response. Immutable source columns."""
    lookup = {(s, j): gain for s, j, _, _, gain, _, _ in f}
    rows = r[r[:, 5] == 1]
    require(len(rows) >= 12, "No usable observations")
    idx = rows[:, 0].astype(int)
    gain = np.array([lookup[a, b] for a, b in rows[:, 1:3]]) ** power
    require(np.all(np.isfinite(gain)) and np.all(gain > 0), "Invalid gain power")
    val, error = rows[:, 3]/gain, rows[:, 4]/gain
    require(np.all(np.isfinite(val)) and np.all(np.isfinite(error)) and np.all(error > 0),
            "Invalid calibrated reading")
    weights = 1/error**2
    totals = np.bincount(idx, weights, minlength=len(t))
    usable = np.flatnonzero(totals > 0)
    merged = np.zeros(len(t))
    merged[usable] = np.bincount(idx, weights*val, minlength=len(t))[usable]/totals[usable]
    sigma = np.zeros(len(t))
    sigma[usable] = 1/np.sqrt(totals[usable])
    diff = np.abs(val - merged[idx])
    denom = np.abs(val)
    groups, contributions = {}, {}
    for i, s, w, g in zip(idx, rows[:, 1], weights, gain):
        groups.setdefault(int(i), set()).add(int(s))
        by_scan = contributions.setdefault(int(i), {})
        by_scan[int(s)] = by_scan.get(int(s), 0.) + float(w / totals[i] / g)

    def ratio(mask):
        q = denom[mask].sum()
        return float(diff[mask].sum()/q) if q else None

    details = {"requested_power": power, "applied_power": power, "available": len(usable),
               "expected": len(t), "coverage": len(usable)/len(t),
               "repetition": len(rows)/len(usable), "rejected": len(r)-len(rows),
               "accepted": len(rows), "gain_bounds": [float(gain.min()), float(gain.max())],
               "agreement": ratio(slice(None)), "by_scan": [
                   {"scan": int(s), "agreement": ratio(rows[:, 1] == s)}
                   for s in sorted(set(r[:, 1]))],
               "separate_channels": True, "model": "power correction of calibrated readings"}
    return {"ids": usable, "mean": merged, "sigma": sigma, "sources": groups,
            "scan_contributions": contributions, "audit": details}
