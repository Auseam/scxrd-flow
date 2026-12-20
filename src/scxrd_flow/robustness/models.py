"""Refit an explicit observation model. Native solver evidence is kept separate."""

import math
import numpy as np
from scipy.optimize import least_squares
from ..records import require, Stop
from .observed import stamp


def fit(targets, reduced, *, start=.5, fixed=None, weight=0., saturation=0., limit=None):
    ids = reduced["ids"]
    if limit is not None:
        ids = ids[targets[ids, 5] <= limit]
        require(len(ids) < len(reduced["ids"]), "Cut did not change support")
    require(len(ids) >= 12, "Insufficient targets for refit")
    q, first, second = targets[ids, 5:8].T
    obs = reduced["mean"][ids]
    sigma = reduced["sigma"][ids]
    width = np.hypot(sigma, weight*np.abs(obs))

    def predict(x):
        position = x[2] if fixed is None else fixed
        mean = np.exp(x[0]-x[1]*q)*(first + position*(second-first))
        return mean / np.sqrt(1 + saturation*np.abs(mean))

    def objective(x):
        return (obs - predict(x))/width

    def jacobian(x):
        position = x[2] if fixed is None else fixed
        envelope = np.exp(x[0]-x[1]*q)
        mean = envelope*(first+position*(second-first))
        factor = saturation*np.abs(mean)
        deriv = -(1+.5*factor)/((1+factor)**1.5*width)
        columns = [mean, -q*mean]
        if fixed is None:
            columns.append(envelope*(second-first))
        return np.column_stack(columns)*deriv[:, None]

    vector = [0., 0.] + ([start] if fixed is None else [])
    bounds = [5., 4.] + ([np.inf] if fixed is None else [])
    opt = least_squares(objective, vector, jac=jacobian, bounds=(-np.array(bounds), bounds),
                        max_nfev=300, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    require(opt.success and np.all(np.isfinite(opt.x)) and not np.any(opt.active_mask),
            "No interior nuisance solution")
    sizes = np.linalg.norm(opt.jac, axis=0)
    require(np.all(sizes > 0) and np.linalg.cond(opt.jac/sizes) < 1e8,
            "Rank deficient or poorly identified model")
    rss = float(np.dot(opt.fun, opt.fun))
    inverse = np.linalg.pinv(opt.jac)
    covariance = (inverse @ inverse.T) * rss/(len(ids)-len(vector))
    sd = np.sqrt(np.maximum(np.diag(covariance), 0))
    norm = np.outer(sd, sd)
    correlations = np.divide(covariance, norm, out=np.zeros_like(norm), where=norm > 0)
    np.fill_diagonal(correlations, 0)
    raw = float(opt.x[2]) if fixed is None else fixed
    pred = predict(opt.x)
    diff = obs-pred
    metrics = {"count": len(ids), "fixed": fixed, "start": start if fixed is None else None,
               "weight": weight, "saturation": saturation, "limit": limit,
               "effective_limit": float(max(q)), "estimate": raw,
               "standard_error": None if fixed is not None else float(sd[2]),
               "at_or_beyond_edge": raw <= 0 or raw >= 1,
               "scale": math.exp(opt.x[0]), "decay": float(opt.x[1]),
               "nonpositive_decay": bool(opt.x[1] <= 0),
               "parameter_correlation_max": float(np.abs(correlations).max()),
               "reduced_cost": rss/(len(ids)-len(opt.x)), "rss": rss,
               "residual_range": [float(diff.min()), float(diff.max())],
               "calls": opt.nfev, "optimality": float(opt.optimality),
               "converged": bool(opt.success), "support": stamp(ids.tolist())}
    return metrics, ids, pred


def map_summary(targets, reduced, solution):
    """Discrete projection on the supplied grid, without symmetry completion."""
    metrics, ids, pred = solution
    xyz = targets[ids, 2:5]
    phase = targets[ids, 8]
    residual = np.sqrt(np.maximum(0, reduced["mean"][ids])) - np.sqrt(np.maximum(0, pred))
    grid = np.zeros((20, 20, 20), dtype=complex)
    np.add.at(grid, tuple(xyz.astype(int).T % 20), residual*np.exp(1j*phase))
    values = np.fft.fftn(grid).real/len(ids)
    loc = lambda k: [int(v)/20 for v in np.unravel_index(k, values.shape)]
    return {"mask": metrics["support"], "definition": "sampled amplitude residual per index",
            "units": "relative", "peak": float(values.max()), "hole": float(values.min()),
            "peak_xyz": loc(values.argmax()), "hole_xyz": loc(values.argmin()),
            "grid": 20, "limit": metrics["effective_limit"], "absolute_density": False}


def planes(t, r, f, reduced, solution, selected):
    _, ids, predicted = solution
    z = (reduced["mean"][ids] - predicted)/reduced["sigma"][ids]
    frames = {(s, j): row for row in f.tolist() for s, j in [row[:2]]}
    result = []
    for level in selected:
        mask = t[ids, 4] == level
        require(np.count_nonzero(mask) >= 2, "Insufficient plane coverage")
        items = set(ids[mask])
        used = sorted(set((int(s), int(j)) for k, s, j, *_, keep in r
                          if int(k) in items and keep == 1))
        cells = [[int(t[k, 2]), int(t[k, 3]), float(v)] for k, v in zip(ids[mask], z[mask])]
        result.append({"level": level, "count": len(cells), "planes": cells,
                       "selected_frame_ids": used, "frame_digest": stamp([frames[key] for key in used]),
                       "rms": float(np.sqrt(np.mean(z[mask]**2))),
                       "above_3": int(np.sum(np.abs(z[mask]) > 3))})
    return {"slices": result, "scope": "sampled index space, not a detector image"}


def free_and_edges(t, reduced, starts):
    results = [fit(t, reduced, start=x)[0] for x in starts]
    edges = [fit(t, reduced, fixed=z)[0] for z in (0., 1.)]
    values = [row["estimate"] for row in results]
    return {"starts": results, "edges": edges, "spread": max(values)-min(values),
            "raw_estimates_preserved": True, "alternate_constraints_applied": False}


def profile(t, reduced, grid):
    rows, failed = [], []
    for value in sorted(grid):
        try:
            row = fit(t, reduced, fixed=value)[0]
            require(row["fixed"] == row["estimate"] == value, "Control mismatch")
            rows.append(row)
        except (Stop, FloatingPointError, np.linalg.LinAlgError, ValueError):
            failed.append(value)
    result = {"requested": sorted(grid), "refits": rows, "failed": failed}
    if rows:
        low = min(row["rss"] for row in rows)
        for row in rows:
            row["relative_cost"] = row["rss"] - low
        result["best_grid_value"] = min(rows, key=lambda row: row["rss"])["fixed"]
        result["minimum_on_edge"] = result["best_grid_value"] in (min(grid), max(grid))
    return result


def response_trials(t, reduced):
    out = []
    unchanged = stamp([reduced["mean"].tolist(), reduced["sigma"].tolist()])
    for column in (6, 7):
        for gain in (.98, 1.02):
            adjusted = t.copy()
            adjusted[:, column] *= gain
            out.append({"column": column, "factor": gain,
                        "refit": fit(adjusted, reduced)[0]})
    require(unchanged == stamp([reduced["mean"].tolist(), reduced["sigma"].tolist()]),
            "Observed data changed")
    return {"trials": out, "observations": unchanged, "measured_error_interval": False}
