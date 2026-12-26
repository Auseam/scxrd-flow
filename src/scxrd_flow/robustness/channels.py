"""Review ordered measurements against the corresponding fitted values."""

import math

from ..records import require
from .observed import stamp


def observation_rows(t, reduced, solution):
    """Each branch brings its own prediction, uncertainty and retained rows."""
    _, indices, prediction = solution
    groups = {}
    for i, fit in zip(indices, prediction, strict=True):
        key, channel = map(int, t[i, :2])
        group = groups.setdefault(key, {})
        require(channel not in group, "Repeated channel")
        group[channel] = (float(fit), float(reduced["mean"][i]), float(reduced["sigma"][i]),
                          int(i), sorted(reduced["sources"][i]))
    return {key: pair(key, group[0], group[1]) for key, group in groups.items() if len(group) == 2}


def pair(key, left, right):
    """Difference is always channel 1 minus channel 0."""
    x0, y0, s0, row0, scans0 = left
    x1, y1, s1, row1, scans1 = right
    require(all(math.isfinite(v) for v in (x0, x1, y0, y1, s0, s1)) and min(s0, s1) > 0,
            "Invalid channel value or precision")
    width = math.hypot(s0, s1)
    return dict(group=key, row0=row0, row1=row1, scans0=scans0, scans1=scans1,
                model0=x0, model1=x1, value0=y0, value1=y1, sigma0=s0, sigma1=s1,
                mean_model=(x1+x0)/2, mean_obs=(y1+y0)/2, mean_sigma=width/2,
                diff_model=x1-x0, diff_obs=y1-y0, diff_sigma=width,
                covariance=(s1*s1-s0*s0)/2)


def line(rows, name, details=False):
    """Weighted fit with free intercept and analytic one-row deletion shifts."""
    n = len(rows)
    missing = dict(count=n, status="indeterminate")
    if n < 4:
        return missing
    x, y, sigma = ([r[name+"_"+k] for r in rows] for k in ("model", "obs", "sigma"))
    if max(x)-min(x) <= 1e-12 * max(1., max(map(abs, x))):
        return missing
    weights = [1/s**2 for s in sigma]
    total = math.fsum(weights)
    cx, cy = (math.fsum(w*v for w, v in zip(weights, column))/total for column in (x, y))
    xx = math.fsum(w*(a-cx)**2 for a, w in zip(x, weights))
    slope = math.fsum(w*(a-cx)*(b-cy) for a, b, w in zip(x, y, weights))/xx
    bias = cy - slope*cx
    errors = [b - bias - slope*a for a, b in zip(x, y)]
    scale = math.sqrt(math.fsum(w*e**2 for e, w in zip(errors, weights))/(n-2))
    result = dict(count=n, status="fitted", slope=slope, intercept=bias,
                  slope_error=scale/math.sqrt(xx), intercept_error=scale*math.sqrt(1/total+cx**2/xx),
                  residual_scale=scale)
    if details:
        flags, changes = [], []
        for row, a, s, e, w in zip(rows, x, sigma, errors, weights):
            leverage = w*(1/total + (a-cx)**2/xx)
            shift = None
            if 1-leverage > 1e-10:
                shift = -w*(a-cx)*e/(xx*(1-leverage))
                changes.append((abs(shift), row["group"]))
            flagged = leverage > 4/n or abs(e/s) > 3
            if flagged:
                flags.append(row["group"])
            row.update({name+"_z": e/s, name+"_leverage": leverage,
                        name+"_flagged": flagged, name+"_slope_change": shift})
        result.update(flagged=flags, unavailable_deletions=n-len(changes),
                      largest_change=list(max(changes)) if changes else None)
    return result


def disagreement(rows, name):
    denominator = math.fsum(abs(r[name+"_obs"]) for r in rows)
    if denominator:
        return math.fsum(abs(r[name+"_obs"]-r[name+"_model"]) for r in rows)/denominator
    return None


def review(rows):
    """Compute each statistic on its declared support. Never trim a fit by its residual."""
    data = [dict(row) for row in rows]
    top = max((r["mean_obs"] for r in data), default=0.)
    peak = max((abs(r["diff_obs"]) for r in data), default=0.)
    window = max([peak] + [abs(r["diff_model"]) for r in data])
    for row in data:
        m, p = row["mean_obs"], row["mean_model"]
        reason = ("small_mean" if m <= max(0., top*.01) else
                  "nonpositive_prediction" if p <= 0 else "")
        row.update(weak=m < peak, log_visible=min(m, p) > 0,
                   in_window=2*max(abs(m), abs(p)) <= window,
                   ratio_exclusion=reason, ratio_obs=None, ratio_model=None, ratio_sigma=None)
        if not reason:
            # Derivatives in the original independent channels include the covariance term.
            row.update(ratio_obs=row["diff_obs"]/m, ratio_model=row["diff_model"]/p,
                       ratio_sigma=math.hypot(row["value1"]*row["sigma0"],
                                              row["value0"]*row["sigma1"])/m**2)
    weak = [r for r in data if r["weak"]]
    ratios = [r for r in data if not r["ratio_exclusion"]]
    fits = {k: line(data, k, True) for k in ("mean", "diff")}
    groups = {"weak": weak, "strong": [r for r in data if not r["weak"]],
              "positive": [r for r in data if r["diff_model"] > 0],
              "negative": [r for r in data if r["diff_model"] < 0]}
    ready = peak > 0 and any(r["mean_obs"] for r in data) and all(
        fit["status"] == "fitted" and not fit["unavailable_deletions"] for fit in fits.values())
    result = dict(count=len(data), group_digest=stamp([r["group"] for r in data]),
                  status="human_review" if ready else "indeterminate",
                  fits=fits, weak_count=len(weak), ratio_count=len(ratios),
                  log_count=sum(r["log_visible"] for r in data), window=window,
                  ratio_threshold=max(0., top*.01), weak_threshold=peak,
                  discrepancy=dict(mean=disagreement(data, "mean"), diff=disagreement(data, "diff"),
                                   weak_mean=disagreement(weak, "mean"),
                                   ratio=disagreement(ratios, "ratio")),
                  subsets={k: {field: line(g, field) for field in ("mean", "diff")}
                           for k, g in groups.items()})
    return result, data
