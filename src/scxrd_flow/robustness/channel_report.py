"""Deterministic local tables and vector plots. No plotting backend or network."""

import csv
import io
import json
import math

from ..records import require
from . import channels
from .observed import stamp


def table(rows):
    if not rows:
        return b"group\n"
    buf = io.StringIO(newline="")
    fields = sorted(rows[0])
    writer = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode("utf-8")


def plot(rows, title, window):
    panels = [
        ("Mean", "mean", lambda r: True),
        ("Mean · log10", "mean", lambda r: r["log_visible"]),
        ("Difference", "diff", lambda r: True),
        ("Difference and twice the mean", "overlay", lambda r: True),
        ("Difference / mean", "ratio", lambda r: not r["ratio_exclusion"]),
        ("Model residuals", "errors", lambda r: True),
    ]
    visible_means = sum(r["in_window"] for r in rows)
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 820" role="img">',
           f'<title>Ordered channels · {title}</title>',
           '<rect width="1120" height="820" fill="#f5f7fa"/>',
           '<g font-family="sans-serif" fill="#192d46" font-size="13">',
           f'<text x="32" y="36" font-size="22" font-weight="bold">{title}</text>',
           '<text x="32" y="60">Model on x · Observation on y · Dashed line indicates equality</text>',
           '<text x="1088" y="36" text-anchor="end">Orange marks influence flags</text>',
           f'<text x="1088" y="60" text-anchor="end">Green · twice the mean in range '
           f'({visible_means}/{len(rows)})</text>']
    for index, (label, key, visible) in enumerate(panels):
        pts = []
        for row in rows:
            if not visible(row):
                continue
            field = "diff" if key in ("overlay", "errors") else key
            x, y = row[field+"_model"], row[field+"_obs"]
            flag = row.get(field+"_flagged", False)
            if index == 1:
                x, y = math.log10(x), math.log10(y)
            if key == "errors":
                x, y = y-x, 2*(row["mean_obs"]-row["mean_model"])
                flag = flag or row.get("mean_flagged", False)
            pts.append((x, y, "#c64013" if flag else "#2263ad"))
            if key == "overlay" and row["in_window"]:
                pts.append((2*row["mean_model"], 2*row["mean_obs"], "#00865c"))
        dx, dy = 24+364*(index % 3), 80+366*(index // 3)
        svg += [f'<g transform="translate({dx} {dy})">',
                '<rect width="344" height="350" rx="8" fill="white"/>',
                f'<text x="18" y="27" font-size="16" font-weight="bold">{label}</text>']
        if not pts:
            svg.append('<text x="172" y="173" text-anchor="middle">No eligible rows</text></g>')
            continue
        lo = min(min(a, b) for a, b, _ in pts)
        hi = max(max(a, b) for a, b, _ in pts)
        if key in ("overlay", "errors"):
            hi = window if key == "overlay" else max(abs(lo), abs(hi))
            lo = -hi
        margin = (hi-lo)*.06 if hi > lo else max(1., abs(hi)*.06)
        lo, hi = lo-margin, hi+margin

        def unit(v):
            return 246*(v-lo)/(hi-lo)

        for j in range(3):
            pos = j*123
            tick = f"{lo+(hi-lo)*j/2:.3g}"
            svg.extend([f'<path d="M{68+pos} 52v246 M68 {298-pos}h246" stroke="#dde4ed"/>',
                        f'<text x="{68+pos}" y="317" text-anchor="middle">{tick}</text>',
                        f'<text x="62" y="{302-pos}" text-anchor="end">{tick}</text>'])
        if key == "errors":
            svg.append('<text x="172" y="339" text-anchor="middle">x = Δ difference · y = Δ twice mean</text>')
        else:
            svg.append('<path d="M68 298L314 52" stroke="#65778a" stroke-dasharray="5 4"/>')
        # Bound preview size. CSV and regressions always use every eligible row.
        drawn = 0
        for shade in ("#2263ad", "#00865c", "#c64013"):
            layer = [p for p in pts if p[2] == shade]
            stride = max(1, math.ceil(len(layer)/2000))
            for x, y, color in layer[::stride]:
                svg.append(f'<circle cx="{68+unit(x):.2f}" cy="{298-unit(y):.2f}" '
                           f'r="2.4" fill="{color}" fill-opacity=".73"/>')
                drawn += 1
        if drawn < len(pts):
            svg.append(f'<text x="18" y="45" font-size="11">Preview · {drawn} of {len(pts)} points</text>')
        svg.append('</g>')
    return ("\n".join(svg+['</g></svg>', ''])).encode("utf-8")


def build(series, provenance, files):
    """Branch names are fixed by the code. File paths never contain user labels."""
    shared = sorted(set.intersection(*(set(points) for points in series.values())))
    summary = dict(schema=1, sources=provenance, common=shared, views={},
                   difference="channel 1 minus channel 0", decision="human_review")
    lines = ["# Channel review · 成组观测复核", "",
             "Compare full sets and common IDs separately. Keep all files private.",
             "请分别检查全部组与共同组。所有结果仅供人工复核，请勿公开运行目录。", "",
             "| View | Count | Mean slope | Difference slope | Eligible ratios | Status |",
             "| --- | ---: | ---: | ---: | ---: | --- |"]
    missing = []
    for name, points in series.items():
        for kind, ids in (("full", sorted(points)), ("shared", shared)):
            label = name+"-"+kind
            stats, rows = channels.review([points[i] for i in ids])
            summary["views"][label] = stats
            if stats["status"] != "human_review":
                missing.append(label)
            if files is not None:
                files[label+".csv"] = table(rows)
                files[label+".svg"] = plot(rows, label, stats["window"])
                slopes = [format(f["slope"], ".5g") if "slope" in f else "—"
                          for f in stats["fits"].values()]
                lines.append(f"| [{label}]({label}.svg) · [CSV]({label}.csv) | {len(rows)} | "
                             f"{slopes[0]} | {slopes[1]} | {stats['ratio_count']} | {stats['status']} |")
    if files is not None:
        files["summary.json"] = (json.dumps(summary, indent=2, sort_keys=True,
                                             allow_nan=False)+"\n").encode()
        files["review.md"] = ("\n".join(lines)+"\n").encode()
    return dict(summary_digest=stamp(summary), shared_count=len(shared), shared_digest=stamp(shared),
                views=list(summary["views"]), indeterminate=missing,
                baseline=summary["views"]["baseline-full"])


def deliver(root, files, *, verify=False):
    folder = root/"channels"
    if verify:
        require(folder.is_dir() and not folder.is_symlink() and
                set(files) == {p.name for p in folder.iterdir()}, "Channel evidence list changed")
        for name, expected in files.items():
            path = folder/name
            require(path.is_file() and not path.is_symlink() and path.read_bytes() == expected,
                    "Channel evidence does not reproduce")
    else:
        folder.mkdir()
        for name, body in files.items():
            with (folder/name).open("xb") as out:
                out.write(body)
