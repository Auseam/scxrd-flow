"""Read continuous vectors and assign scans from the fixed angles of each scan."""

import hashlib
import re

import numpy as np

from .. import workflow
from ..records import digest, file, read, require, number


def values(fields, count):
    require(len(fields) == count, "Unexpected geometry column count")
    result = np.asarray([float(v) for v in fields])
    require(np.isfinite(result).all(), "Nonfinite geometry")
    return result


def geometry(fields):
    cell = values(fields["CELL"][:6], 6)
    require(min(cell[:3]) > 0 and min(cell[3:]) > 0 and max(cell[3:]) < 180,
            "Invalid cell lengths or angles")
    a, b, c = np.cos(np.deg2rad(cell[3:]))
    metric = np.outer(cell[:3], cell[:3])*[[1, c, b], [c, 1, a], [b, a, 1]]
    basis = np.array([values(fields["ORT"+n], 3) for n in "123"])
    require(np.linalg.eigvalsh(metric)[0] > 0 and np.linalg.det(basis) > 0 and
            np.linalg.cond(basis) < 1e6 and
            np.allclose(basis@metric@basis.T, np.eye(3), rtol=0, atol=.0005),
            "Cell and orientation do not agree")
    return basis


def assign(angles, logs):
    labels = np.zeros(len(angles), dtype=int)
    for scan, text in logs.items():
        axes = re.findall(r"(?m)^[ \t]*Scan axis is[ \t]+(\S+)[ \t]*\r?$", text)
        starts = re.findall(r"(?m)^[ \t]*Starting frame angles \(degrees\):([^\r\n]+)", text)
        require(axes in (["PHI"], ["OMEGA"]) and len(starts) == 1,
                "Expected a unique scan axis and start")
        static = [0, 1 if axes == ["PHI"] else 2, 3]
        ref = values(starts[0].split(), 4)
        delta = np.rint(angles[:, static]*1000)-np.rint(ref[static]*1000)
        match = (np.abs((delta+180000) % 360000-180000) < 2).all(axis=1)
        labels[match] = np.where(labels[match] == 0, scan, -1)
    return np.maximum(labels, 0)


def parse(text, logs):
    fields, vector, angles, lines = {}, [], [], []
    required = {"CELL", "BRAVAIS", "ORT1", "ORT2", "ORT3"}
    for line_no, line in enumerate(text.splitlines(), 1):
        parts = line.split()
        if not parts:
            continue
        key = parts[0]
        if key in required:
            require(len(parts) >= 2 and key not in fields, "Ambiguous geometry")
            fields[key] = parts[1:]
        if key.upper().startswith("REF"):
            require(line.startswith("REF1K ") and len(line.rstrip()) == 148,
                    "Unsupported spot record")
            raw = [line[i:i+10] for i in (86, 96, 106)]
            require(all(re.fullmatch(r" *-?\d+\.\d{6}", v) for v in raw), "Invalid spot vector")
            vector.append(values(raw, 3))
            angles.append(values([line[i:i+8] for i in (23, 31, 39, 47)], 4))
            lines.append(line_no)
    require(fields.keys() == required, "Missing geometry")
    basis = geometry(fields)
    lattice = fields["BRAVAIS"][-1]
    matrix = np.asarray(angles).reshape(-1, 4)
    labels = assign(matrix, logs)
    q = np.linalg.solve(basis, np.asarray(vector).reshape(-1, 3).T).T
    require(np.isfinite(q).all() and (abs(q) <= 1e5).all(), "Invalid continuous indices")
    return q, matrix, labels, np.asarray(lines, dtype=int), basis, lattice


def example():
    """Two artificial scans with a known secondary offset."""
    headers = ["CELL 10 10 10 90 90 90", "ORT1 0.1 0 0", "ORT2 0 0.1 0",
               "ORT3 0 0 0.1", "BRAVAIS P"]
    logs = {}
    for scan, angle in enumerate((10, 40), 1):
        logs[scan] = f"Scan axis is PHI\nStarting frame angles (degrees): 0 {angle} 0 0\n"
        for i, xyz in enumerate([(1, 0, 1), (2, 1, 0), (0, 1, 3), (2, 1, 1), (1, 2, 3), (1, 2, 0)]):
            for shift in (0., .16):
                point = np.array(xyz)+[shift, 0, 0]
                row = "REF1K".ljust(23)+"".join(f"{v:8.3f}" for v in (0, angle, i, 0))
                row = row.ljust(86)+"".join(f"{v:10.6f}" for v in point/10)
                headers.append(row.ljust(147)+"0")
    return "\n".join(headers), logs


def receipt(run, i, stage, expected):
    path = run/f"step-{i:02d}.json"
    require(digest(path) == expected, "Different integration or source receipt")
    data = read(path)
    require(digest(path) == expected and data["stage"] == stage and
            re.fullmatch(stage+r"-[0-9]{4}", data["directory"]) and isinstance(data["files"], dict),
            "Invalid stage record")
    folder = run/data["directory"]
    require(folder.is_dir() and not folder.is_symlink() and folder.resolve().parent == run.resolve(),
            "Stage must be inside the run")
    return folder, data


def frozen(run, expected):
    """Check only the bound small files. Do not enumerate or reopen frame pixels."""
    work, step = receipt(run, 1, "integrate", expected)
    source, first = receipt(run, 0, "source", step["previous"])
    require(first["previous"] is None and "seed.p4p" not in first["files"] and
            "seed.p4p" not in step["files"], "Use a fresh indexing run with a spot table")

    def metadata(folder, record, name):
        path = folder/name
        check = record["files"][name]
        require(digest(path) == check, "Different stage metadata")
        data = read(path)
        require(digest(path) == check, "Stage metadata changed")
        return data

    info = metadata(source, first, "mode.json")
    plan = metadata(source, first, "plan.json")
    workflow.plan_check(plan, True)
    request = metadata(work, step, "request.json")
    meta = metadata(work, step, "integration.json")
    require("index_resolution" in plan["integration"] and
            request == {"stage": "integrate", "settings": dict(plan["integration"],
                                                                count=info["count"], seed=False)}
            and metadata(work, step, "response.json") == meta, "Inconsistent integration settings")
    n = meta["scans"]
    frames = {p: v for p, v in first["files"].items() if p.startswith("frames/")}
    require(info["simulated"] is False and info["from_frames"] is True and
            type(info["count"]) is int and all(re.fullmatch(r"frames/[^/\\:]+[.]sfrm", p, re.I)
                                                for p in frames) and
            type(n) is int and 1 <= n <= 999 and len(meta["frame_counts"]) == n and
            all(type(i) is int and i > 0 for i in meta["frame_counts"]) and
            len(frames) == info["count"] == sum(meta["frame_counts"]) and
            frames == {p: v for p, v in step["files"].items() if p.startswith("frames/")},
            "Expected a complete native frame inventory")

    raw = meta["raw"]
    target = plan["integration"]["resolution"]
    require(isinstance(raw, list) and len(raw) == len(set(raw)) == n and
            all(isinstance(p, str) and p.lower().endswith(".raw") and p in step["files"] and
                all(seg not in ("", ".", "..") for seg in p.split("/")) and
                ":" not in p and "\\" not in p for p in raw) and
            "integrated.p4p" in step["files"] and
            all(re.fullmatch("[a-f0-9]{64}", h) for h in step["files"].values()) and
            len(meta["resolution"]) == n and
            all(abs(number(v, True)-target) <= max(1e-7, v*1e-6) for v in meta["resolution"]),
            "Incomplete output inventory or resolution mismatch")

    def checked(name):
        require("/" not in name and "\\" not in name and ":" not in name, "Nonlocal file")
        data = file(work/name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == step["files"][name], "Spot input changed")
        return data.decode("latin-1")

    names, prefixes = {}, set()
    for name in step["files"]:
        match = re.fullmatch(r"([^/\\:]+)_([0-9]+)\._ls", name, re.I)
        if match:
            prefixes.add(match[1])
            k = int(match[2])
            require(k not in names, "Duplicate scan number")
            names[k] = name
    require(len(prefixes) == 1 and set(names) == set(range(1, n+1)),
            "Missing, mixed or unexpected numbered scan logs")
    global_name = next(iter(prefixes))+"_0m._ls"
    require(global_name in step["files"] and
            "End global unit cell refinement" in checked(global_name), "Missing global scan record")
    return checked("initial.p4p"), {k: checked(names[k]) for k in sorted(names)}
