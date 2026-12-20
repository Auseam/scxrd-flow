"""Immutable run records and checks on the selected inputs."""

import hashlib
import json
import math
from pathlib import Path
import shutil


class Stop(Exception):
    """Short public reason, never a captured external diagnostic."""


def require(ok, reason):
    if not ok:
        raise Stop(reason)


def read(path):
    def unique(pairs):
        result = dict(pairs)
        require(len(result) == len(pairs), "Duplicate JSON key")
        return result
    return json.loads(Path(path).read_text(encoding="utf-8-sig"), object_pairs_hook=unique)


def save(path, obj):
    with Path(path).open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(obj, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def keys(obj, allowed, required=()):
    require(isinstance(obj, dict) and set(required) <= obj.keys() <= set(allowed),
            "Missing or unsupported setting")


def number(value, positive=False):
    require(type(value) in (float, int) and math.isfinite(value)
            and (not positive or value > 0), "Invalid numeric control")
    return value


def file(path):
    path = Path(path)
    require(path.is_file() and not path.is_symlink() and path.stat().st_size > 0,
            "Expected a nonempty regular file")
    return path


def digest(path):
    with file(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def copy(src, dst):
    src = file(src)
    before = digest(src)
    with src.open("rb") as inp, dst.open("xb") as out:
        shutil.copyfileobj(inp, out)
    require(before == digest(dst) == digest(src), "Source changed while copying")


def outside(target, source):
    require(not target.resolve().is_relative_to(source.resolve()),
            "Choose a separate run directory")


def inventory(root):
    result = {}
    for path in sorted(root.rglob("*")):
        require(not path.is_symlink() and path.resolve().is_relative_to(root.resolve()),
                "External links are not allowed in runs")
        if path.is_file():
            with path.open("rb") as stream:
                result[path.relative_to(root).as_posix()] = hashlib.file_digest(
                    stream, "sha256").hexdigest()
    return result


def verify(run):
    """Replay the append-only sequence, checking every recorded artifact."""
    steps = {}
    previous = None
    for i, record in enumerate(sorted(run.glob("step-*.json"))):
        require(record.name == f"step-{i:02}.json", "Broken sequence")
        data = read(file(record))
        stage = data["stage"]
        name = data["directory"]
        require(stage in ("source", "integrate", "scale", "solve", "refine", "stress", "analyse")
                and stage not in steps and data["previous"] == previous
                and isinstance(name, str) and name.startswith(stage + "-")
                and name[len(stage)+1:].isascii() and name[len(stage)+1:].isdigit(),
                "Invalid run record")
        work = run / name
        require(work.is_dir() and not work.is_symlink()
                and work.resolve().is_relative_to(run.resolve())
                and data["files"] and inventory(work) == data["files"],
                "Run contents changed")
        previous = digest(record)
        steps[stage] = work
    return steps


def commit(run, steps, stage, work):
    require(verify(run) == steps, "Earlier stage changed")
    idx = len(steps)
    record = run / f"step-{idx:02}.json"
    data = {"stage": stage, "files": inventory(work), "directory": work.name,
            "previous": digest(run / f"step-{idx-1:02}.json") if idx else None}
    save(record, data)


def attempt(run, stage):
    for i in range(1, 10000):
        directory = run / f"{stage}-{i:04}"
        try:
            directory.mkdir()
        except FileExistsError:
            continue
        return directory
    raise Stop("Too many attempts")
