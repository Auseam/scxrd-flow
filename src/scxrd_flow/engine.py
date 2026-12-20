"""Local executables with isolated work directories and explicit outputs."""

import os
from pathlib import Path
import re
import subprocess

from .records import file, keys, number, require, save, read, copy, digest
from .analysis import table, summary, reflections


def tool(tools, name):
    keys(tools, {"apex_home", "apex_python", "apex_src", "shelxt", "shelxl"})
    path = Path(tools.get(name, ""))
    require(path.is_absolute(), "Set an absolute local tool path")
    if name in ("apex_home", "apex_src"):
        require(path.is_dir(), "Tool directory unavailable")
        return path.resolve()
    require(path.suffix.lower() not in (".cmd", ".bat"), "Choose an executable")
    return file(path.resolve())


def run(argv, work, timeout, env=None):
    require(type(timeout) is int and 1 <= timeout <= 86400, "Invalid timeout")
    if env is None:
        env = os.environ.copy()
        for key in ("PYTHONHOME", "PYTHONPATH"):
            env.pop(key, None)
    # Native tools also write local listings. Do not capture vendor banners.
    result = subprocess.run(list(map(str, argv)), cwd=work, env=env,
                            stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, timeout=timeout, shell=False)
    require(result.returncode == 0, "External program failed. Inspect the private attempt")


def apex(tools, stage, settings, work):
    home, python, src = (tool(tools, name) for name in ("apex_home", "apex_python", "apex_src"))
    env = os.environ.copy()
    for key in ("PYTHONHOME", "PYTHONPATH"):
        env.pop(key, None)
    base = python.parent
    entries = [base, base / "DLLs", base / "Library/bin", base / "Scripts",
               home / "SAINT", home / "SXTL", home, env.get("PATH", "")]
    env.update(BNHOME=str(home), BRUKERDIR=str(home), QT_QPA_PLATFORM="offscreen",
               PYTHONUTF8="1", PATH=os.pathsep.join(map(str, entries)))
    save(work / "request.json", {"stage": stage, "settings": settings})
    bridge = Path(__file__).with_name("apex_bridge.py").resolve()
    run([python, "-I", "-B", bridge, src], work, settings.get("seconds", 1200) + 120, env)
    result = read(file(work / "response.json"))
    require(isinstance(result, dict), "Unexpected adapter reply")
    return result


def validate_input(text):
    require("SIMULATION ONLY" not in text.upper() and "\x00" not in text,
            "Use a real instruction file")
    found = False
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        key = parts[0].upper()
        require(not key.startswith("+"), "External instruction includes are unsupported")
        if key == "END":
            break
        if key == "HKLF":
            require(not found and parts[1:] == ["4"], "Expected a single plain HKLF 4")
            found = True
    require(found, "Missing HKLF 4")


def active(text):
    """Numeric form for comparing supported active controls, never suggested cards."""
    values = {"L.S.": (4,), "WGHT": (0.1, 0.0), "SHEL": (), "EXTI": ()}
    seen = set()
    for line in text.splitlines():
        fields = line.split("!")[0].split()
        if not fields:
            continue
        card = fields[0].upper()
        if card in ("END", "HKLF"):
            break
        if card not in values:
            continue
        require(card not in seen, "Duplicate active control")
        seen.add(card)
        nums = tuple(number(float(v)) for v in fields[1:])
        if card == "WGHT":
            nums = nums or (0.1,)
            if len(nums) == 1:
                nums += (0.0,)
        if card == "EXTI" and not nums:
            nums = (0.0,)
        values[card] = nums or values[card]
    return tuple(sorted(values.items()))


def distinct(model, trials):
    text = file(model).read_text(encoding="latin-1")
    seen = {active(text)}
    for edit in trials:
        new = active(prepare(text, edit))
        require(new not in seen, "A trial duplicates the baseline or another trial")
        seen.add(new)


def identity(tools):
    return digest(tool(tools, "shelxl"))


def solve(tools, work, ins, data):
    table(data)
    validate_input(file(ins).read_text(encoding="latin-1"))
    copy(ins, work / "model.ins")
    copy(data, work / "model.hkl")
    program = tool(tools, "shelxt")
    before = digest(program)
    run([program, "model"], work, 3600)
    require(before == digest(program) and digest(work / "model.ins") == digest(ins)
            and digest(work / "model.hkl") == digest(data), "Solver or its inputs changed")
    save(work / "solver.json", {"sha256": before})
    choices = []
    for path in sorted(work.glob("model_*.res")):
        require(re.fullmatch(r"model_[A-Za-z0-9]+", path.stem), "Unexpected solution name")
        file(path)
        result = table(path.with_suffix(".hkl"))
        choices.append({"stem": path.stem, "rows": result["rows"]})
    require(choices, "No paired solution and reflection table")
    save(work / "solutions.json", choices)


def prepare(text, changes):
    """Use only the active input. Never activate suggested cards after END."""
    keys(changes, {"weights", "extinction", "resolution", "cycles"})
    updates = {"LIST": "LIST 4"}
    if "cycles" in changes:
        count = changes["cycles"]
        require(type(count) is int and 1 <= count <= 100, "Invalid cycle count")
        updates["L.S."] = f"L.S. {count}"
    if "weights" in changes:
        values = changes["weights"]
        require(isinstance(values, list) and len(values) == 2, "Expected two weights")
        updates["WGHT"] = "WGHT " + " ".join(str(number(v)) for v in values)
    if "resolution" in changes:
        values = changes["resolution"]
        require(isinstance(values, list) and len(values) == 2 and
                number(values[0], True) > number(values[1], True), "Invalid resolution limits")
        updates["SHEL"] = f"SHEL {values[0]} {values[1]}"
    if "extinction" in changes:
        value = changes["extinction"]
        updates["EXTI"] = None if value is None else f"EXTI {number(value)}"

    lines, used = [], set()
    for line in text.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        card = tokens[0].upper()
        if card == "END":
            break
        require(not card.startswith("+"), "External instruction includes are unsupported")
        if card in updates or card == "HKLF":
            require(card not in used and not line.rstrip().endswith("="),
                    "Ambiguous or continued control")
            if card in ("L.S.", "WGHT", "EXTI", "SHEL"):
                length = {"L.S.": 1, "WGHT": 2, "EXTI": 1, "SHEL": 2}[card]
                require(len(tokens) - 1 <= length, "Extended control cannot be replaced")
            used.add(card)
            if card == "HKLF":
                require(tokens[1:] == ["4"], "Expected plain HKLF 4")
                break
            continue
        require(not (card == "CGLS" and "cycles" in changes), "Unsupported refinement method")
        lines.append(line)
    require("HKLF" in used, "Missing HKLF 4")
    index = next((i for i, line in enumerate(lines) if line.split()[0].upper() == "UNIT"), None)
    require(index is not None and not lines[index].rstrip().endswith("="),
            "Expected a single-line UNIT instruction")
    lines[index+1:index+1] = [v for v in updates.values() if v]
    return "\n".join(lines + ["HKLF 4", "END", ""])


def refine(tools, work, model, data, changes):
    text = file(model).read_text(encoding="latin-1")
    validate_input(text)
    prepared = prepare(text, changes)
    with (work / "model.ins").open("x", encoding="latin-1", newline="\n") as f:
        f.write(prepared)
    copy(data, work / "model.hkl")
    stamp = digest(data)
    native = identity(tools)
    control = digest(work / "model.ins")
    run([tool(tools, "shelxl"), "model"], work, 3600)
    require(native == identity(tools) and digest(work / "model.ins") == control,
            "Refinement program or instructions changed")
    save(work / "program.json", {"sha256": native})
    require(digest(work / "model.hkl") == stamp, "Reflection input changed")
    result = summary(work / "model.res", work / "model.lst")
    result["reflections"] = len(reflections(work / "model.fcf"))
    save(work / "metrics.json", result)
    save(work / "controls.json", changes)
