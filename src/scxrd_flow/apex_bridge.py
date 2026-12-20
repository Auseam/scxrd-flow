"""Stage adapter for a separately installed APEX environment.

The caller selects an isolated working directory. All paths returned to the
caller identify local artifacts from the current attempt.
"""

import configparser
import inspect
import json
import math
import os
from pathlib import Path
import sys
import time


def ensure(condition):
    if not condition:
        raise RuntimeError("Interface or output check failed")


def local(name, suffix):
    root = Path.cwd().resolve()
    path = (root / name).resolve()
    ensure(path.is_file() and path.is_relative_to(root) and path.stat().st_size
           and path.suffix.lower() == suffix)
    return path


def load_cell(params, path):
    from interface.p4p import P4P

    cell = P4P()
    cell.read(str(path))
    if cell.spatial is None:
        cell.spatial = params.sp
    params.fromP4P(cell, header=params.hd)
    ensure(params.lsqp is not None)
    volume = float(params.lsqp.GetVolume())
    ensure(math.isfinite(volume) and volume > 0)
    ensure(len(params.spots) > 0 and len(params.cellreflections) > 0)
    params.workfolder = str(Path.cwd())
    params.samplename = "run"


def setup(header):
    from automation2.automaton import AutomatonParams
    from filetype.imagereader import ReadHeader
    from interface.p4p import Spline

    params = AutomatonParams(samplename="run")
    params.workfolder = str(Path.cwd())
    params.hd = ReadHeader(str(header))
    params.sp = Spline()
    params.sp.linear(sizex=params.hd.h.xsize, sizey=params.hd.h.ysize)
    return params


def coverage(groups, selected):
    grouped = [Path(group.filepat % n + group.ext).resolve()
               for group in groups for n in group.numbers]
    ensure(sorted(grouped) == sorted(p.resolve() for p in selected))
    return [len(g.numbers) for g in groups]


def runtime_limits(path, count, requested):
    config = configparser.ConfigParser(interpolation=None, strict=True)
    config.read(path, encoding="latin-1")
    values = [float(v) for v in config["INTEGRATE"]["RESMAX"].split(",")]
    ensure(len(values) == count and all(math.isclose(
        v, requested, rel_tol=1e-6, abs_tol=1e-7) for v in values))
    return values


def integrate(settings):
    from automation2.integration import SaintOffline
    from automation2.unitcell import UnitCell, scangroups

    frames = Path.cwd() / "frames"
    selected = sorted(p for p in frames.iterdir() if p.suffix.lower() == ".sfrm")
    ensure(len(selected) == settings["count"] and selected)
    params = setup(selected[0])
    params.sigmafactor = settings["sigma"]
    if settings["seed"]:
        groups = scangroups.scanDirectoryForImageFiles(
            directory=str(frames), files=[str(p) for p in selected])
        load_cell(params, local("seed.p4p", ".p4p"))
        params.scangroups = groups
    else:
        UnitCell(directory=str(frames), collect=False, pattern="*.sfrm", minspots=3,
                 resolution=settings["index_resolution"], bravais=True,
                 refinehardware=settings["hardware"]).perform(params)
    ensure(params.lsqp is not None and len(params.scangroups) > 0)
    sizes = coverage(params.scangroups, selected)
    params.resolution = settings["resolution"]
    params.toP4P().write(str(Path.cwd() / "initial.p4p"))
    local("initial.p4p", ".p4p")

    class Integration(SaintOffline):
        def _configure(self, parameters):
            ini, seed = super()._configure(parameters)
            ini["INTEGRATE"]["RESMAX"] = ",".join(
                str(settings["resolution"]) for _ in parameters.scangroups)
            if "box" in settings:
                ini.setInitialBoxSize((settings["box"],) * 3)
            if "refine_box" in settings:
                ini.setBoxSizeRefinementEnabled(settings["refine_box"])
            return ini, seed

    task = Integration(refinehardware=settings["hardware"], updateresolution=False,
                       idletask=lambda: None, force_kill=False)
    task._integrate(params, wait=False, refinehardware=settings["hardware"],
                    updateresolution=False, idletask=lambda: None)
    proc = task._SaintMixin__saint
    ini_path = Path(proc._Integration__inifn)
    deadline = time.monotonic() + settings["seconds"]
    limits = None
    while proc.state() != proc.ProcessState.NotRunning:
        if limits is None and ini_path.is_file():
            try:
                limits = runtime_limits(ini_path, len(sizes), settings["resolution"])
            except (OSError, KeyError, ValueError, RuntimeError, configparser.Error):
                pass
        if time.monotonic() > deadline:
            proc.kill(force=True)
            proc.waitForFinished(30000)
            raise TimeoutError()
        proc.waitForFinished(1000)
    ensure(proc.normalExit() and int(proc.exitCode()) == 0)
    ini = task._SaintMixin__ini
    if ini_path.is_file() or limits is None:
        limits = runtime_limits(ini_path, len(sizes), settings["resolution"])
    raw = [local(name, ".raw") for name in params.rawfns]
    ensure(raw and len(raw) == len(set(raw)) == len(sizes))
    load_cell(params, local(ini.p4pFile(), ".p4p"))
    params.toP4P().write(str(Path.cwd() / "integrated.p4p"))
    local("integrated.p4p", ".p4p")
    logs = list(Path.cwd().glob("*_0m._ls"))
    ensure(logs and all("End global unit cell refinement" in p.read_text(
        encoding="latin-1") for p in logs))
    return {"raw": [p.relative_to(Path.cwd()).as_posix() for p in raw],
            "scans": len(limits), "resolution": limits, "frame_counts": sizes,
            "lattice": str(params.lsqp.GetBravaisLattice())}


def scale(settings):
    from PyQt5 import QtWidgets
    from automation2 import scaling
    from interface import sadabs2

    application = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    params = setup(local("first.sfrm", ".sfrm"))
    load_cell(params, local("input.p4p", ".p4p"))
    ensure(str(params.lsqp.GetBravaisLattice()) == settings["lattice"])
    raw = [local(name, ".raw") for name in settings["raw"]]
    params.rawfns = [str(p) for p in raw]
    progress = scaling.progressdialog.ProgressDialog(None, silent=True)
    job = sadabs2.Sadabs("Automation", scaling.SilentQuestion(), progress)
    original = job.generateHklFile
    called = []

    def unmerged(*args, **kwargs):
        kwargs["fileType"] = "unmerged"
        called.append(True)
        return original(*args, **kwargs)

    job.generateHklFile = unmerged
    result = job.runSadabs([p.name for p in raw], settings["point_group"],
                           fastScans=None, workingDir=str(Path.cwd()))
    ensure(result.ok and called and application is not None)
    table = local(result.hklFile, ".hkl")
    local(table.with_suffix(".abs"), ".abs")
    return {"table": table.relative_to(Path.cwd()).as_posix(),
            "rejected_percent": float(result.totalPercentRejected),
            "redundancy": float(result.redundancy),
            "transmission_ratio": float(result.transRatio)}


def probe():
    from automation2.automaton import AutomatonParams
    from automation2.integration import SaintOffline
    from automation2.unitcell import UnitCell, scangroups
    from automation2 import scaling
    from filetype.imagereader import ReadHeader
    from interface.p4p import P4P, Spline
    from interface.sadabs2 import Sadabs
    from PyQt5 import QtWidgets

    required = (AutomatonParams.fromP4P, AutomatonParams.toP4P, SaintOffline._integrate,
                SaintOffline._configure, UnitCell.perform, scangroups.scanDirectoryForImageFiles,
                ReadHeader, P4P.read, Spline.linear, Sadabs.runSadabs, Sadabs.generateHklFile,
                scaling.SilentQuestion, QtWidgets.QApplication)
    ensure(all(callable(x) for x in required))
    params = inspect.signature(Sadabs.generateHklFile).parameters
    ensure("fileType" in params or any(v.kind == inspect.Parameter.VAR_KEYWORD
                                      for v in params.values()))
    return {"api_import": True}


def main():
    sys.path.insert(0, sys.argv[1])
    os.environ["QT_QPA_PLATFORM"] = "offscreen"
    request = json.loads(Path("request.json").read_text(encoding="utf-8"))
    if request["stage"] == "probe":
        result = probe()
    else:
        result = {"integrate": integrate, "scale": scale}[request["stage"]](request["settings"])
    with Path("response.json").open("x", encoding="utf-8") as stream:
        json.dump(result, stream, allow_nan=False)


if __name__ == "__main__":
    main()
