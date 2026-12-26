"""Console entry point with fixed, path-free messages."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys

from . import workflow, simulation, engine
from .records import read, save, require, Stop


class Parser(ArgumentParser):
    def error(self, message):
        self.exit(2, "Invalid arguments. See scxrd-flow --help.\n")


def arguments(argv):
    parser = Parser(prog="scxrd-flow")
    commands = parser.add_subparsers(dest="cmd", required=True)
    for name, help_text in (
        ("suite", "Run or verify a post-fit robustness review"),
        ("screen", "Screen indexed spot positions from a completed integration"),
        ("demo", "Trace a complete simulation in a new folder"),
        ("template", "Write empty local tool and plan templates"),
        ("doctor", "Check local executables and APEX imports"),
        ("start", "Freeze one plan, instruction file and input set"),
        ("status", "Verify receipts and display the next stage"),
        ("step", "Run one named stage in an existing native run"),
    ):
        p = commands.add_parser(name, help=help_text, allow_abbrev=False)
        p.add_argument("directory", type=Path)
        if name == "screen":
            choice = p.add_mutually_exclusive_group(required=True)
            choice.add_argument("--demo", action="store_true")
            choice.add_argument("--run", type=Path, help="workflow after integration")
            choice.add_argument("--verify", action="store_true")
            p.add_argument("--source-run", type=Path, help="original run for verification")
            p.add_argument("--receipt-sha256", help="independently retained step-01.json digest")
        if name == "suite":
            choice = p.add_mutually_exclusive_group(required=True)
            choice.add_argument("--demo", action="store_true")
            choice.add_argument("--input", type=Path, help="numeric observation JSON")
            choice.add_argument("--verify", action="store_true")
            choice.add_argument("--run", type=Path, help="completed native workflow")
            p.add_argument("--channels", action="store_true", help="require ordered native pairs")
            p.add_argument("--source-run", type=Path, help="original run for native channel verification")
            p.add_argument("--tools", type=Path, help="local executable settings")
            p.add_argument("--scaling", help="alternative setting for a same-basis frame run")
            p.add_argument("--axis", type=Path, help="new isolated native trials")
            p.add_argument("--seed", type=int, help="override the generated example seed")
        if name in ("step", "doctor"):
            p.add_argument("--tools", type=Path, required=name == "doctor")
        if name == "step":
            p.add_argument("stage", choices=("integrate", "scale", "solve", "refine",
                                             "stress", "analyse"))
            p.add_argument("--confirm-cell", action="store_true",
                           help="confirm that cell, wavelength and basis match the integrated data")
            p.add_argument("--instructions", type=Path, help="deferred frame-run instructions")
            p.add_argument("--solution", type=int, help="reviewed choice, numbered from 1")
            p.add_argument("--alerts", type=Path, help="optional checkCIF text at analysis")
        if name == "start":
            p.add_argument("--plan", required=True, type=Path)
            p.add_argument("--instructions", type=Path)
            source = p.add_mutually_exclusive_group(required=True)
            source.add_argument("--frames", type=Path)
            source.add_argument("--hkl", type=Path)
            p.add_argument("--seed", type=Path, help="reviewed same-acquisition P4P")
    return parser.parse_args(argv)


def dispatch(args):
    root = args.directory.absolute()
    if args.cmd == "screen":
        try:
            from .robustness.spots import execute
        except ImportError as exc:
            raise Stop("Install the review extra to use screen") from exc
        execute(args)
        return
    if args.cmd == "suite":
        try:
            from .robustness.suite import execute
        except ImportError as exc:
            raise Stop("Install the review extra to use suite") from exc
        execute(args)
        return
    if args.cmd == "demo":
        root = simulation.demo(root)
    elif args.cmd == "template":
        root.mkdir()
        save(root / "plan.json", simulation.template())
        save(root / "tools.json", dict.fromkeys(
            ("apex_home", "apex_python", "apex_src", "shelxt", "shelxl"), ""))
        print("Created private templates. Supply your own settings.")
        return
    elif args.cmd == "doctor":
        tools = read(args.tools)
        root.mkdir()
        for key in ("shelxt", "shelxl"):
            engine.tool(tools, key)
        if any(k.startswith("apex_") for k in tools):
            require(engine.apex(tools, "probe", {}, root)["api_import"], "APEX probe failed")
            print("APEX imports available. No integration was run.")
        print("SHELXT and SHELXL paths found. No model was run.")
        return
    elif args.cmd == "start":
        workflow.start(root, read(args.plan), args.instructions,
                       frames=args.frames, seed=args.seed, hkl=args.hkl)
    elif args.cmd == "step":
        require(args.tools or args.stage == "analyse", "Provide the local tool settings")
        workflow.advance(root, args.stage, read(args.tools) if args.tools else {},
                         solution=args.solution, alerts=args.alerts,
                         confirm_cell=args.confirm_cell, instructions=args.instructions)
    steps, info, plan, stage = workflow.context(root)
    print("SIMULATION" if info["simulated"] else "LOCAL")
    if info["generated_example"]:
        print("GENERATED EXAMPLE")
    print("Verified", len(steps), "stages | next", stage)
    if "solve" in steps and stage == "refine":
        for i, item in enumerate(read(steps["solve"] / "solutions.json"), 1):
            print("Choice", i, "| rows", item["rows"])
    if "analyse" in steps:
        print("Review", steps["analyse"].name + "/review.md")


def main(argv=None):
    args = arguments(argv)
    try:
        dispatch(args)
    except Stop as exc:
        print(str(exc), file=sys.stderr)
        return 1
    except subprocess.TimeoutExpired:
        print("Timed out. Check for active local processes before retrying.", file=sys.stderr)
        return 1
    except (OSError, ValueError, TypeError, KeyError, IndexError, ArithmeticError):
        print("Invalid input, missing tool or inaccessible output. Review locally.",
              file=sys.stderr)
        return 2
    return 0
