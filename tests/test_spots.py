"""Artificial continuous vectors and small, invented integration records."""

import numpy as np
import pytest

from scxrd_flow import cli
from scxrd_flow.records import Stop, digest, inventory, read, save
from scxrd_flow.robustness import spot_input as source, spots


def test_two_scan_offset(tmp_path):
    out = tmp_path/"check"
    assert cli.main(["screen", str(out), "--demo"]) == 0
    result = read(out/"result.json")
    assert result["generated_here"] and result["decision"] == "human_review"
    assert result["flags"] == ["repeated_offset"]
    assert result["offsets"][0]["offset"] == pytest.approx([.16, 0, 0])
    assert result["matched"] == 12 and result["offsets"][0]["repeated_nodes"] == 6
    assert cli.main(["screen", str(out), "--verify"]) == 0
    save(out/"unplanned.json", {})
    assert cli.main(["screen", str(out), "--verify"]) == 1


def test_empty_and_ambiguous_assignments_are_insufficient():
    text, logs = source.example()
    ambiguous = spots.screen(*source.parse(text, {1: logs[1], 2: logs[1]}))
    assert ambiguous["status"] == "insufficient_evidence" and ambiguous["unassigned"] == 24
    empty = spots.screen(*source.parse(text.partition("REF1K")[0], logs))
    assert empty["status"] == "insufficient_evidence" and not empty["offsets"]


def test_repeated_offset_without_observed_primary():
    q, angles, scans, lines, basis, lattice = source.parse(*source.example())
    q[1::2, 0] += 5
    result = spots.screen(q, angles, scans, lines, basis, lattice)
    assert not result["offsets"] and result["unpaired"][0]["nodes"] == 6


@pytest.mark.parametrize("before,after", [
    ("REF1K", "REF2K"), ("REF1K", "REF1K  "), ("ORT3", "ORT2"),
    ("CELL 10", "CELL 6"), ("0.1 0 0", "-0.1 0 0"), ("BRAVAIS P", "BRAVAIS R"),
])
def test_unsupported_geometry_stops(before, after):
    text, logs = source.example()
    with pytest.raises((ValueError, Stop)):
        spots.screen(*source.parse(text.replace(before, after, 1), logs))


def test_scan_boundaries():
    _, logs = source.example()
    labels = source.assign(np.array([[360., 10.001, 9, 0], [0., 10.002, 9, 0]]), logs)
    assert labels.tolist() == [1, 0]


def test_centering_and_repetition():
    q = np.array([[1, 0, 0], [1, 0, 0], [2, 1, 1], [2, 1, 1]], dtype=float)
    result = spots.screen(q, np.zeros((4, 4)), np.array([1, 2, 1, 2]),
                          np.arange(4), np.eye(3), "I")
    assert result["centering_exceptions"]["repeated_nodes"] == 1
    assert "repeated_centering_exception" in result["flags"]
    assert result["status"] == "insufficient_evidence"


def test_small_rotation_requires_more_than_one_scan():
    basis = np.array([[.14, .02, .01], [0., .11, 0.], [0., 0., .13]])
    nodes = np.array([[4, 2, 3], [2, 1, 4], [2, -4, 3], [7, 3, 1], [6, 4, 3], [1, 1, -6]])
    omega = np.array([.02, -.04, .01])
    delta = np.cross(omega, nodes@basis.T)@np.linalg.inv(basis).T
    evidence = spots.rotation(delta, nodes, np.array([1, 2]*3), np.arange(6), basis)
    assert evidence["radians"] == pytest.approx(omega) and evidence["forward_exceeds_reverse"]
    assert spots.rotation(delta, nodes, np.ones(6), np.arange(6), basis) is None


def run_files(run, *, omit=False, simulated=False, mixed=False, missing_raw=False):
    run.mkdir()
    src = run/"source-0001"
    work = run/"integrate-0002"
    text, logs = source.example()
    for folder in (src, work):
        (folder/"frames").mkdir(parents=True)
        for i in logs:
            (folder/"frames"/f"fake-{i}.sfrm").write_bytes(b"fixture only")
    save(src/"mode.json", dict(from_frames=True, simulated=simulated, count=2))
    params = dict(sigma=2, seconds=15, hardware=False, resolution=1., index_resolution=2.)
    save(src/"plan.json", dict(solve=False, trials=[{"cycles": 2}], integration=params,
                               scaling=dict(lattice="P", point_group="1")))
    save(work/"request.json", dict(stage="integrate", settings=dict(params, count=2, seed=False)))
    meta = dict(scans=2, frame_counts=[1, 1], resolution=[1., 1.],
                raw=["a.raw", "b.raw"], lattice="P")
    save(work/"integration.json", meta)
    save(work/"response.json", meta)
    for name in meta["raw"]:
        if not (missing_raw and name == "a.raw"):
            (work/name).write_bytes(b"example")
    (work/"integrated.p4p").write_bytes(b"example")
    (work/"run_0m._ls").write_bytes(b"End global unit cell refinement")
    (work/"initial.p4p").write_text(text, encoding="ascii")
    for i in ([1] if omit else logs):
        prefix = "other" if mixed and i == 2 else "run"
        (work/f"{prefix}_{i:02}._ls").write_text(logs[i], encoding="ascii")
    save(run/"step-00.json", dict(stage="source", directory=src.name,
                                 files=inventory(src), previous=None))
    save(run/"step-01.json", dict(stage="integrate", directory=work.name,
                                 files=inventory(work), previous=digest(run/"step-00.json")))
    return digest(run/"step-01.json")


def test_recorded_inputs_and_replay(tmp_path):
    run, out = tmp_path/"run", tmp_path/"report"
    sha = run_files(run)
    assert cli.main(["screen", str(out), "--run", str(run)]) == 1
    assert cli.main(["screen", str(out), "--run", str(run), "--receipt-sha256", "0"*64]) == 1
    assert not out.exists()
    assert cli.main(["screen", str(out), "--run", str(run), "--receipt-sha256", sha]) == 0
    args = ["screen", str(out), "--verify", "--source-run", str(run), "--receipt-sha256", sha]
    assert cli.main(args) == 0
    assert cli.main(["screen", str(out), "--verify"]) == 1
    with (run/"integrate-0002"/"run_02._ls").open("ab") as handle:
        handle.write(b"changed")
    assert cli.main(args) == 1


@pytest.mark.parametrize("args", [{"omit": True}, {"simulated": True}, {"mixed": True},
                                  {"missing_raw": True}])
def test_partial_or_mock_receipts_rejected(tmp_path, args):
    run = tmp_path/"run"
    sha = run_files(run, **args)
    with pytest.raises(Stop):
        source.frozen(run, sha)


def test_cluster_straddles_multiple_bin_edges():
    q, angles, scans, lines, basis, lattice = source.parse(*source.example())
    sides = np.array([[-1, -1, -1], [1, -1, -1], [-1, 1, -1],
                      [-1, -1, 1], [1, 1, 1], [1, 1, -1]]*2)
    q[1::2] = q[::2]+[.135, .075, .045]+.005*sides
    result = spots.screen(q, angles, scans, lines, basis, lattice)
    assert "repeated_offset" in result["flags"] and result["offsets"][0]["count"] == 12
