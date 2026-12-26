"""Experimental geometric screen of continuous indices. No changes to integration."""

from collections import defaultdict
from itertools import product

import numpy as np

from ..records import file, inventory, outside, read, require, save
from . import spot_input
from .observed import stamp

NEAR = .07
RADIUS = .03


def nearest(q, lattice):
    """Minimize distance in index units, including centered grids."""
    require(lattice in {"P", "A", "B", "C", "I", "F"}, "Unsupported grid convention")
    if lattice == "P":
        return np.rint(q).astype(int)
    axes = {"A": (1, 2), "B": (0, 2), "C": (0, 1), "I": (0, 1, 2)}
    best = np.full(len(q), np.inf)
    nodes = np.zeros_like(q, dtype=int)
    for bits in product((0, 1), repeat=3):
        if lattice == "F":
            allowed = len(set(bits)) == 1
        else:
            allowed = sum(bits[i] for i in axes[lattice]) % 2 == 0
        if allowed:
            test = bits + 2*np.rint((q-bits)/2)
            distance = np.linalg.norm(q-test, axis=1)
            mask = distance < best
            nodes[mask] = test[mask]
            best[mask] = distance[mask]
    return nodes


def support(mask, nodes, scans, lines):
    by_node = defaultdict(set)
    for k in np.flatnonzero(mask):
        by_node[tuple(nodes[k])].add(int(scans[k]))
    return dict(count=int(mask.sum()), nodes=len(by_node),
                repeated_nodes=sum(len(v) > 1 for v in by_node.values()),
                scans=sorted(set(scans[mask].tolist())), sample_lines=lines[mask][:12].tolist())


def offsets(delta, nodes, scans, lines):
    if not len(delta):
        return []
    sign = delta[np.arange(len(delta)), np.argmax(abs(delta), axis=1)]
    folded = np.where(sign[:, None] < 0, -delta, delta)
    bins = defaultdict(list)
    for i, key in enumerate(np.rint(folded/RADIUS).astype(int)):
        bins[tuple(key)].append(i)
    # Pool neighboring bins before applying the proposal limit. A compact
    # group can straddle several boundaries without filling any single bin.
    neighbors = list(product((-1, 0, 1), repeat=3))

    def nearby(key):
        i, j, k = key
        for a, b, c in neighbors:
            yield bins.get((i+a, j+b, k+c), ())

    scores = {key: sum(map(len, nearby(key))) for key in bins}
    found = []
    for key in sorted(scores, key=scores.get, reverse=True)[:64]:
        if scores[key] < 4:
            break
        ix = [i for group in nearby(key) for i in group]
        center = np.median(folded[ix], axis=0)
        if any(np.linalg.norm(center-s*np.array(item["offset"])) < RADIUS
               for item in found for s in (-1, 1)):
            continue
        forward, reverse = (np.linalg.norm(delta-s*center, axis=1) < RADIUS for s in (1, -1))
        evidence = support(forward | reverse, nodes, scans, lines)
        if evidence["nodes"] >= 4 and len(evidence["scans"]) >= 2:
            found.append(dict(evidence, offset=center.tolist(), forward=int(forward.sum()),
                              reverse=int(reverse.sum())))
    return sorted(found, key=lambda item: -item["nodes"])[:5]


def rotation(delta, nodes, scans, lines, basis):
    """Small-angle approximation in Cartesian coordinates with reverse control."""
    if len(nodes) < 6 or len(np.unique(nodes, axis=0)) < 6:
        return None
    xyz = nodes @ basis.T
    jac = np.linalg.inv(basis) @ np.cross(np.eye(3), xyz[:, None, :]).transpose(0, 2, 1)
    rng = np.random.default_rng(42)
    pick = rng.integers(len(nodes), size=(1024, 2))
    picks = pick[np.linalg.norm(np.cross(xyz[pick[:, 0]], xyz[pick[:, 1]]), axis=1) > 1e-9]
    if not len(picks):
        return None
    hypotheses = (np.linalg.pinv(jac[picks].reshape(-1, 6, 3)) @
                  delta[picks].reshape(-1, 6, 1))[:, :, 0]
    size = np.linalg.norm(hypotheses, axis=1)
    hypotheses = hypotheses[(size > 1e-5) & (size < .12)]
    if not len(hypotheses):
        return None
    sample = rng.choice(len(nodes), min(len(nodes), 2048), replace=False)
    design, observed = jac[sample], delta[sample]

    def score(w):
        return np.count_nonzero(np.linalg.norm(design@w-observed, axis=1) < RADIUS)

    def matches(w):
        return np.linalg.norm(jac@w-delta, axis=1) < RADIUS

    omega = max(hypotheses, key=score)
    for _ in range(3):
        mask = matches(omega)
        if mask.sum() < 6 or np.linalg.matrix_rank(nodes[mask]) != 3:
            return None
        omega = np.linalg.lstsq(jac[mask].reshape(-1, 3), delta[mask].ravel(), rcond=None)[0]
    mask = matches(omega)
    evidence = support(mask, nodes, scans, lines)
    if (evidence["nodes"] < 6 or len(evidence["scans"]) < 2 or
            np.linalg.matrix_rank(nodes[mask]) != 3 or not 0 < np.linalg.norm(omega) < .12):
        return None
    reverse = support(matches(-omega), nodes, scans, lines)
    return dict(evidence, radians=omega.tolist(), degrees=float(np.degrees(np.linalg.norm(omega))),
                reverse=reverse, forward_exceeds_reverse=evidence["count"] > reverse["count"])


def screen(q, angles, scans, lines, basis, lattice):
    """A scan number of zero indicates that the assignment is unavailable."""
    nodes = nearest(q, lattice)
    distance = np.linalg.norm(q-nodes, axis=1)
    near = distance < NEAR
    assigned = (scans > 0) & np.any(nodes != 0, axis=1)
    main = assigned & near
    primary = {}
    for i in np.flatnonzero(main):
        key = (scans[i], tuple(nodes[i]))
        if key not in primary or distance[i] < distance[primary[key]]:
            primary[key] = i
    remaining = assigned & ~near & (distance < .55)
    matches = []
    for j in np.flatnonzero(remaining):
        i = primary.get((scans[j], tuple(nodes[j])))
        if i is None:
            continue
        angle = (angles[i, 1:3]-angles[j, 1:3]+180) % 360 - 180
        if np.linalg.norm(angle) < 6 and np.linalg.norm(q[i]-q[j]) > .08:
            matches.append((i, j))
            remaining[j] = False
    fixed, rotated = [], None
    if matches:
        i, j = np.array(matches).T
        args = q[j]-q[i], nodes[i], scans[j], lines[j]
        fixed = offsets(*args)
        rotated = rotation(*args, basis)
    loose = offsets(q[remaining]-nodes[remaining], nodes[remaining], scans[remaining], lines[remaining])
    integer = np.rint(q).astype(int)
    odd = (np.linalg.norm(q-integer, axis=1) < NEAR) & ~near & (scans > 0)
    exceptions = support(odd, integer, scans, lines)
    flags = []
    if fixed:
        flags.append("repeated_offset")
    if loose:
        flags.append("unpaired_offsets")
    if rotated:
        flags.append("possible_rotation" if rotated["forward_exceeds_reverse"] else "ambiguous_rotation")
        if fixed or loose:
            flags.append("overlapping_signatures")
    if (scans == 0).any():
        flags.append("unassigned_spots")
    if exceptions["repeated_nodes"]:
        flags.append("repeated_centering_exception")
    unique = np.unique(nodes[main], axis=0)
    adequate = (len(set(scans[main])) >= 2 and len(unique) >= 6 and
                np.linalg.matrix_rank(unique) == 3)
    return dict(status="insufficient_evidence" if not adequate else
                ("review_required" if flags else "screened_spots_only"),
                flags=flags, decision="human_review", integration_impact="unverified",
                spot_count=len(q), main_nodes=len(unique), near=int(near.sum()),
                unassigned=int((scans == 0).sum()), matched=len(matches),
                offsets=fixed, unpaired=loose, rotation=rotated, centering_exceptions=exceptions,
                by_scan={str(k): {"near": int(np.sum(near & (scans == k))),
                                  "total": int(np.sum(scans == k))} for k in sorted(set(scans)-{0})})


def execute(args):
    root = args.directory.absolute()
    require(not args.source_run or args.verify, "Use --source-run only to verify a spot review")
    source = args.source_run if args.verify else args.run
    expected = args.receipt_sha256
    require(bool(source) == (expected is not None), "Supply a run and its integration receipt digest")
    if source:
        outside(root, source)
        expected = expected.lower()
        text, logs = spot_input.frozen(source, expected)
    else:
        text, logs = spot_input.example()
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        result = screen(*spot_input.parse(text, logs))
    result.update(schema=1, generated_here=source is None, integration_receipt=expected,
                  scope="indexed spot table only")
    if source:
        require(spot_input.frozen(source, expected) == (text, logs), "Spot inputs changed")
    if args.verify:
        receipt = read(file(root/"receipt.json"))
        items = inventory(root)
        items.pop("receipt.json")
        require(set(items) == {"result.json"} and receipt == {"files": items, "schema": 1} and
                stamp(read(file(root/"result.json"))) == stamp(result),
                "Spot review differs from its inputs or receipt")
    else:
        root.mkdir()
        save(root/"result.json", result)
        save(root/"receipt.json", {"files": inventory(root), "schema": 1})
    print("GENERATED" if source is None else "LOCAL", "SPOT SCREEN", result["status"])
    print("Inspect result.json locally. Integration impact remains unverified.")
    require(result["status"] != "insufficient_evidence", "Insufficient scan or node coverage")
