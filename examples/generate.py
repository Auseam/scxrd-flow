"""Generate fictional observations for testing file handoffs with local programs.

The points are random, with no chemical model. The numbers are didactic only.
Install Gemmi and NumPy to regenerate the example, or use the release archive.
"""

import json
import math
from pathlib import Path
import random
import sys

import gemmi
import numpy as np


def generate(folder):
    folder.mkdir()
    rng = random.Random(1741)
    cell = gemmi.UnitCell(12.5, 13.75, 14.25, 82, 92, 101)

    def distance(p, q):
        delta = [u - v for u, v in zip((p.x, p.y, p.z), (q.x, q.y, q.z))]
        wrapped = gemmi.Fractional(*(v - round(v) for v in delta))
        return cell.orthogonalize(wrapped).length()

    def opposite(p):
        return gemmi.Fractional(-p.x, -p.y, -p.z)

    points = []
    while len(points) < 13:
        p = gemmi.Fractional(*(round(rng.random(), 5) for _ in range(3)))
        if distance(p, opposite(p)) < 1.5:
            continue
        if all(min(distance(p, q), distance(p, opposite(q))) > 1.65 for q in points):
            points.append(p)
    array = np.array([[p.x, p.y, p.z] for p in points])
    factor = gemmi.Element("C").it92
    rows = []
    for h in range(16):
        for k in range(-16, 17):
            for l in range(-17, 18):
                if (h, k, l) <= (0, 0, 0):
                    continue
                inv = cell.calculate_1_d2((h, k, l))
                if not 0.012 < inv < 1.4:
                    continue
                falloff = math.exp(-2 * math.pi**2 * 0.03 * inv)
                phases = np.cos(2 * math.pi * (array @ [h, k, l]))
                fc = float(2 * factor.calculate_sf(inv / 4) * falloff * phases.sum())
                sigma = 1.25 + 0.02 * fc * fc
                intensity = rng.gauss(fc * fc, sigma)
                row = f"{h:4}{k:4}{l:4}{intensity:8.2f}{sigma:8.2f}{1:4}"
                if len(row) != 32:
                    raise ValueError("Unexpected field width")
                rows.append(row)
    observations = len(rows)
    rows.append("   0   0   0    0.00    0.00   0")
    rows.append("GENERATED EXAMPLE")
    text = ("TITL GENERATED EXAMPLE\nCELL 0.71073 12.5 13.75 14.25 82 92 101\n"
            "ZERR 2 0.001 0.001 0.001 0.01 0.01 0.01\nLATT 1\nSFAC C\nUNIT 26\n"
            "HKLF 4\nEND\n")
    plan = {"solve": True, "trials": [
        {"cycles": 3}, {"weights": [0.1, 0.2]},
        {"extinction": 0.001}, {"resolution": [10.0, 1.0]},
    ]}
    for name, body in (("start.ins", text), ("table.hkl", "\n".join(rows) + "\n"),
                       ("plan.json", json.dumps(plan, indent=2) + "\n")):
        with (folder / name).open("x", encoding="ascii", newline="\n") as out:
            out.write(body)
    print("Generated observations", observations)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
