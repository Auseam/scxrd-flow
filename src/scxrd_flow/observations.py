"""Conservative checks between fixed-column observations and a scaled table."""

from collections import Counter
import math

from .records import file, require


def keys(paths, *, output=False):
    counts = Counter()
    for path in paths:
        before = counts.total()
        with file(path).open(encoding="latin-1") as rows:
            for line in rows:
                if not line.strip():
                    continue
                try:
                    index = tuple(int(line[i:i+4]) for i in (0, 4, 8))
                except ValueError:
                    require(not output, "Invalid table indices")
                    continue
                if index == (0, 0, 0):
                    if output:
                        break
                    continue
                # Only this RAW layout is supported. Never infer the batch from a filename.
                require(len(line.rstrip("\r\n")) >= 32, "Missing observation fields")
                intensity, sigma = float(line[12:20]), float(line[20:28])
                require(math.isfinite(intensity) and math.isfinite(sigma),
                        "Nonfinite observation")
                batch = int(line[28:32])
                counts[index + (batch,)] += 1
        require(counts.total() > before, "No recognizable observations")
    return counts


def audit(raw, table):
    original = keys(raw)
    scaled = keys([table], output=True)
    require(not (scaled - original), "Output keys not present in original batches")
    lost = original - scaled
    partial = sum(n for key, n in lost.items() if key in scaled)
    return {"raw_count": original.total(), "scaled_count": scaled.total(),
            "missing_count": lost.total(), "ambiguous_missing": partial,
            "batches": len({key[3] for key in scaled}),
            "repeated_keys": sum(n > 1 for n in scaled.values()),
            "unmerged_requested": True, "manual_scaling_review": True}
