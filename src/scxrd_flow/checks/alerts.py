"""Summarize checkCIF plain text without copying messages or header fields."""

import re
from collections.abc import Iterable

from .common import Findings, LINE_LIMIT

_FLAGS = re.I | re.ASCII
_DETAIL = re.compile(
    r"([A-Z][A-Z0-9_]{0,39})_ALERT_([1-5])_([ABCG])(?=$|[\s.:;-])", _FLAGS
)
_CODE = re.compile(r"[A-Z]{2,7}[0-9]{2,5}", _FLAGS)
_SUMMARY = re.compile(
    r"(\d{1,12})\s+ALERT\s+(?:level\s+([ABCG])|type\s+([1-5]))\b", _FLAGS
)
_LOOKS_LIKE = re.compile(r"_ALERT_|(?<!\w)\d+\s+ALERT\s+(?:level|type)\b", _FLAGS)


def summarize(lines: Iterable[str | None], *, limit: int = 8, codes: bool = False):
    """Count occurrences, including repeated IDs. Compare a single report's totals."""
    findings = Findings(limit)
    levels = dict.fromkeys("ABCG", 0)
    types = dict.fromkeys("12345", 0)
    examples = {key: [] for key in levels}
    declared = {}
    summaries = 0
    line_no = 0
    for line_no, raw in enumerate(lines, 1):
        if raw is None or len(raw.rstrip("\r\n")) > LINE_LIMIT:
            findings.add("line_too_long", line_no)
            continue
        line = raw.strip()
        if match := _DETAIL.match(line):
            code, category, level = match.groups()
            level = level.upper()
            levels[level] += 1
            types[category] += 1
            if len(examples[level]) < limit:
                item = {"line": line_no, "type": category}
                if codes and _CODE.fullmatch(code):
                    item["code"] = code.upper()
                examples[level].append(item)
            if _LOOKS_LIKE.search(line, match.end()):
                findings.add("multiple_markers", line_no)
        elif match := _SUMMARY.match(line):
            if _LOOKS_LIKE.search(line, match.end()):
                findings.add("multiple_markers", line_no)
            number, level, category = match.groups()
            key = (level or category).upper()
            summaries += 1
            if key in declared:
                findings.add("repeated_total", line_no)
            else:
                declared[key] = (int(number), line_no)
        elif _LOOKS_LIKE.search(line):
            findings.add("unknown_marker", line_no)

    for key, (number, pos) in declared.items():
        if number != (levels | types)[key]:
            findings.add("total_mismatch", pos)
    total = sum(levels.values())
    if not total and not (set(levels) <= declared.keys() or set(types) <= declared.keys()):
        findings.add("no_details")
    return {
        "kind": "alerts", "lines": line_no, "alerts": total, "levels": levels,
        "types": types, "summary_lines": summaries, "examples": examples,
        "review": bool(total or findings.counts), **findings.result(),
    }
