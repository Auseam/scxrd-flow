"""Read five or six columns, optionally packed in conventional fixed fields."""

import math
import re
from collections.abc import Iterable

from .common import Findings, LINE_LIMIT

_INT = re.compile(r"[+-]?[0-9]{1,16}")
_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[EeDd][+-]?[0-9]+)?")


class InvalidRow(ValueError):
    pass


def _integer(token, reason):
    if not _INT.fullmatch(token):
        raise InvalidRow(reason)
    return int(token)


def _real(token, fixed):
    if len(token) > 64 or not _NUMBER.fullmatch(token):
        raise InvalidRow("invalid_number")
    normalized = token.upper().replace("D", "E")
    mantissa, _, exponent = normalized.partition("E")
    if fixed and "." not in mantissa:
        normalized = mantissa + "E" + str(int(exponent or "0") - 2)
    value = float(normalized)
    if not math.isfinite(value) or (value == 0 and any(c in "123456789" for c in mantissa)):
        raise InvalidRow("number_range")
    return value


def _fields(line):
    return [line[a:b].strip() for a, b in ((0, 4), (4, 8), (8, 12), (12, 20), (20, 28))]


def _signs(row):
    if row is None:
        return None
    intensity, sigma = row
    return intensity < 0, sigma <= 0


def _parse(line, mode):
    if "\x00" in line:
        raise InvalidRow("invalid_text")
    if mode == "auto":
        if len(line) in (12, 28, 32) and "\t" not in line:
            try:
                packed = _parse(line, "fixed")
            except InvalidRow:
                pass
            else:
                try:
                    separated = _parse(line, "free")
                except InvalidRow:
                    return packed
                # Never guess if either interpretation would change the checks.
                if _signs(separated) != _signs(packed):
                    raise InvalidRow("ambiguous_format")
                return packed
        return _parse(line, "free")
    fixed = mode == "fixed"
    if fixed:
        if "\t" in line or len(line) not in (12, 28, 32):
            raise InvalidRow("field_width")
        fields = _fields(line)[:3] if len(line) == 12 else _fields(line)
        if len(line) == 32 and line[28:].strip():
            fields.append(line[28:].strip())
    else:
        fields = line.split()
    if len(fields) not in (3, 5, 6):
        raise InvalidRow("column_count")
    indices = tuple(_integer(t, "invalid_index") for t in fields[:3])
    stop = indices == (0, 0, 0)
    if len(fields) == 3:
        if not stop:
            raise InvalidRow("column_count")
        return None
    intensity, sigma = (_real(t, fixed) for t in fields[3:5])
    if len(fields) == 6:
        _integer(fields[5], "invalid_batch")
    return None if stop else (intensity, sigma)


def check(lines: Iterable[str | None], *, mode: str = "auto", limit: int = 8,
          strict: bool = False):
    """Check syntax, sign and termination. Never merge or modify observations."""
    if mode not in ("auto", "free", "fixed"):
        raise ValueError("Invalid format")
    findings = Findings(limit)
    line_no = rows = bad = negative = tail = 0
    marker = None
    partial = False
    for line_no, raw in enumerate(lines, 1):
        if raw is not None:
            raw = raw.rstrip("\r\n")
            if len(raw) <= LINE_LIMIT and not raw.strip():
                continue
        if marker is not None:
            tail += 1
            if raw is None or len(raw) > LINE_LIMIT:
                findings.add("line_too_long", line_no)
            else:
                try:
                    _parse(raw, mode)
                except InvalidRow as exc:
                    if str(exc) == "ambiguous_format":
                        findings.add("ambiguous_format", line_no)
                else:
                    findings.add("row_after_end", line_no)
            continue
        try:
            if raw is None or len(raw) > LINE_LIMIT:
                raise InvalidRow("line_too_long")
            parsed = _parse(raw, mode)
        except InvalidRow as exc:
            bad += 1
            findings.add(str(exc), line_no)
            if strict:
                partial = True
                break
            continue
        if parsed is None:
            marker = line_no
            continue
        intensity, sigma = parsed
        rows += 1
        negative += int(intensity < 0)
        if sigma <= 0:
            findings.add("nonpositive_sigma", line_no)
    if not partial:
        if marker is None:
            findings.add("missing_end")
        if not rows:
            findings.add("no_rows")
    return {
        "kind": "hkl", "lines": line_no, "rows": rows, "malformed": bad,
        "negative": negative, "end_line": marker, "trailing": tail,
        "partial": partial, "review": bool(findings.counts), **findings.result(),
    }
