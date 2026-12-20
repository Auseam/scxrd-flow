"""Shared, bounded diagnostics. No input text is retained in a report."""

from collections import Counter
from typing import TextIO

LINE_LIMIT = 16384


def read_lines(stream: TextIO):
    """Read text with universal newlines. Yield None once for each oversized line."""
    while part := stream.readline(LINE_LIMIT + 2):
        line = part.rstrip("\r\n")
        if len(line) <= LINE_LIMIT:
            yield line
            continue
        while part and not part.endswith("\n"):
            part = stream.readline(LINE_LIMIT + 2)
        yield None


class Findings:
    def __init__(self, limit: int):
        if not 0 <= limit <= 100:
            raise ValueError("Invalid example limit")
        self.limit = limit
        self.counts = Counter()
        self.locations = {}

    def add(self, reason: str, line: int | None = None):
        self.counts[reason] += 1
        if line is not None and self.counts[reason] <= self.limit:
            self.locations.setdefault(reason, []).append(line)

    def result(self):
        return {"issues": dict(self.counts), "locations": self.locations}
