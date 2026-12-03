#!/usr/bin/env python3
"""Validate complete, individually parseable FK .czar.hist snapshots."""

from __future__ import annotations

import argparse
import math
import pathlib
import sys
from dataclasses import dataclass
from typing import List, Optional, Tuple


class HistoryError(ValueError):
    pass


def payload(line: str) -> str:
    line = line.strip()
    if line.startswith("#"):
        line = line[1:].strip()
    return line


def marker(line: str, name: str) -> Optional[Tuple[str, ...]]:
    fields = payload(line).split()
    if fields and fields[0] == name:
        return tuple(fields[1:])
    return None


def same_frame(begin: Tuple[str, ...], end: Tuple[str, ...]) -> bool:
    # Empty end payload is permitted, but when identifiers are emitted they
    # must agree. This accepts either "step write_index" or raw numeric forms.
    return not end or begin == end


@dataclass
class Frame:
    begin: Tuple[str, ...]
    lines: List[str]


def split_frames(path: pathlib.Path) -> List[Frame]:
    frames: List[Frame] = []
    active_begin: Optional[Tuple[str, ...]] = None
    active_lines: List[str] = []
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        begin = marker(line, "snapshot_begin")
        end = marker(line, "snapshot_end")
        if begin is not None:
            if active_begin is not None:
                raise HistoryError(f"line {lineno}: nested snapshot_begin")
            active_begin, active_lines = begin, []
        elif end is not None:
            if active_begin is None:
                raise HistoryError(f"line {lineno}: snapshot_end without begin")
            if not same_frame(active_begin, end):
                raise HistoryError(
                    f"line {lineno}: frame identifiers differ: {active_begin!r} != {end!r}"
                )
            frames.append(Frame(active_begin, active_lines))
            active_begin, active_lines = None, []
        elif active_begin is not None:
            active_lines.append(line)
        elif payload(line):
            raise HistoryError(f"line {lineno}: content outside a snapshot frame")
    if active_begin is not None:
        raise HistoryError("truncated final snapshot (missing snapshot_end)")
    if not frames:
        raise HistoryError("no framed snapshots found")
    return frames


REQUIRED = {
    "format", "snapshot_mode", "dim", "energy_unit", "cv_unit",
    "axis_estimator", "periodic", "period", "nkernels",
}


def metadata(frame: Frame) -> dict[str, List[str]]:
    result: dict[str, List[str]] = {}
    for raw in frame.lines:
        fields = payload(raw).split()
        if fields and fields[0] in REQUIRED:
            result[fields[0]] = fields[1:]
    return result


def validate_frame(frame: Frame, ordinal: int) -> None:
    meta = metadata(frame)
    missing = sorted(REQUIRED - meta.keys())
    if missing:
        raise HistoryError(f"frame {ordinal}: missing metadata: {', '.join(missing)}")
    try:
        dim = int(meta["dim"][0])
        nkernels = int(meta["nkernels"][0])
    except (IndexError, ValueError) as exc:
        raise HistoryError(f"frame {ordinal}: invalid dim/nkernels") from exc
    if dim <= 0 or nkernels < 0:
        raise HistoryError(f"frame {ordinal}: non-positive dim or negative nkernels")
    for key in ("cv_unit", "axis_estimator", "periodic", "period"):
        if len(meta[key]) != dim:
            raise HistoryError(f"frame {ordinal}: {key} has {len(meta[key])} values, expected {dim}")

    rows = []
    saw_nkernels = False
    for raw in frame.lines:
        text = payload(raw)
        if not text:
            continue
        fields = text.split()
        if fields[0] == "nkernels":
            saw_nkernels = True
            continue
        if not saw_nkernels:
            continue
        try:
            row = [float(value) for value in fields]
        except ValueError:
            continue
        if len(row) != 1 + 3 * dim:
            raise HistoryError(
                f"frame {ordinal}: kernel row has {len(row)} columns, expected {1 + 3 * dim}"
            )
        if not all(math.isfinite(value) for value in row):
            raise HistoryError(f"frame {ordinal}: non-finite kernel value")
        if not (row[0] > 0.0):
            raise HistoryError(f"frame {ordinal}: non-positive kernel weight")
        if not all(value > 0.0 for value in row[1 + 2 * dim :]):
            raise HistoryError(f"frame {ordinal}: non-positive kernel sigma")
        rows.append(row)
    if len(rows) != nkernels:
        raise HistoryError(
            f"frame {ordinal}: nkernels={nkernels}, but found {len(rows)} rows"
        )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("history", type=pathlib.Path)
    args = parser.parse_args()
    try:
        frames = split_frames(args.history)
        for index, frame in enumerate(frames, 1):
            validate_frame(frame, index)
    except (OSError, HistoryError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1
    print(f"PASS: {args.history}: {len(frames)} complete snapshot(s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
