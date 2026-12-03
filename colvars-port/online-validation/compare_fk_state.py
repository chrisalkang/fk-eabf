#!/usr/bin/env python3
"""Compare FK bias blocks from two same-step Colvars state files exactly."""

from __future__ import annotations

import argparse
import hashlib
import pathlib
import re
import sys


def extract_fk_block(text: str) -> str:
    match = re.search(r"(?m)^[ \t]*fk[ \t]*\{", text)
    if match is None:
        raise ValueError("no top-level 'fk {' block found")
    opening = text.find("{", match.start())
    depth = 0
    state = "code"
    quote = ""
    index = opening
    while index < len(text):
        char = text[index]
        nxt = text[index + 1] if index + 1 < len(text) else ""
        if state == "code":
            if char == "#":
                state = "line_comment"
            elif char == "/" and nxt == "/":
                state = "line_comment"
                index += 1
            elif char in ('"', "'"):
                state, quote = "string", char
            elif char == "{":
                depth += 1
            elif char == "}":
                depth -= 1
                if depth == 0:
                    return text[match.start() : index + 1]
        elif state == "line_comment":
            if char == "\n":
                state = "code"
        elif state == "string":
            if char == "\\":
                index += 1
            elif char == quote:
                state = "code"
        index += 1
    raise ValueError("unterminated FK state block")


def tokens(block: str) -> list[str]:
    return re.findall(r"\{|\}|[^\s{}]+", block)


def digest(values: list[str]) -> str:
    return hashlib.sha256("\0".join(values).encode("utf-8")).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Compare complete FK blocks at the same MD step. Whitespace is "
            "ignored; every serialized value must match."
        )
    )
    parser.add_argument("reference", type=pathlib.Path)
    parser.add_argument("restarted", type=pathlib.Path)
    args = parser.parse_args()
    try:
        left = tokens(extract_fk_block(args.reference.read_text(encoding="utf-8")))
        right = tokens(extract_fk_block(args.restarted.read_text(encoding="utf-8")))
    except (OSError, ValueError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1
    if left != right:
        stop = min(len(left), len(right))
        index = next((i for i in range(stop) if left[i] != right[i]), stop)
        lval = left[index] if index < len(left) else "<end>"
        rval = right[index] if index < len(right) else "<end>"
        print(
            f"FAIL: FK state differs at token {index}: {lval!r} != {rval!r} "
            f"(lengths {len(left)} and {len(right)})",
            file=sys.stderr,
        )
        return 1
    print(f"PASS: exact FK state ({len(left)} tokens, sha256 {digest(left)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
