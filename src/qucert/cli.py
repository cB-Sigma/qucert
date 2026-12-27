"""Command line: qucert check [--json] [--source NAME=PATH] [--max-work N] FILE...

Exit codes (spec section 10): 0 valid, 1 invalid, 2 unsupported, 3 the checker
could not run (unreadable file, bad usage).  With several files the exit code
is the worst one: 3, then 1, then 2, then 0.
"""

from __future__ import annotations

import argparse
import json
import sys

from . import __version__
from .checker import check_bytes
from .errors import Limits

_SEVERITY = {0: 0, 2: 1, 1: 2, 3: 3}


class _Parser(argparse.ArgumentParser):
    def error(self, message):  # usage errors are "could not run"
        self.print_usage(sys.stderr)
        self.exit(3, f"{self.prog}: error: {message}\n")


def _read(path: str, cap: int) -> bytes:
    if path == "-":
        return sys.stdin.buffer.read(cap + 1)
    with open(path, "rb") as handle:
        return handle.read(cap + 1)


def main(argv: list | None = None) -> int:
    parser = _Parser(prog="qucert", description="Independent checker for qassert proof certificates.")
    parser.add_argument("--version", action="version", version=f"qucert {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    cmd = commands.add_parser("check", help="check certificate files")
    cmd.add_argument("files", nargs="+", metavar="FILE", help="certificate file, or - for standard input")
    cmd.add_argument("--json", action="store_true", help="print one JSON report per line")
    cmd.add_argument("--source", action="append", default=[], metavar="NAME=PATH",
                     help="compare the source file of circuit NAME (hash and size)")  # fmt: skip
    cmd.add_argument("--max-work", type=int, default=Limits().work_budget, metavar="N",
                     help="work budget in ring-coefficient operations (default 2^32)")  # fmt: skip
    args = parser.parse_args(argv)

    limits = Limits(work_budget=args.max_work)
    worst = 0
    try:
        sources = {}
        for item in args.source:
            name, sep, path = item.partition("=")
            if not sep:
                parser.error("--source takes NAME=PATH")
            with open(path, "rb") as handle:
                sources[name] = handle.read()
    except OSError as exc:
        print(f"qucert: {exc}", file=sys.stderr)
        return 3
    for path in args.files:
        try:
            data = _read(path, limits.max_file_bytes)
        except OSError as exc:
            print(f"qucert: {exc}", file=sys.stderr)
            worst = 3
            continue
        result = check_bytes(data, sources=sources, limits=limits)
        if _SEVERITY[result.exit_code] > _SEVERITY[worst]:
            worst = result.exit_code
        if args.json:
            print(json.dumps({"file": path, **result.to_json()}))
        elif result.ok:
            print(f"{path}: valid")
        else:
            print(f"{path}: {result.status} ({result.reason}): {result.message}")
    return worst
