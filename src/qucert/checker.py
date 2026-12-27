"""The top-level procedure (spec sections 2, 10, 12), in the recommended order:
parse; version; structure; hashes; circuits and angles; ring order; claim."""

from __future__ import annotations

import hashlib
import json
import os
import re

from . import jsonio
from .claims import Context, verify
from .errors import INVALID, UNSUPPORTED, VALID, CheckFailure, Invalid, Limits, Result, Unsupported, malformed
from .gates import check_members, parse_circuit, ring_order, shift_bound
from .num import sha256_string, small_int

_VERSION = re.compile(r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)")
_NAME = re.compile(r"[a-z][a-z0-9_]{0,31}")
_REQUIRED = ("qucert_version", "angle_rule", "ring_order", "circuits", "claim", "evidence", "sha256")
_OPTIONAL = ("generator", "context")
NOTE = ("Checked: the claim about the gate lists in the certificate. Not checked: that those gate "
        "lists are a faithful lowering of any source circuit.")  # fmt: skip


def _without(obj: dict, *keys: str) -> dict:
    return {k: v for k, v in obj.items() if k not in keys}


def _run(data: bytes, sources: dict, limits: Limits, report: dict) -> None:
    if len(data) > limits.max_file_bytes:
        raise Unsupported("resource_limit", "certificate file too large")
    cert = jsonio.parse(data)
    if not isinstance(cert, dict):
        raise malformed("a certificate is a JSON object")

    # Version (section 12), before anything a later version might have changed.
    version = cert.get("qucert_version")
    if not isinstance(version, str) or not _VERSION.fullmatch(version):
        raise malformed("qucert_version must be a string '<major>.<minor>'")
    report["qucert_version"] = version
    if version.split(".")[0] != "1":
        raise Unsupported("version", f"certificate major version {version.split('.')[0][:20]} is not 1")

    # Top-level structure (section 2).
    check_members(cert, "certificate", _REQUIRED, _OPTIONAL)
    if "generator" in cert:
        generator = cert["generator"]
        if not isinstance(generator, dict) or not all(
            isinstance(generator.get(key), str) for key in ("name", "version")
        ):
            raise malformed("generator must be an object with strings 'name' and 'version'")
    if "context" in cert and not isinstance(cert["context"], dict):
        raise malformed("context must be an object")
    circuits_raw = cert["circuits"]
    if not isinstance(circuits_raw, dict) or not 1 <= len(circuits_raw) <= 2:
        raise malformed("circuits must be an object with one or two members")
    for name, raw in circuits_raw.items():
        if not _NAME.fullmatch(name):
            raise malformed("circuit names must match [a-z][a-z0-9_]{0,31}")
        if not isinstance(raw, dict):
            raise malformed(f"circuits.{name} must be an object")

    # Hashes (section 2): top level over everything else, each circuit over gates + num_qubits.
    if sha256_string(cert["sha256"], "sha256") != jsonio.sha256_hex(_without(cert, "sha256")):
        raise Invalid("hash_mismatch", "top-level sha256 differs from the recomputed hash")
    report["circuits"] = {}
    for name, raw in circuits_raw.items():
        for key in ("sha256", "gates", "num_qubits"):
            if key not in raw:
                raise malformed(f"circuits.{name}: missing member {key!r}")
        claimed = sha256_string(raw["sha256"], f"circuits.{name}.sha256")
        if claimed != jsonio.sha256_hex({"gates": raw["gates"], "num_qubits": raw["num_qubits"]}):
            raise Invalid("hash_mismatch", f"circuits.{name}.sha256 differs from the recomputed hash")
        report["circuits"][name] = {"sha256": claimed, "source_compared": False}

    # Angle rule header (sections 2 and 5).
    rule = cert["angle_rule"]
    if not isinstance(rule, dict) or not isinstance(rule.get("name"), str):
        raise malformed("angle_rule must be an object with a string member 'name'")
    if rule["name"] != "ulp8-grid20":
        raise Unsupported("angle_rule_name", f"unknown angle rule {rule['name'][:40]!r}")
    check_members(rule, "angle_rule", ("name", "max_k"))
    max_k = small_int(rule["max_k"], 0, 24, "angle_rule.max_k")
    report["max_k"] = max_k

    # Circuits (section 4), sources, angles (section 5).
    circuits = {name: parse_circuit(raw, f"circuits.{name}", limits.max_gates)
                for name, raw in circuits_raw.items()}  # fmt: skip
    for name, content in sources.items():
        source = circuits[name].source if name in circuits else None
        if source is None:
            raise Invalid("source_mismatch", f"no circuit {name[:40]!r} with a 'source' member to compare")
        if len(content) != source["size"] or hashlib.sha256(content).hexdigest() != source["sha256"]:
            raise Invalid("source_mismatch", f"source of circuit {name!r}: hash or size differs")
        report["circuits"][name]["source_compared"] = True
    deltas, float_angles = {}, 0
    for name, circuit in circuits.items():
        deltas[name], count = shift_bound(circuit, max_k)
        float_angles += count
    report["float_angles"] = float_angles

    # Ring order (section 6).
    declared = cert["ring_order"]
    if isinstance(declared, bool) or not isinstance(declared, int):
        raise malformed("ring_order must be an integer")
    N = ring_order(circuits.values())
    if declared != N:
        raise Invalid("ring_order", f"ring_order must be the derived order {N}")
    report["ring_order"] = N

    # Claim (sections 8 and 9).
    ctx = Context(circuits, N, deltas, limits)
    proven = verify(cert["claim"], cert["evidence"], ctx, report)
    report["work"] = ctx.work  # section 11: the work charged; W itself whenever the check is valid
    if not proven:
        raise Invalid("not_proven", "the test for the claimed verdict does not hold")


def check_bytes(data: bytes, *, sources: dict | None = None, limits: Limits | None = None) -> Result:
    """Check a certificate given as the bytes of its JSON file.

    `sources` maps circuit names to the bytes of their source files, to be
    compared with the circuits' `source` members.  Never raises for bad input.
    """
    report: dict = {"note": NOTE}
    try:
        _run(bytes(data), dict(sources or {}), limits or Limits(), report)
        return Result(VALID, None, "the claim is proven for the circuits in the certificate", report)
    except CheckFailure as failure:
        return Result(failure.status, failure.code, failure.message, report)
    except (Exception, RecursionError, MemoryError) as exc:  # section 10: never 'valid'
        return Result(UNSUPPORTED, "internal_error", f"internal error: {type(exc).__name__}", report)


def check(certificate, *, sources: dict | None = None, limits: Limits | None = None) -> Result:
    """Check a certificate: a parsed JSON object (dict), the bytes of a file,
    or a path (str / os.PathLike) to one.  Raises OSError if a path cannot be read."""
    if isinstance(certificate, (bytes, bytearray)):
        return check_bytes(bytes(certificate), sources=sources, limits=limits)
    if isinstance(certificate, (str, os.PathLike)):
        cap = (limits or Limits()).max_file_bytes
        with open(certificate, "rb") as handle:
            return check_bytes(handle.read(cap + 1), sources=sources, limits=limits)
    # A Python object goes through the same strict parser as a file.
    try:
        data = json.dumps(certificate, ensure_ascii=False, allow_nan=False).encode("utf-8")
    except (TypeError, ValueError, RecursionError, UnicodeEncodeError):
        return Result(INVALID, "malformed", "the object is not strict JSON", {"note": NOTE})
    return check_bytes(data, sources=sources, limits=limits)
