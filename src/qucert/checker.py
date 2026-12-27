"""The top-level procedure (spec sections 2, 10, 12, 16 and 29), in the order of sections 10 and 16.1:
parse; version, top-level member names and `requires`; structure; hashes; circuits and angles; ring
order; source texts; claim.

A file with qucert_version "1.0" is checked by the rules of part I alone (`v11` false below): it takes
exactly the path it took before version 1.1 existed.  A file with minor version 1 is checked by parts I
and II exactly as before version 1.2 existed; minor version 2 adds part III (`v12`) exactly as before
version 1.3 existed; minor version 3 or higher adds part IV (`v13`): the feature `zx-pp` and the rule
`pp` of evidence `zx-rewrite`."""

from __future__ import annotations

import hashlib
import json
import os
import re

from . import interval, jsonio, phasepoly, qasm, symbolic, tableau, zx
from .claims import EVIDENCE_MEMBERS, Context, verify
from .claims11 import parse_equivalence, parse_state
from .errors import INVALID, UNSUPPORTED, VALID, CheckFailure, Invalid, Limits, Result, Unsupported, malformed
from .gates import MAX_QUBITS, check_members, parse_circuit, ring_order, shift_bound
from .num import sha256_string, small_int

_VERSION = re.compile(r"(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)")
_NAME = re.compile(r"[a-z][a-z0-9_]{0,31}")
_REQUIRED = ("qucert_version", "angle_rule", "ring_order", "circuits", "claim", "evidence", "sha256")
_OPTIONAL = ("generator", "context")
FEATURES = ("rational-angles", "source-text", "wide")  # section 16.1
FEATURES_12 = FEATURES + ("zx-rewrite",)  # section 29.1, in byte order
FEATURES_13 = FEATURES + ("zx-pp", "zx-rewrite")  # section 39.1, in byte order
# Section 16.2: evidence type -> (verifier of a state claim or None, verifier of an equivalence).
EVIDENCE_11 = {
    "interval": (interval.verify_state, interval.verify_equivalence),
    "symbolic": (None, symbolic.verify_equivalence),
    "stabilizer-tableau": (tableau.verify_state, tableau.verify_equivalence),
    "phase-polynomial": (None, phasepoly.verify_equivalence),
}
WIDE_EVIDENCE = ("stabilizer-tableau", "phase-polynomial")  # 16.4
NOTE = ("Checked: the claim about the gate lists in the certificate. Not checked: that those gate "
        "lists are a faithful lowering of any source circuit.")  # fmt: skip
NOTE_TEXT = ("Checked: the claim about the gate lists in the certificate, and for the circuits marked "
             "source_text_checked that the gate list is the lowering of the embedded program text (spec "
             "section 22). Not checked: that the text is the program the user means, or the lowering of "
             "any other source.")  # fmt: skip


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

    # A 1.0 file is checked by part I alone; minor version 1 by parts I and II (section 16.1); minor
    # version 2 by parts I, II and III (section 29.1); minor version 3 or higher by parts I to IV (39.1).
    minor = int(version.split(".")[1])
    v11, v12, v13 = minor >= 1, minor >= 2, minor >= 3
    known = FEATURES_13 if v13 else FEATURES_12 if v12 else FEATURES

    # Top-level structure (section 2).  In a 1.1 file the member names and `requires` come before
    # anything else is validated, and an unknown one is 'unsupported' (16.1, order of checks).
    features: tuple = ()
    if v11:
        for key in cert:
            if key not in _REQUIRED and key not in _OPTIONAL and key != "requires":
                raise Unsupported("unknown_member", f"certificate: unknown member {key[:40]!r}")
        requires = cert.get("requires")
        if isinstance(requires, list):
            for name in requires:
                if isinstance(name, str) and name not in known:
                    raise Unsupported("feature", f"unknown feature {name[:40]!r} in requires")
        check_members(cert, "certificate", _REQUIRED + ("requires",), _OPTIONAL)
        if (not isinstance(requires, list) or not all(isinstance(name, str) for name in requires)
                or any(x >= y for x, y in zip(requires, requires[1:]))):  # fmt: skip
            raise malformed("requires must be a sorted list of feature names without repeats")
        features = tuple(requires)
        report["requires"] = list(features)
    else:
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
    circuits = {name: parse_circuit(raw, f"circuits.{name}", limits.max_gates, v11)
                for name, raw in circuits_raw.items()}  # fmt: skip
    if v11:  # 16.1: requires is exactly the set of features the file uses
        zx_evidence = isinstance(cert["evidence"], dict) and cert["evidence"].get("type") == "zx-rewrite"
        used = {
            "rational-angles": any(c.has_rad for c in circuits.values()),
            "source-text": any(c.source is not None and "text" in c.source for c in circuits.values()),
            "wide": any(c.num_qubits > MAX_QUBITS for c in circuits.values()),
            # 39.1: a step named pp, decided on the JSON value alone (a name a file below minor 3 cannot list)
            "zx-pp": v13 and zx_evidence and _has_pp_step(cert["evidence"].get("steps")),
            # 29.1: evidence of type zx-rewrite (a name a minor-1 file cannot list: see above)
            "zx-rewrite": v12 and zx_evidence,
        }
        if features != tuple(name for name in known if used[name]):
            raise malformed("requires must list exactly the features the file uses")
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

    # Source texts (section 22): hash and size, the lowering, and that it is exactly the circuit.
    for name, circuit in circuits.items():
        if circuit.source is not None and "text" in circuit.source:
            _check_text(name, circuit, circuits_raw[name]["gates"], max_k, limits)
            report["circuits"][name]["source_text_checked"] = True
            report["note"] = NOTE_TEXT

    # Claim (sections 8 and 9; sections 16.2 and 18 to 21 for the evidence of version 1.1; 33 for 1.2).
    ctx = Context(circuits, N, deltas, limits)
    try:
        proven = _verify(cert["claim"], cert["evidence"], ctx, report, v11, v12, v13, features)
    finally:
        report["work"] = ctx.work  # sections 11, 23: the work charged; W itself whenever the check is valid
    if proven is None:  # section 17
        raise Unsupported("undecided", "the approximate test neither proved nor refuted the claim")
    if not proven:
        raise Invalid("not_proven", "the test for the claimed verdict does not hold")


def _check_text(name: str, circuit, raw_gates: list, max_k: int, limits: Limits) -> None:
    """Section 22, steps 1 to 3 for one circuit with a source text."""
    source = circuit.source
    try:
        data = source["text"].encode("utf-8")
    except UnicodeEncodeError:
        raise malformed(f"circuits.{name}.source.text is not valid Unicode") from None
    if len(data) != source["size"] or hashlib.sha256(data).hexdigest() != source["sha256"]:
        raise Invalid("source_mismatch", f"source of circuit {name!r}: hash or size differs from the text")
    num_qubits, gates = qasm.lower(source["text"], max_k, len(raw_gates))
    if num_qubits != circuit.num_qubits or len(gates) != len(raw_gates) or any(
            jsonio.canonical(mine) != jsonio.canonical(theirs) for mine, theirs in zip(gates, raw_gates)):  # fmt: skip
        raise Invalid("source_mismatch", f"circuit {name!r} is not the lowering of its source text")


def _has_pp_step(steps) -> bool:
    """39.1, feature zx-pp: `steps` is a JSON array, and some element of it is a non-empty JSON array
    whose first element is the string "pp".  Nothing else of the evidence is looked at."""
    return isinstance(steps, list) and any(
        isinstance(step, list) and step and isinstance(step[0], str) and step[0] == "pp" for step in steps
    )


def _verify(claim, evidence, ctx: Context, report: dict, v11: bool, v12: bool, v13: bool, features: tuple):
    """True: proven.  False: not proven / refuted.  None: undecided (section 17)."""
    kind = evidence.get("type") if isinstance(evidence, dict) else None
    if v12 and kind == "zx-rewrite":
        return _verify_zx(claim, evidence, ctx, report, v13)
    if not v11 or not isinstance(kind, str) or kind not in EVIDENCE_11:
        # 16.2: a 1.0 evidence type in a file that has an angle in radians or a wide circuit is malformed.
        if isinstance(kind, str) and kind in EVIDENCE_MEMBERS and ("rational-angles" in features or "wide" in features):
            raise malformed("evidence of version 1.0 with an angle in radians or a wide circuit")
        return verify(claim, evidence, ctx, report)
    report["evidence"] = kind
    if "wide" in features and kind not in WIDE_EVIDENCE:  # 16.4
        raise malformed(f"a wide circuit is not allowed with evidence {kind!r}")
    if not isinstance(claim, dict) or not isinstance(claim.get("type"), str):
        raise malformed("claim must be an object with a string member 'type'")
    if claim["type"] not in ("state", "equivalence"):
        raise Unsupported("claim_type", f"unknown claim type {claim['type'][:40]!r}")
    is_state = claim["type"] == "state"
    verifier = EVIDENCE_11[kind][0 if is_state else 1]
    if verifier is None:  # 16.2: a combination of claim and evidence that the table does not have
        raise malformed(f"evidence {kind!r} does not go with a {claim['type']} claim")
    parsed = (parse_state if is_state else parse_equivalence)(claim, ctx, report)
    return verifier(parsed, evidence, ctx, report)


def _verify_zx(claim, evidence, ctx: Context, report: dict, v13: bool) -> bool:
    """Section 33 (with section 41 for a file of minor version 3 or higher).  An unknown member of the evidence is decided first (16.1: unsupported before
    malformed), then the claim (point 1), then the rest in the order of section 33.  A wide circuit is
    allowed with this evidence (29.2)."""
    report["evidence"] = "zx-rewrite"
    zx.check_evidence_members(evidence)
    if not isinstance(claim, dict) or not isinstance(claim.get("type"), str):
        raise malformed("claim must be an object with a string member 'type'")
    if claim["type"] not in ("state", "equivalence"):
        raise Unsupported("claim_type", f"unknown claim type {claim['type'][:40]!r}")
    if claim["type"] == "state":  # 29.2
        raise malformed("evidence 'zx-rewrite' does not go with a state claim")
    return zx.verify_equivalence(parse_equivalence(claim, ctx, report), evidence, ctx, report, v13)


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
