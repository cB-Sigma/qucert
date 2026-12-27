"""Test helpers: build certificates by hand.

Hashes use the json.dumps formula quoted in the specification, not qucert's
own canonical writer, so the two are cross-checked by every test.
"""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

EXAMPLES = Path(__file__).parent / "data" / "examples"
ATOL = [3022314549036573, "302231454903657293676544"]  # 1e-8 as a double


def digest(value) -> str:
    text = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def seal(cert: dict) -> dict:
    """Recompute every hash of a certificate in place."""
    circuits = cert.get("circuits")
    for circuit in circuits.values() if isinstance(circuits, dict) else ():
        if isinstance(circuit, dict) and "gates" in circuit and "num_qubits" in circuit:
            circuit["sha256"] = digest({"gates": circuit["gates"], "num_qubits": circuit["num_qubits"]})
    cert.pop("sha256", None)
    cert["sha256"] = digest(cert)
    return cert


def g(name, *q, c=None, a=None) -> dict:
    gate = {"g": name, "q": list(q)}
    if c:
        gate["c"] = [list(item) for item in c]
    if a:
        gate["a"] = [list(item) for item in a]
    return gate


def circ(n, *gates) -> dict:
    return {"num_qubits": n, "gates": list(gates), "sha256": ""}


def integer(v: int):
    return v if abs(v) < 2**53 else str(v)


def rat(value) -> list:
    q = Fraction(value)
    return [integer(q.numerator), integer(q.denominator)]


def f64(x: float) -> str:
    return struct.pack(">d", x).hex()


def cert(circuits: dict, claim: dict, evidence: dict, ring_order=8, max_k=10, **extra) -> dict:
    return seal({
        "qucert_version": "1.0",
        "angle_rule": {"name": "ulp8-grid20", "max_k": max_k},
        "ring_order": ring_order,
        "circuits": circuits,
        "claim": claim,
        "evidence": evidence,
        **extra,
    })


def equiv(a, b, verdict, evidence, *, phase=True, compare="unitary", atol=ATOL, scope="interpreted",
          ring_order=8, **extra) -> dict:
    claim = {"type": "equivalence", "verdict": verdict, "scope": scope, "atol": atol, "a": "a", "b": "b",
             "compare": compare, "up_to_global_phase": phase}
    return cert({"a": a, "b": b}, claim, evidence, ring_order=ring_order, **extra)


def state(circuit, target, verdict, *, qubits, logical=None, phase=True, atol=ATOL, scope="interpreted",
          ring_order=8, target_circuit=None, **extra) -> dict:
    claim = {"type": "state", "verdict": verdict, "scope": scope, "atol": atol, "circuit": "circuit",
             "logical_qubits": circuit["num_qubits"] if logical is None else logical,
             "qubits": qubits, "up_to_global_phase": phase, "target": target}
    circuits = {"circuit": circuit}
    if target_circuit is not None:
        circuits["target"] = target_circuit
    return cert(circuits, claim, {"type": "recompute"}, ring_order=ring_order, **extra)


def vector(elements, exponent=0) -> dict:
    return {"kind": "vector", "amplitudes": {"exponent": exponent, "elements": elements}}


def load(name: str) -> dict:
    return json.loads((EXAMPLES / name).read_text())
