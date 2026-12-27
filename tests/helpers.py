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


# -- version 1.1 -----------------------------------------------------------------

EXAMPLES11 = EXAMPLES / "v1.1"


def rad(x, with_f=True) -> dict:
    """An angle in radians (16.3): the double x as the rational it is."""
    angle = {"rad": rat(Fraction(x))}
    if with_f and isinstance(x, float):
        angle["f"] = f64(x)
    return angle


def g11(name, *q, c=None, a=None) -> dict:
    """Like g, but angles may be {"rad": ...} objects."""
    gate = {"g": name, "q": list(q)}
    if c:
        gate["c"] = [list(item) for item in c]
    if a:
        gate["a"] = [item if isinstance(item, dict) else list(item) for item in a]
    return gate


def features(cert: dict) -> list:
    used = set()
    for circuit in cert["circuits"].values():
        if circuit["num_qubits"] > 64:
            used.add("wide")
        if "text" in circuit.get("source", {}):
            used.add("source-text")
        if any(isinstance(angle, dict) for gate in circuit["gates"] for angle in gate.get("a", [])):
            used.add("rational-angles")
    return sorted(used)


HALF_ANGLE = {"rz": [0], "rx": [0], "ry": [0], "rzz": [0], "r": [0], "u": [0]}


def derived_ring_order(cert: dict) -> int:
    """Section 6, computed here independently: max(8, 2^(k+1) full, 2^(k+2) half) over angles with m != 0."""
    order = 8
    for circuit in cert["circuits"].values():
        for gate in circuit["gates"]:
            for i, angle in enumerate(gate.get("a", [])):
                if (isinstance(angle, list) and len(angle) >= 2 and all(type(v) is int for v in angle[:2])
                        and angle[0] != 0 and 0 <= angle[1] <= 24):
                    order = max(order, 2 ** (angle[1] + (2 if i in HALF_ANGLE.get(gate["g"], []) else 1)))
    return order


def v11(cert: dict, requires=None) -> dict:
    """Turn a certificate into a 1.1 file: version, `requires` (derived unless given), ring order, hashes."""
    cert["qucert_version"] = "1.1"
    cert["ring_order"] = derived_ring_order(cert)
    cert["requires"] = features(cert) if requires is None else requires
    return seal(cert)


def equiv11(a, b, verdict, evidence, **kw) -> dict:
    return v11(equiv(a, b, verdict, evidence, **kw))


def state11(circuit, target, verdict, evidence, **kw) -> dict:
    cert = state(circuit, target, verdict, **kw)
    cert["evidence"] = evidence
    return v11(cert)


def source(text: str) -> dict:
    data = text.encode("utf-8")
    return {"format": "qasm2-flat", "sha256": hashlib.sha256(data).hexdigest(), "size": len(data), "text": text}


def load11(name: str) -> dict:
    return json.loads((EXAMPLES11 / name).read_text())


# -- version 1.2 -----------------------------------------------------------------

EXAMPLES12 = EXAMPLES / "v1.2"


def v12(cert: dict, requires=None) -> dict:
    """Turn a certificate into a 1.2 file: version, `requires` (derived, with zx-rewrite for that
    evidence, unless given), ring order, hashes."""
    cert["qucert_version"] = "1.2"
    cert["ring_order"] = derived_ring_order(cert)
    if requires is None:
        requires = features(cert)
        if isinstance(cert.get("evidence"), dict) and cert["evidence"].get("type") == "zx-rewrite":
            requires = sorted(requires + ["zx-rewrite"])
    cert["requires"] = requires
    return seal(cert)


def zx_cert(a, b, steps, **kw) -> dict:
    """An equivalence pass up to a global phase with evidence zx-rewrite, as a 1.2 file."""
    return v12(equiv(a, b, "pass", {"type": "zx-rewrite", "steps": steps}, **kw))


def load12(name: str) -> dict:
    return json.loads((EXAMPLES12 / name).read_text())


# -- version 1.3 -----------------------------------------------------------------

EXAMPLES13 = EXAMPLES / "v1.3"


def has_pp(cert: dict) -> bool:
    evidence = cert.get("evidence")
    return (isinstance(evidence, dict) and evidence.get("type") == "zx-rewrite" and isinstance(evidence.get("steps"), list)
            and any(isinstance(s, list) and s and s[0] == "pp" for s in evidence["steps"]))  # fmt: skip


def v13(cert: dict, requires=None, version="1.3") -> dict:
    """Turn a certificate into a 1.3 file: version, `requires` (derived, with zx-rewrite for that evidence
    and zx-pp for a step named pp, unless given), ring order, hashes."""
    cert["qucert_version"] = version
    cert["ring_order"] = derived_ring_order(cert)
    if requires is None:
        requires = features(cert)
        if isinstance(cert.get("evidence"), dict) and cert["evidence"].get("type") == "zx-rewrite":
            requires.append("zx-rewrite")
        if has_pp(cert):
            requires.append("zx-pp")
        requires = sorted(requires)
    cert["requires"] = requires
    return seal(cert)


def zx13_cert(a, b, steps, **kw) -> dict:
    """An equivalence pass up to a global phase with evidence zx-rewrite, as a 1.3 file."""
    return v13(equiv(a, b, "pass", {"type": "zx-rewrite", "steps": steps}, **kw))


def load13(name: str) -> dict:
    return json.loads((EXAMPLES13 / name).read_text())
