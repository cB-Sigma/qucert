"""Tampering with 1.1 certificates: no change goes unnoticed without new hashes, and with new hashes
a changed certificate is valid only if the changed claim is true."""

import copy
import hashlib
import math
from fractions import Fraction

import pytest

import qucert
from helpers import EXAMPLES11, circ, equiv11, g, g11, load11, rad, rat, seal, source, state11
from test_tamper import at, leaves, variants

HAND = sorted(p.name for p in EXAMPLES11.glob("*.json"))
EMITTED = sorted(f"emitted/{p.name}" for p in (EXAMPLES11 / "emitted").glob("*.json"))
ALLOWED = {
    "valid": {None},
    "invalid": {"malformed", "hash_mismatch", "source_mismatch", "angle_rule", "ring_order", "not_proven", "gate_set",
                "symbol_relation", "source_profile"},
    "unsupported": {"version", "unknown_member", "unknown_gate", "claim_type", "evidence_type", "target_kind",
                    "angle_rule_name", "resource_limit", "feature", "undecided"},
}  # fmt: skip
QASM = 'OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[2];\nrx(0.3) q[0];\ncx q[0],q[1];\n'


def built() -> dict:
    """Small certificates of every 1.1 evidence type, on top of the examples: small enough for the
    float oracle, and with members the examples do not have (ancillas, controls, r and u gates)."""
    half = "3fd3333333333333"
    rx = {"g": "rx", "q": [0], "a": [{"rad": [5404319552844595, "18014398509481984"], "f": half}]}
    cx = g("x", 1, c=[(0, 1)])
    with_text = circ(2, rx, cx)
    with_text["source"] = source(QASM)
    target = circ(2, g("h", 0), g11("rz", 0, a=[rad(0.3)]), g("h", 0), cx)
    tc = {"kind": "circuit", "circuit": "target", "logical_qubits": 2}
    iv = {"type": "interval", "precision": 96}
    ghz = [g("h", 0), g("x", 1, c=[(0, 1)]), g("x", 2, c=[(1, 0)]), g("x", 2)]
    c1 = math.cos(0.15) ** 2
    return {
        "interval-state-circuit": state11(with_text, tc, "pass", iv, qubits=[0, 1], target_circuit=target, phase=False, scope="float"),
        "interval-state-reduced": state11(circ(2, rx, g("h", 1)), {"kind": "circuit", "circuit": "target", "logical_qubits": 1}, "pass",
                                          iv, qubits=[0], target_circuit=circ(1, rx)),
        "interval-state-probabilities": state11(circ(2, rx, g("x", 1), g("x", 1)), {"kind": "probabilities", "entries": [
            [0, rat(Fraction(c1).limit_denominator(1000))], [1, rat(1 - Fraction(c1).limit_denominator(1000))]]}, "pass", iv,
            qubits=[0], logical=1, atol=rat(Fraction(1, 100))),
        "interval-state-fail": state11(circ(1, rx), {"kind": "circuit", "circuit": "target", "logical_qubits": 1}, "fail", iv,
                                       qubits=[0], target_circuit=circ(1), atol=rat(Fraction(1, 10))),
        "interval-equiv-phase": equiv11(circ(2, g11("r", 0, a=[rad(0.4), [1, 2]]), g11("u", 1, a=[rad(0.1), [1, 1], rad(-0.2)], c=[(0, 0)])),
                                        circ(2, g11("r", 0, a=[rad(0.4), [1, 2]]), g11("u", 1, a=[rad(0.1), [1, 1], rad(-0.2)], c=[(0, 0)]),
                                             g11("gphase", a=[[1, 1]])),
                                        "pass", dict(iv, phase=[0, str(2**96)])),
        "interval-equiv-fail-strict": equiv11(circ(1, g("s", 0)), circ(1, g("t", 0)), "fail",
                                              dict(iv, witness={"x": 0, "y": 1, "s": 2}), phase=False, atol=rat(Fraction(1, 2))),
        "symbolic-measured": equiv11(circ(2, g("h", 0), g11("rzz", 0, 1, a=[rad(0.3)])), circ(2, g("h", 0), g11("p", 1, a=[rad(0.3)], c=[(0, 1)])),
                                     "pass", {"type": "symbolic", "symbols": [rat(Fraction(0.3) / 2)], "coefficients": [[1], [1]]},
                                     compare="measured"),
        "symbolic-two-symbols": equiv11(circ(1, g11("rz", 0, a=[rad(0.3)]), g11("p", 0, a=[rad(0.5)])),
                                        circ(1, g11("p", 0, a=[rad(0.5)]), g11("rz", 0, a=[rad(0.3)])), "pass",
                                        {"type": "symbolic", "symbols": [rat(Fraction(0.15)), rat(Fraction(0.25))],
                                         "coefficients": [[1, 0], [0, 1], [0, 1], [1, 0]]}, phase=False, atol=rat(0)),
        "tableau-state-circuit": state11(circ(4, *ghz, g("h", 3), g("h", 3)), {"kind": "circuit", "circuit": "target", "logical_qubits": 2},
                                         "fail", {"type": "stabilizer-tableau"}, qubits=[2, 0], logical=3,
                                         target_circuit=circ(2, g("x", 0)), atol=rat(Fraction(1, 4))),
        "tableau-state-probabilities": state11(circ(3, *ghz), {"kind": "probabilities", "entries": [[0, [1, 2]], [7, [1, 2]]]}, "pass",
                                               {"type": "stabilizer-tableau"}, qubits=[0, 1, 2]),
        "tableau-measured": equiv11(circ(2, g("h", 0), g("x", 1, c=[(0, 1)])), circ(2, g("h", 0), g("x", 1, c=[(0, 1)]), g("s", 1), g("z", 0, c=[(1, 1)])),
                                    "pass", {"type": "stabilizer-tableau"}, compare="measured"),
        "phasepoly-witness-strict": equiv11(circ(2, g11("rz", 0, a=[rad(0.3)]), g("x", 1, c=[(0, 1)])),
                                            circ(2, g11("p", 0, a=[rad(0.3)]), g("x", 1, c=[(0, 1)])), "fail",
                                            {"type": "phase-polynomial", "witness": {"x": 2, "y": 2}}, phase=False, atol=rat(Fraction(1, 10))),
        "phasepoly-measured": equiv11(circ(3, g("x", 2, c=[(0, 1)]), g("t", 2), g("swap", 0, 1)), circ(3, g("x", 2, c=[(0, 1)]), g("swap", 0, 1)),
                                      "pass", {"type": "phase-polynomial"}, compare="measured"),
    }  # fmt: skip


BUILT = built()
CASES = [(name, None) for name in HAND + EMITTED] + [(name, cert) for name, cert in BUILT.items()]


def get(name, cert):
    return copy.deepcopy(cert) if cert is not None else load11(name)


def reseal(cert):
    """New hashes everywhere, also for a source text."""
    circuits = cert.get("circuits")
    for circuit in circuits.values() if isinstance(circuits, dict) else ():
        src = circuit.get("source") if isinstance(circuit, dict) else None
        if isinstance(src, dict) and isinstance(src.get("text"), str):
            try:
                data = src["text"].encode()
            except UnicodeEncodeError:
                continue
            if "sha256" in src and "size" in src:
                src["sha256"], src["size"] = hashlib.sha256(data).hexdigest(), len(data)
    return seal(cert)


def some_variants(cert, cap):
    """Evenly spaced variants, about `cap` of them at most (the larger emitted examples have thousands)."""
    stride = max(1, 9 * sum(1 for _ in leaves(cert)) // cap)
    for i, variant in enumerate(variants(cert)):
        if i % stride == 0:
            yield variant


def test_the_built_certificates_are_valid():
    for name, cert in BUILT.items():
        result = qucert.check(cert)
        assert result.ok, (name, result.reason, result.message)
    assert {cert["evidence"]["type"] for cert in BUILT.values()} == {"interval", "symbolic", "stabilizer-tableau", "phase-polynomial"}


@pytest.mark.parametrize("name,cert", CASES, ids=[c[0] for c in CASES])
def test_any_change_without_new_hashes_is_rejected(name, cert):
    count = 0
    for path, new, changed in some_variants(get(name, cert), 600):
        result = qucert.check(changed)
        assert result.status in ("invalid", "unsupported"), (path, new)
        assert result.reason in ALLOWED[result.status], (path, new, result.reason)
        count += 1
    assert count > 200


def small(cert) -> bool:
    return all(c["num_qubits"] <= 6 for c in cert["circuits"].values())


# Members whose value is not part of what is claimed.
FREE = ("context", "generator")


@pytest.mark.parametrize("name,cert", CASES, ids=[c[0] for c in CASES])
def test_changes_with_new_hashes_are_valid_only_if_true(name, cert):
    """Every leaf mutated, every member deleted, added or retyped, hashes recomputed.  The result is
    never a crash, and `valid` only when the float oracle confirms the changed claim (small circuits)
    or when the change is to a member that cannot change the truth of the claim (wide circuits)."""
    oracle = pytest.importorskip("oracle") if pytest.importorskip("numpy") else None
    original = get(name, cert)
    valid = 0
    for path, new, changed in some_variants(original, 1000):
        result = qucert.check(reseal(changed))
        assert result.reason in ALLOWED[result.status], (path, new, result.status, result.reason, result.message)
        top = path[0] if path else None
        if top == "context" and (len(path) > 1 or new == "<added>"):
            assert result.status == "valid", (path, new)  # context is free-form
        if new == "<added>" and isinstance(at(changed, path), dict) and top not in FREE and path != ("circuits",):
            assert (result.status, result.reason) == ("unsupported", "unknown_member"), path
        if path in (("claim", "verdict"), ("ring_order",), ("qucert_version",), ("requires",)):
            assert result.status != "valid", (path, new)
        if not result.ok:
            continue
        valid += 1
        if top in FREE or path[-1] in ("sha256", "size"):  # (hashes and sizes are recomputed by reseal)
            continue
        if small(changed):
            holds = oracle.claim_holds(changed)
            wanted = changed["claim"]["verdict"] == "pass"
            assert holds is None or holds == wanted, (path, new, holds)
        else:
            # Wide circuits (no oracle).  What can change without changing the truth of the claim:
            # the tolerance, the scope, max_k; the float next to an angle, or leaving it out; white space
            # and comments of a source text, its name, or dropping the source of a circuit; one more
            # idle wire (an ancilla that stays in |0>) of a state claim; a weaker reading of the phase,
            # or a stricter one where the evidence proves it (phase-polynomial computes the phase, and
            # circuits that differ up to a phase differ with it).  And in a GHZ chain, a cx controlled
            # by another qubit of the chain so far, or other qubits compared, give the same state.
            claim, ghz = changed["claim"], name.split("/")[-1].startswith("ghz")
            harmless = (
                path[:2] in (("claim", "atol"), ("claim", "scope"), ("angle_rule", "max_k"))
                or (path[-1] == "text" and isinstance(new, str))
                or path[-1] == "name"
                or (path[-1] == "source" and new == "<deleted>")
                or ("a" in path and (new == "<deleted>" or path[-1] in (2, "f")))
                or (path[-1] == "num_qubits" and claim["type"] == "state" and new == at(original, path) + 1)
                or (path == ("claim", "up_to_global_phase")
                    and (new is True or claim["verdict"] == "fail" or changed["evidence"]["type"] == "phase-polynomial"))
                or (ghz and len(path) == 7 and path[4:] == ("c", 0, 0) and 0 <= new < path[3])
                or (ghz and path[:2] == ("claim", "qubits"))
            )
            assert harmless, (path, new)
    assert valid >= 1


@pytest.mark.parametrize("name,cert", CASES, ids=[c[0] for c in CASES])
def test_flipped_verdict_is_never_valid(name, cert):
    """The opposite verdict, with every evidence the claim could take, is not valid."""
    original = get(name, cert)
    flipped = copy.deepcopy(original)
    claim = flipped["claim"]
    claim["verdict"] = "fail" if claim["verdict"] == "pass" else "pass"
    kind = flipped["evidence"]["type"]
    n = min(c["num_qubits"] for c in flipped["circuits"].values())
    candidates = [flipped["evidence"]]
    if claim["type"] == "equivalence" and kind == "interval":
        p = flipped["evidence"]["precision"]
        if claim["verdict"] == "fail":
            size = 2 ** min(n, 2)
            candidates = [{"type": kind, "precision": p, "witness": {"x": x, "y": y, "s": s}}
                          for x in range(size) for y in range(x, size) for s in ((0, 1, 2, 3) if x != y else (0,))]  # fmt: skip
        elif claim["up_to_global_phase"]:
            candidates = [{"type": kind, "precision": p, "phase": [str(round(math.cos(t) * 2**p)), str(round(math.sin(t) * 2**p))]}
                          for t in (0.1 * i for i in range(63))]  # fmt: skip
        else:
            candidates = [{"type": kind, "precision": p}]
    elif claim["type"] == "equivalence" and kind == "phase-polynomial":
        candidates = [{"type": kind}]
        if claim["verdict"] == "fail":
            pairs = [(x, x) for x in range(4)] if not claim["up_to_global_phase"] else [(0, 1), (0, 2), (1, 2), (0, 3)]
            candidates += [{"type": kind, "witness": {"x": x, "y": y}} for x, y in pairs if y < 2**n]
    for evidence in candidates:
        flipped["evidence"] = evidence
        result = qucert.check(seal(flipped))
        assert result.status != "valid", evidence
        assert result.reason in ("not_proven", "malformed", "undecided"), (evidence, result.reason)
