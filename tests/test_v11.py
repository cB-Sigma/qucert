"""Sections 16 and 17: the 1.1 file (version, requires, order of checks), angles in radians, wide
circuits, which evidence goes with which claim, and the examples of section 25."""

import copy
import json
import math
from fractions import Fraction

import pytest

import qucert
from helpers import ATOL, EXAMPLES, EXAMPLES11, circ, equiv, equiv11, f64, g, g11, load, load11, rad, rat, seal, state, state11, v11

F = Fraction
VALID = sorted(p.name for p in EXAMPLES11.glob("*.json")) + sorted(f"emitted/{p.name}" for p in (EXAMPLES11 / "emitted").glob("*.json"))
INVALID = {
    "cz-vs-cx-stabilizer-pass.json": "not_proven",
    "symbol-relation.json": "symbol_relation",
    "rz-interval-false-pass.json": "not_proven",
    "source-text-mismatch.json": "source_mismatch",
    "t-in-clifford.json": "gate_set",
}
PP, ST = {"type": "phase-polynomial"}, {"type": "stabilizer-tableau"}


def status(cert, **kw):
    result = qucert.check(cert, **kw)
    return result.status if result.ok else f"{result.status}:{result.reason}"


def test_example_set_is_complete():
    assert len(VALID) == 11 + 14
    assert {p.name for p in (EXAMPLES11 / "invalid").glob("*.json")} == set(INVALID)


@pytest.mark.parametrize("name", VALID)
def test_valid_examples(name):
    result = qucert.check(EXAMPLES11 / name)
    assert (result.status, result.reason) == ("valid", None), result.message
    assert result.report["qucert_version"] == "1.1"
    json.dumps(result.to_json())


@pytest.mark.parametrize("name,reason", sorted(INVALID.items()))
def test_invalid_examples(name, reason):
    result = qucert.check(EXAMPLES11 / "invalid" / name)
    assert (result.status, result.reason, result.exit_code) == ("invalid", reason, 1)
    assert reason in load11(f"invalid/{name}")["context"]["description"]


def test_examples_use_every_evidence_type_and_feature():
    seen, features = set(), set()
    for name in VALID:
        cert = load11(name)
        seen.add(cert["evidence"]["type"])
        features.update(cert["requires"])
    assert seen == {"interval", "symbolic", "stabilizer-tableau", "phase-polynomial", "recompute", "phase"}
    assert features == {"rational-angles", "source-text", "wide"}


def test_reports():
    report = qucert.check(EXAMPLES11 / "ghz100-probabilities-pass.json").report
    assert report["evidence"] == "stabilizer-tableau" and report["requires"] == ["wide"]
    assert report["work"] == (16 * 100 + 4 * 100) * 4 + 200 * 4 * 100 * 4 + (1 + 1 + 2 * 2 * 1)  # B + sel + Pq
    report = qucert.check(EXAMPLES11 / "rz-sum-interval-equiv-pass.json").report
    assert report["evidence"] == "interval" and report["precision"] == 128 and report["delta"] == "0"
    report = qucert.check(EXAMPLES11 / "hrzh-rx-symbolic-equiv-pass.json").report
    assert report["grid_points"] == 3 and report["grid_ring_order"] == 8
    report = qucert.check(EXAMPLES11 / "bell-source-text-pass.json").report
    assert report["circuits"]["circuit"]["source_text_checked"] is True and report["float_angles"] == 2


# -- 16.1 ---------------------------------------------------------------------------------


def base():
    return equiv11(circ(1, g("t", 0), g("t", 0)), circ(1, g("s", 0)), "pass", PP, phase=False)


def test_version_and_requires():
    cert = base()
    assert status(cert) == "valid" and cert["requires"] == []
    for requires, expect in (
        (None, "invalid:malformed"), ("wide", "invalid:malformed"), ({}, "invalid:malformed"), ([1], "invalid:malformed"),
        ([None], "invalid:malformed"), (["wide"], "invalid:malformed"), (["rational-angles"], "invalid:malformed"),
        (["source-text"], "invalid:malformed"), (["zx"], "unsupported:feature"), (["wide", "zx"], "unsupported:feature"),
        (["zx", 1], "unsupported:feature"), (["Wide"], "unsupported:feature"), ([""], "unsupported:feature"),
    ):  # fmt: skip
        c = copy.deepcopy(cert)
        c["requires"] = requires
        assert status(seal(c)) == expect, requires
    c = copy.deepcopy(cert)
    del c["requires"]
    assert status(seal(c)) == "invalid:malformed"  # required in a 1.1 file
    # sorted, without repeats, exactly the features used
    wide = equiv11(circ(65, g11("rz", 0, a=[rad(0.5)])), circ(65, g11("rz", 0, a=[rad(0.5)])), "pass", PP)
    assert status(wide) == "valid" and wide["requires"] == ["rational-angles", "wide"]
    for requires in (["wide", "rational-angles"], ["rational-angles", "rational-angles", "wide"], ["wide"], ["rational-angles"],
                     ["rational-angles", "source-text", "wide"], []):  # fmt: skip
        c = copy.deepcopy(wide)
        c["requires"] = requires
        assert status(seal(c)) == "invalid:malformed", requires
    # a later minor version is processed by the rules known here; another major is unsupported
    c = copy.deepcopy(cert)
    c["qucert_version"] = "1.2"
    assert status(seal(c)) == "valid"
    c["qucert_version"] = "2.0"
    assert status(seal(c)) == "unsupported:version"


def test_a_1_0_file_is_checked_as_before():
    """Part II changes nothing in a 1.0 file: what a 1.0 checker answers, a 1.1 checker answers."""
    old = load("bell-state-pass.json")
    old["requires"] = []
    assert status(seal(old)) == "unsupported:unknown_member"
    for evidence in (PP, ST, {"type": "interval", "precision": 128}, {"type": "symbolic", "symbols": [[1, 1]], "coefficients": []}):
        c = equiv(circ(1, g("s", 0)), circ(1, g("s", 0)), "pass", evidence)
        assert status(c) == "unsupported:evidence_type", evidence
    c = equiv(circ(1, g11("rz", 0, a=[rad(0.5)])), circ(1, g11("rz", 0, a=[rad(0.5)])), "pass", {"type": "phase", "power": 0})
    assert status(c) == "invalid:malformed"  # an angle object
    c = equiv(circ(65), circ(65), "pass", {"type": "phase", "power": 0})
    assert status(c) == "invalid:malformed"  # 65 wires
    probs = {"kind": "probabilities", "entries": [["0", [1, 1]]]}
    assert status(state(circ(1), probs, "pass", qubits=[0])) == "invalid:malformed"
    # every 1.0 example, re-issued as a 1.1 file with an empty requires, is still valid
    for path in sorted(EXAMPLES.glob("*.json")):
        cert = load(path.name)
        cert["qucert_version"] = "1.1"
        cert["requires"] = []
        assert status(seal(cert)) == "valid", path.name
        assert status(load(path.name)) == "valid"


def test_order_of_checks():
    """16.1: version, member names and requires first: 'unsupported' wins over what a later check
    would call malformed."""
    cert = base()
    cert["circuits"]["a"]["gates"][0]["q"] = ["bad"]
    cert["ring_order"] = "x"
    for edit, expect in ((lambda c: c.update(future=1), "unsupported:unknown_member"),
                         (lambda c: c.update(requires=["later"]), "unsupported:feature"),
                         (lambda c: c.update(qucert_version="3.1"), "unsupported:version"),
                         (lambda c: c.update(requires=["later"], sha256="0" * 64), "unsupported:feature"),
                         (lambda c: (c.update(requires=["later"]), c.pop("claim")), "unsupported:feature")):  # fmt: skip
        c = copy.deepcopy(cert)
        edit(c)
        assert status(c) == expect
    assert status(seal(copy.deepcopy(cert))) == "invalid:malformed"
    # hashes before the circuits; an unknown gate is 'unsupported' where a 1.0 file had it too
    c = base()
    c["circuits"]["a"]["gates"][0]["g"] = "ccz"
    assert status(c) == "invalid:hash_mismatch" and status(seal(c)) == "unsupported:unknown_gate"


# -- 16.2 ---------------------------------------------------------------------------------


def test_evidence_and_claim_combinations():
    a = circ(1, g("s", 0))
    half = {"kind": "probabilities", "entries": [[0, [1, 1]]]}
    m = "invalid:malformed"
    assert status(state11(a, half, "pass", PP, qubits=[0])) == m
    assert status(state11(a, half, "pass", {"type": "symbolic", "symbols": [[1, 1]], "coefficients": []}, qubits=[0])) == m
    assert status(equiv11(a, a, "fail", {"type": "symbolic", "symbols": [[1, 1]], "coefficients": []})) == m
    assert status(equiv11(a, a, "pass", {"type": "interval", "precision": 64, "phase": [str(2**64), 0]}, compare="measured")) == m
    assert status(equiv11(a, a, "pass", ST, phase=False)) == m
    assert status(equiv11(a, a, "pass", {"type": "zx-rewrite"})) == "unsupported:evidence_type"
    for evidence in (None, [], "interval", {"kind": "interval"}, {"type": 5}, {"type": ["interval"]}):
        assert status(equiv11(a, a, "pass", evidence)) == m, evidence
    c = equiv11(a, a, "pass", PP)
    c["claim"]["type"] = "trace"
    assert status(seal(c)) == "unsupported:claim_type"
    for bad in (None, [], {"verdict": "pass"}):
        c["claim"] = bad
        assert status(seal(c)) == m
    # 1.0 evidence in a 1.1 file: fine without radians and wide circuits, malformed with them
    plain = v11(equiv(a, a, "pass", {"type": "phase", "power": 0}))
    assert status(plain) == "valid"
    r = circ(1, g11("rz", 0, a=[rad(0.5)]))
    for evidence in ({"type": "phase", "power": 0}, {"type": "row_phases", "powers": [0, 0]}, {"type": "witness", "x": 0, "y": 0, "s": 0}):
        assert status(equiv11(r, r, "pass", evidence)) == m
    assert status(state11(r, half, "pass", {"type": "recompute"}, qubits=[0])) == m
    assert status(state11(circ(65), half, "pass", {"type": "recompute"}, qubits=[0])) == m
    # 16.4: a wide circuit only with the two wide evidence types
    for evidence in ({"type": "interval", "precision": 64}, {"type": "symbolic", "symbols": [[1, 1]], "coefficients": []}):
        assert status(equiv11(circ(65), circ(65), "pass", evidence)) == m
    assert status(equiv11(circ(65), circ(65), "pass", PP)) == "valid"
    assert status(equiv11(circ(65), circ(65), "pass", ST)) == "valid"
    assert status(equiv11(circ(16384), circ(16384), "pass", PP)) == "valid"
    assert status(equiv11(circ(16385), circ(16385), "pass", PP)) == m


# -- 16.3 ---------------------------------------------------------------------------------


def test_angles_in_radians():
    def one(angle):
        c = circ(1, {"g": "rz", "q": [0], "a": [angle]})
        return status(equiv11(c, copy.deepcopy(c), "pass", PP, phase=False))

    assert one({"rad": [3, 8]}) == "valid"
    assert one({"rad": [5404319552844595, "18014398509481984"], "f": "3fd3333333333333"}) == "valid"
    assert one({"rad": [0, 1], "f": f64(0.0)}) == "valid" and one({"rad": [0, 1], "f": f64(-0.0)}) == "valid"
    assert one({"rad": [-(2**32) + 1, 1]}) == "valid" and one({"rad": [2**33 - 1, 2]}) == "valid"
    # the denominator is a power of two, at most 2^1100
    assert one({"rad": [1, str(2**1100)]}) == "valid" and one({"rad": [str(2**1132 - 1), str(2**1100)]}) == "valid"
    for bad in ({"rad": [3, 10]}, {"rad": [1, 3]}, {"rad": [1, str(2**1101)]}, {"rad": [1, str(3 * 2**60)]}, {"rad": [1, str(2**1100 + 1)]}):
        assert one(bad) == "invalid:malformed", bad
    m = "invalid:malformed"
    for bad in ({"rad": [2**32, 1]}, {"rad": [-(2**32), 1]}, {"rad": [6, 16]}, {"rad": [3, -8]}, {"rad": 3}, {"rad": [3]},
                {"rad": ["3", 8]}, {"rad": [3, 8], "f": "3fd3333333333333"}, {"rad": [3, 8], "f": "3fd7ffffffffffff"}, {"rad": [3, 8], "f": 0.3}, {"rad": [3, 8], "f": "3FD3333333333333"},
                {"rad": [1, 2], "f": "7ff0000000000000"}, {"rad": [5404319552844595, "18014398509481984"], "f": "3fd3333333333334"},
                {"f": "3fd3333333333333"}, {}, {"rad": [3, 8], "f": None}, [{"rad": [3, 8]}], {"rad": {"rad": [3, 8]}}):  # fmt: skip
        assert one(bad) == m, bad
    assert one({"rad": [3, 8], "deg": 17}) == "unsupported:unknown_member"
    # the shift of an angle in radians is 0; delta counts the angles [m, k, f] of the same file
    f = "3fe921fb54442d18"
    c = circ(1, g11("rz", 0, a=[rad(0.3)]), g("p", 0, a=[(1, 2, f)]))
    result = qucert.check(equiv11(c, copy.deepcopy(c), "pass", PP, scope="float"))
    assert result.ok and result.report["float_angles"] == 2 and result.report["delta"].startswith("6.12")
    # the ring order comes from the angles [m, k] alone
    c = circ(1, g11("rz", 0, a=[rad(0.3)]), g("p", 0, a=[(1, 3)]))
    cert = equiv11(c, copy.deepcopy(c), "pass", PP)
    assert cert["ring_order"] == 16 and status(cert) == "valid"
    cert["ring_order"] = 8
    assert status(seal(cert)) == "invalid:ring_order"


def test_angle_rule_still_applies_in_a_1_1_file():
    f = f"{int('3fe921fb54442d18', 16) + 72:016x}"  # 72 ulp from pi/4
    c = circ(1, g("rz", 0, a=[(1, 2, f)]))
    assert status(equiv11(c, copy.deepcopy(c), "pass", PP)) == "invalid:angle_rule"
    c = circ(1, {"g": "rz", "q": [0], "a": [{"rad": rat(F(float.fromhex("0x1.921fb54442d18p-1"))), "f": "3fe921fb54442d18"}]})
    assert status(equiv11(c, copy.deepcopy(c), "pass", PP)) == "valid"  # the same double, as the rational it is


def test_scope_float_with_1_1_evidence():
    f = "3fe921fb54442d18"  # the double nearest pi/4, read as pi/4: shift 3.06e-17
    a, b = circ(1, g("rz", 0, a=[(1, 2, f)])), circ(1, g("rz", 0, a=[(1, 2)]))
    tiny = rat(F(1, 10**17))
    assert status(equiv11(a, b, "pass", PP, phase=False, atol=tiny, scope="interpreted")) == "valid"
    assert status(equiv11(a, b, "pass", PP, phase=False, atol=tiny, scope="float")) == "invalid:not_proven"  # tau < 0
    assert status(equiv11(a, b, "pass", PP, phase=False, atol=rat(F(1, 10**16)), scope="float")) == "valid"
    result = qucert.check(equiv11(a, b, "pass", PP, phase=False, atol=rat(F(1, 10**16)), scope="float"))
    assert result.report["delta"].startswith("3.06") and result.report["tau"].startswith("6.9")
    assert status(equiv11(a, b, "pass", ST, atol=tiny, scope="float")) == "invalid:gate_set"
    s1, s2 = circ(1, g("rz", 0, a=[(1, 1, f64(math.pi / 2))])), circ(1, g("s", 0))
    assert status(equiv11(s1, s2, "pass", ST, atol=tiny, scope="float")) == "invalid:not_proven"
    assert status(equiv11(s1, s2, "pass", ST, atol=tiny, scope="interpreted")) == "valid"


def test_cli_exit_codes(tmp_path, capsys):
    from qucert.cli import main

    undecided = equiv11(circ(1, g("h", 0)), circ(1, g("h", 0)), "pass", {"type": "interval", "precision": 64}, phase=False, atol=rat(0))
    path = tmp_path / "undecided.json"
    path.write_text(json.dumps(undecided))
    assert main(["check", str(path)]) == 2
    assert "unsupported (undecided)" in capsys.readouterr().out
    assert main(["check", str(EXAMPLES11 / "ghz100-probabilities-pass.json")]) == 0
    assert main(["check", str(EXAMPLES11 / "invalid" / "t-in-clifford.json")]) == 1
    assert "gate_set" in capsys.readouterr().out
