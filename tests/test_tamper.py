"""Tampering: no change to a valid certificate may go unnoticed, and changes
with recomputed hashes are judged on their merits, never by a crash."""

import copy
import json

import pytest

import qucert
from helpers import EXAMPLES, load, seal

NAMES = sorted(p.name for p in EXAMPLES.glob("*.json"))
STATUSES = {"valid", "invalid", "unsupported"}


def leaves(value, path=()):
    if isinstance(value, dict):
        for key, item in value.items():
            yield from leaves(item, path + (key,))
    elif isinstance(value, list):
        for index, item in enumerate(value):
            yield from leaves(item, path + (index,))
    else:
        yield path, value


def containers(value, path=()):
    if isinstance(value, (dict, list)):
        yield path, value
        for key, item in value.items() if isinstance(value, dict) else enumerate(value):
            yield from containers(item, path + (key,))


def at(value, path):
    for key in path:
        value = value[key]
    return value


def mutations(leaf):
    if isinstance(leaf, bool):
        return [not leaf, int(leaf), None]
    if isinstance(leaf, int):
        return [new for new in (leaf + 1, leaf - 1, -leaf - 1, str(leaf), True, None, [leaf], 2**52) if new != leaf]
    return [new for new in (leaf + "x", leaf[:-1], leaf.upper() + "A", "", 0, None, [leaf], {"v": leaf}) if new != leaf]


def variants(cert):
    for path, leaf in leaves(cert):
        for new in mutations(leaf):
            changed = copy.deepcopy(cert)
            at(changed, path[:-1])[path[-1]] = new
            yield path, new, changed
    for path, container in containers(cert):
        keys = list(container) if isinstance(container, dict) else range(len(container))
        for key in keys:  # delete each member / element
            changed = copy.deepcopy(cert)
            del at(changed, path)[key]
            yield path + (key,), "<deleted>", changed
        changed = copy.deepcopy(cert)  # add a member / element
        if isinstance(container, dict):
            at(changed, path)["zz_extra"] = 1
        else:
            at(changed, path).append(0)
        yield path, "<added>", changed
        if path:  # replace the container by its other kind
            changed = copy.deepcopy(cert)
            at(changed, path[:-1])[path[-1]] = [] if isinstance(container, dict) else {}
            yield path, "<retyped>", changed


@pytest.mark.parametrize("name", NAMES)
def test_any_change_without_new_hashes_is_rejected(name):
    count = 0
    for path, new, changed in variants(load(name)):
        result = qucert.check(changed)
        assert result.status in ("invalid", "unsupported"), (path, new)
        assert result.reason != "internal_error", (path, new)
        count += 1
    assert count > 200


@pytest.mark.parametrize("name", NAMES)
def test_changes_with_new_hashes_never_crash(name):
    harmless = ("context", "generator")
    for path, new, changed in variants(load(name)):
        result = qucert.check(seal(changed))
        assert result.status in STATUSES and result.reason != "internal_error", (path, new, result.message)
        top = path[0] if path else None
        if top == "context" and (len(path) > 1 or new == "<added>"):
            assert result.status == "valid", (path, new)  # context is free-form
        if path == ("generator",) and new == "<added>":
            assert result.status == "valid", (path, new)  # extra generator members are data
        if path == ("ring_order",):
            assert result.status == "invalid"
        if path == ("claim", "verdict"):
            assert result.status == "invalid"
        if path == ("qucert_version",):
            assert result.status != "valid"
        if new == "<added>" and isinstance(at(changed, path), dict) and top not in harmless and path != ("circuits",):  # (a member of circuits is a circuit)
            assert (result.status, result.reason) == ("unsupported", "unknown_member"), path


@pytest.mark.parametrize("name", NAMES)
def test_flipped_verdict_is_not_proven(name):
    cert = load(name)
    cert["claim"]["verdict"] = "fail" if cert["claim"]["verdict"] == "pass" else "pass"
    if cert["claim"]["type"] == "equivalence":  # give the flipped claim the evidence form it takes
        cert["evidence"] = ({"type": "witness", "x": 0, "y": 0, "s": 0} if cert["claim"]["verdict"] == "fail"
                            else {"type": "phase", "power": 0})
    result = qucert.check(seal(cert))
    assert (result.status, result.reason) == ("invalid", "not_proven")
    if cert["claim"]["type"] == "equivalence":  # ... and no evidence value rescues it
        n, order = 1, cert["ring_order"]
        for ev in ([{"type": "phase", "power": j} for j in range(order)] if cert["claim"]["verdict"] == "pass" else
                   [{"type": "witness", "x": x, "y": y, "s": s} for x in range(2**n) for y in range(x, 2**n)
                    for s in range(4 if x != y else 1)]):
            cert["evidence"] = ev
            assert qucert.check(seal(cert)).reason == "not_proven", ev


def test_specific_tampering():
    cert = load("rz-vs-t-float-pass.json")

    def changed(edit):
        c = copy.deepcopy(cert)
        edit(c)
        return qucert.check(seal(c))

    assert changed(lambda c: None).ok
    assert changed(lambda c: c.update(ring_order=8)).reason == "ring_order"
    assert changed(lambda c: c.update(ring_order=32)).reason == "ring_order"
    assert changed(lambda c: c.update(ring_order="16")).reason == "malformed"
    assert changed(lambda c: c["evidence"].update(power=2)).reason == "not_proven"
    assert changed(lambda c: c["angle_rule"].update(max_k=1)).reason == "angle_rule"
    assert changed(lambda c: c["angle_rule"].update(max_k=25)).reason == "malformed"
    assert changed(lambda c: c["angle_rule"].update(name="ulp4")).reason == "angle_rule_name"
    assert changed(lambda c: c["angle_rule"].update(mode=1)).reason == "unknown_member"
    assert changed(lambda c: c.update(qucert_version="1.7")).reason == "malformed"  # 16.1: requires is missing
    assert changed(lambda c: c.update(qucert_version="1.7", requires=[])).ok  # any 1.x is processed
    assert changed(lambda c: c.update(qucert_version="2.0")).reason == "version"
    assert changed(lambda c: c.update(qucert_version="0.9")).reason == "version"
    for bad in ("1", "1.0.0", "01.0", "1.00", " 1.0", "1.x", 1, None):
        assert changed(lambda c: c.update(qucert_version=bad)).reason == "malformed", bad
    assert changed(lambda c: c["circuits"].update(c={"num_qubits": 1, "gates": []})).reason == "malformed"
    assert changed(lambda c: c["circuits"].update(B=c["circuits"].pop("b"))).reason == "malformed"
    assert changed(lambda c: c["circuits"]["a"]["gates"][0]["a"][0].__setitem__(2, "3fe921fb54442d19")).ok
    assert changed(lambda c: c["circuits"]["a"]["gates"][0]["a"][0].__setitem__(2, "bfe921fb54442d18")).reason == "angle_rule"
    assert changed(lambda c: c["circuits"]["a"]["gates"][0]["a"][0].__setitem__(0, 3)).reason == "angle_rule"
    assert changed(lambda c: c["circuits"]["a"]["gates"][0].update(g="rx")).reason == "not_proven"
    assert changed(lambda c: c["circuits"]["a"]["gates"][0].update(g="crz")).reason == "unknown_gate"
    assert changed(lambda c: c.update(generator={"name": "x"})).reason == "malformed"
    assert changed(lambda c: c.update(generator={"name": "x", "version": "1", "build": [1, {"a": None}]})).ok
    assert changed(lambda c: c.update(context=[1])).reason == "malformed"
    assert changed(lambda c: c.update(context={"a": {"b": [True, None, "é", -5]}})).ok
    assert changed(lambda c: c.update(signature="abc")).reason == "unknown_member"
    assert changed(lambda c: c.pop("evidence")).reason == "malformed"


def test_hashes_are_checked_separately():
    cert = load("bell-state-pass.json")
    good = cert["circuits"]["circuit"]["sha256"]
    cert["circuits"]["circuit"]["sha256"] = good[:-1] + ("0" if good[-1] != "0" else "1")
    cert.pop("sha256")
    from helpers import digest

    cert["sha256"] = digest(cert)  # top level consistent, circuit hash wrong
    assert qucert.check(cert).reason == "hash_mismatch"
    cert = load("bell-state-pass.json")
    for bad in (cert["sha256"].upper(), cert["sha256"][:-1], cert["sha256"] + "0", 5):
        cert["sha256"] = bad
        assert qucert.check(cert).reason == "malformed"
    # whitespace and member order are not part of the hash; content is
    cert = load("bell-state-pass.json")
    shuffled = json.dumps(dict(reversed(list(cert.items()))), indent=7).encode()
    assert qucert.check(shuffled).ok
    cert["context"]["description"] += " "
    assert qucert.check(cert).reason == "hash_mismatch"


def test_source_comparison():
    import hashlib

    qasm = b"OPENQASM 2.0;\nqreg q[2];\nh q[0];\ncx q[0],q[1];\n"
    cert = load("bell-state-pass.json")
    cert["circuits"]["circuit"]["source"] = {"format": "openqasm2", "sha256": hashlib.sha256(qasm).hexdigest(),
                                             "size": len(qasm), "name": "bell.qasm"}
    seal(cert)
    plain = qucert.check(cert)
    assert plain.ok and plain.report["circuits"]["circuit"]["source_compared"] is False
    compared = qucert.check(cert, sources={"circuit": qasm})
    assert compared.ok and compared.report["circuits"]["circuit"]["source_compared"] is True
    assert qucert.check(cert, sources={"circuit": qasm + b"\n"}).reason == "source_mismatch"
    assert qucert.check(cert, sources={"circuit": qasm.replace(b"h", b"x")}).reason == "source_mismatch"
    assert qucert.check(cert, sources={"other": qasm}).reason == "source_mismatch"
    assert qucert.check(load("bell-state-pass.json"), sources={"circuit": qasm}).reason == "source_mismatch"
    for edit, reason in ((lambda s: s.update(size=-1), "malformed"), (lambda s: s.update(sha256="abc"), "malformed"),
                         (lambda s: s.pop("format"), "malformed"), (lambda s: s.update(format=1), "malformed"),
                         (lambda s: s.update(url="http://x"), "unknown_member")):
        c = copy.deepcopy(cert)
        edit(c["circuits"]["circuit"]["source"])
        assert qucert.check(seal(c)).reason == reason
