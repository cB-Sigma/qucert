"""Section 18: claims with interval evidence; the three outcomes of section 17 near the thresholds."""

import math
import random
from fractions import Fraction

import pytest

import qucert
from qucert import fixed, interval
from helpers import ATOL, circ, equiv11, g, g11, integer, rad, rat, state11

F = Fraction


def IV(p=128, **extra):
    return {"type": "interval", "precision": p, **extra}


def phase(c: complex, p=128):
    return [integer(round(F(c.real) * 2**p)), integer(round(F(c.imag) * 2**p))]


def WIT(x, y, s=0, p=128):
    return IV(p, witness={"x": x, "y": y, "s": s})


def status(cert, **kw):
    result = qucert.check(cert, **kw)
    return result.status if result.ok else f"{result.status}:{result.reason}"


RX = lambda x: g11("rx", 0, a=[rad(x)])  # noqa: E731
RZ = lambda x: g11("rz", 0, a=[rad(x)])  # noqa: E731
ONE = [str(2**128), 0]


def test_equivalence_pass_and_its_threshold():
    # rz(0.3) rz(0.4) vs rz(0.7): distance about 5.6e-17 * ... (not exactly 0)
    a, b = circ(1, RZ(0.3), RZ(0.4)), circ(1, RZ(0.7))
    assert status(equiv11(a, b, "pass", IV(phase=ONE), scope="float")) == "valid"
    assert status(equiv11(a, b, "pass", IV(), phase=False)) == "valid"
    assert status(equiv11(a, b, "pass", IV(phase=ONE), atol=rat(0))) == "invalid:not_proven"  # truly not equal
    # rz(x) vs rz(x + h), phase included: U_b - U_a = diag(e^(-i(x+h)/2) - e^(-ix/2), conj): Frobenius
    # distance sqrt(2) * 2 sin(h/4); the test is against the Frobenius norm
    h = 0.01
    a, b = circ(1, RZ(0.3)), circ(1, RZ(0.3 + h))
    dist = math.sqrt(2) * 2 * math.sin((0.3 + h - 0.3) / 4)
    above, below = F(dist) + F(1, 10**12), F(dist) - F(1, 10**12)
    assert status(equiv11(a, b, "pass", IV(), phase=False, atol=rat(above))) == "valid"
    assert status(equiv11(a, b, "pass", IV(), phase=False, atol=rat(below))) == "invalid:not_proven"
    # with a supplied phase of modulus exactly 1 nothing changes; a phase of modulus != 1 costs kappa
    assert status(equiv11(a, b, "pass", IV(phase=ONE), atol=rat(above))) == "valid"
    assert status(equiv11(a, b, "pass", IV(phase=[str(2**128 + 2**100), 0]), atol=rat(above))) == "invalid:not_proven"
    assert status(equiv11(a, a, "pass", IV(phase=[str(2**128 + 2**100), 0]), atol=rat(F(1, 10**6)))) == "valid"
    assert status(equiv11(a, a, "pass", IV(phase=[str(2**129), 0]), atol=rat(5))) == "invalid:not_proven"  # kappa = 3 > 1
    assert status(equiv11(a, a, "pass", IV(phase=[0, 0]), atol=rat(5))) == "valid"  # kappa = 1, Q = 2: sound, if silly
    assert status(equiv11(a, a, "pass", IV(phase=[0, 0]), atol=rat(2))) == "invalid:not_proven"
    # a global phase: gphase(0.2) rz(0.3) vs rz(0.3), with the right and a wrong phase hint
    b = circ(1, RZ(0.3), g11("gphase", a=[rad(0.2)]))
    good = phase(complex(math.cos(0.2), math.sin(0.2)))
    assert status(equiv11(a, b, "pass", IV(phase=good), atol=rat(F(1, 10**12)))) == "valid"
    assert status(equiv11(a, b, "pass", IV(phase=ONE))) == "invalid:not_proven"
    assert status(equiv11(a, b, "pass", IV(), phase=False)) == "invalid:not_proven"


def test_equivalence_pass_undecided_band():
    """Q is exactly 0 for identical circuits; the decision depends on tau against e alone:
    proven iff tau - e >= 0, refuted iff tau + e < 0 (never), else undecided."""
    a = circ(1, RZ(0.3))
    p = 64
    e_a = F(1 * (2 + 12), 2**p)
    e = 2 * (2 * e_a + e_a)  # 2^ceil(1/2) (2 e_a + e_b)
    assert status(equiv11(a, a, "pass", IV(p), phase=False, atol=rat(e))) == "valid"
    assert status(equiv11(a, a, "pass", IV(p), phase=False, atol=rat(e - F(1, 2**70)))) == "unsupported:undecided"
    assert status(equiv11(a, a, "pass", IV(p), phase=False, atol=rat(0))) == "unsupported:undecided"
    # the bound e = 2^ceil(n/2) (2 e_a + e_b) is reported
    result = qucert.check(equiv11(a, a, "pass", IV(p), phase=False, atol=rat(e)))
    assert result.report["error_bound"].startswith("4.55") and result.report["precision"] == 64
    # refuted needs Q > (tau + e)^2: x vs identity, Q = 4 (Frobenius distance 2)
    x = circ(1, g("x", 0))
    assert status(equiv11(circ(1), x, "pass", IV(p), phase=False, atol=rat(F(2) - 2 * e))) == "invalid:not_proven"
    assert status(equiv11(circ(1), x, "pass", IV(p), phase=False, atol=rat(F(2) + e))) == "valid"
    assert status(equiv11(circ(1), x, "pass", IV(p), phase=False, atol=rat(2))) == "unsupported:undecided"


def test_equivalence_fail_and_its_threshold():
    a, b = circ(1, RZ(0.3)), circ(1, RZ(0.31))
    assert status(equiv11(a, b, "fail", WIT(0, 1))) == "valid"
    assert status(equiv11(a, b, "fail", WIT(0, 0))) == "invalid:not_proven"  # |v| = 1 on a basis state
    assert status(equiv11(a, b, "fail", WIT(0, 0), phase=False)) == "valid"  # Re v = cos(0.005) < 1
    # v = cos(0.005) for the witness (|0> + |1>)/sqrt(2): fail iff |v|^2 < (1 - tau^2/2)^2, tau < 2 sin(0.0025)
    edge = 2 * math.sin(0.0025)
    assert status(equiv11(a, b, "fail", WIT(0, 1), atol=rat(F(edge) - F(1, 10**12)))) == "valid"
    assert status(equiv11(a, b, "fail", WIT(0, 1), atol=rat(F(edge) + F(1, 10**12)))) == "invalid:not_proven"
    # strict: 2 - 2 Re v > tau^2 with Re v = cos(0.005) for the same witness
    edge = math.sqrt(2 - 2 * math.cos(0.005))
    assert status(equiv11(a, b, "fail", WIT(0, 1), phase=False, atol=rat(F(edge) - F(1, 10**12)))) == "valid"
    assert status(equiv11(a, b, "fail", WIT(0, 1), phase=False, atol=rat(F(edge) + F(1, 10**12)))) == "invalid:not_proven"
    # x vs identity: v = 0 for |0>; exact value, band of width e around tau^2 = 2
    x = circ(1, g("x", 0))
    assert status(equiv11(circ(1), x, "fail", WIT(0, 0), atol=rat("14142/10000"))) == "valid"
    assert status(equiv11(circ(1), x, "fail", WIT(0, 0), atol=rat("14143/10000"))) == "invalid:not_proven"
    # s on the witness: (|0> + i|1>)/sqrt(2) is an eigenvector of y; y vs identity has v = 1 there
    y = circ(1, g("y", 0))
    assert status(equiv11(circ(1), y, "fail", WIT(0, 1, 1), phase=False)) == "invalid:not_proven"
    assert status(equiv11(circ(1), y, "fail", WIT(0, 1, 3), phase=False)) == "valid"  # eigenvalue -1: v = -1
    assert status(equiv11(circ(1), y, "fail", WIT(0, 1, 3))) == "invalid:not_proven"  # |v| = 1
    assert status(equiv11(circ(1), y, "fail", WIT(0, 1, 0))) == "valid"  # v = 0


def test_fail_undecided_band_exact():
    """Identical circuits and a fail claim with the phase counted: Re v~ is within 2^-p-ish of 1, so
    2 - 2 (Re v~ + e) > tau^2 is never proven; refuted iff 2 - 2 (Re v~ - e) <= tau^2."""
    a = circ(1, g("h", 0))
    p = 64
    e = 2 * 2 * F(14, 2**p)
    assert status(equiv11(a, a, "fail", WIT(0, 0, p=p), phase=False, atol=rat(0))) == "unsupported:undecided"
    assert status(equiv11(a, a, "fail", WIT(0, 0, p=p), phase=False, atol=rat(F(1, 2**20)))) == "invalid:not_proven"
    # with the phase ignored: |v~|^2 >= (1 - tau^2/2 + e)^2 refutes; v~ is 1 - O(2^-64)
    assert status(equiv11(a, a, "fail", WIT(0, 0, p=p), atol=rat(0))) == "unsupported:undecided"
    assert status(equiv11(a, a, "fail", WIT(0, 0, p=p), atol=rat(F(1, 2**20)))) == "invalid:not_proven"
    assert e < F(1, 2**50)


def test_equivalence_structure():
    a, b = circ(1, RZ(0.3)), circ(1, RZ(0.31))
    m = "invalid:malformed"
    assert status(equiv11(a, a, "pass", IV())) == m  # phase required up to a global phase
    assert status(equiv11(a, a, "pass", IV(phase=ONE), phase=False)) == m  # forbidden when the phase counts
    assert status(equiv11(a, a, "pass", IV(phase=ONE, witness={"x": 0, "y": 0, "s": 0}))) == m
    assert status(equiv11(a, b, "fail", IV())) == m  # witness required
    assert status(equiv11(a, b, "fail", IV(phase=ONE, witness={"x": 0, "y": 1, "s": 0}))) == m
    assert status(equiv11(a, a, "pass", IV(phase=ONE), compare="measured")) == m
    for bad in ([1], [1, 2, 3], "x", [2**53, 0], ["1", 0], [1.5, 0], {"re": 1}):
        assert qucert.check(equiv11(a, a, "pass", IV(phase=bad))).reason == "malformed", bad
    for bad in ({"x": 0, "y": 0, "s": 1}, {"x": 1, "y": 0, "s": 0}, {"x": 0, "y": 2, "s": 0}, {"x": 0, "y": 1, "s": 4},
                {"x": 0, "y": 1}, [0, 1, 0], {"x": "0", "y": 1, "s": 0}):  # fmt: skip
        assert qucert.check(equiv11(a, b, "fail", IV(witness=bad))).reason == "malformed", bad
    assert qucert.check(equiv11(a, b, "fail", IV(witness={"x": 0, "y": 1, "s": 0, "t": 0}))).reason == "unknown_member"
    assert qucert.check(equiv11(a, b, "fail", dict(WIT(0, 1), extra=1))).reason == "unknown_member"
    for p, expect in ((63, m), (64, "valid"), (384, "valid"), (385, "unsupported:resource_limit"), ("128", m), (None, m)):
        assert status(equiv11(a, b, "fail", WIT(0, 1, p=p))) == expect, p
    cert = equiv11(a, b, "fail", WIT(0, 1))
    del cert["evidence"]["precision"]
    from helpers import seal

    assert status(seal(cert)) == m


def test_precision_too_low_is_malformed(monkeypatch):
    """18.3: eps > 1/4 is malformed.  A file cannot reach it (it needs about 10^16 gates at p = 64), so
    the rule is checked with a faked gate count."""
    a = circ(1, RZ(0.3))
    assert status(equiv11(a, a, "pass", IV(64), phase=False, atol=rat(1))) == "valid"
    monkeypatch.setattr(fixed, "elementary_count", lambda circuit: 2**62 // 14)
    assert fixed.eps(type("C", (), {"num_qubits": 1})(), 64) <= F(1, 4)
    monkeypatch.setattr(fixed, "elementary_count", lambda circuit: 2**62 // 14 + 1)
    assert status(equiv11(a, a, "pass", IV(64), phase=False, atol=rat(1))) == "invalid:malformed"
    assert status(equiv11(a, a, "fail", WIT(0, 0, p=64))) == "invalid:malformed"
    one = {"kind": "probabilities", "entries": [[0, [1, 1]]]}
    assert status(state11(a, one, "pass", IV(64), qubits=[0])) == "invalid:malformed"


def test_state_claims():
    tc = {"kind": "circuit", "circuit": "target", "logical_qubits": 1}
    c, t = circ(1, RX(0.3)), circ(1, g("h", 0), RZ(0.3), g("h", 0))
    assert status(state11(c, tc, "pass", IV(), qubits=[0], target_circuit=t, phase=False, scope="float")) == "valid"
    assert status(state11(c, tc, "pass", IV(), qubits=[0], target_circuit=t)) == "valid"
    assert status(state11(c, tc, "fail", IV(), qubits=[0], target_circuit=t)) == "invalid:not_proven"
    assert status(state11(c, tc, "pass", IV(), qubits=[0], target_circuit=t, atol=rat(0))) == "unsupported:undecided"
    # rx(0.3)|0> against |0>: distance (phase ignored) sin(0.15); with the phase ||a - t|| = 2 sin(0.075)
    for with_phase, dist in ((True, math.sin(0.15)), (False, 2 * math.sin(0.075))):
        lo, hi = rat(F(dist) - F(1, 10**12)), rat(F(dist) + F(1, 10**12))
        kw = dict(qubits=[0], target_circuit=circ(1), phase=with_phase)
        assert status(state11(c, tc, "pass", IV(), atol=hi, **kw)) == "valid"
        assert status(state11(c, tc, "fail", IV(), atol=hi, **kw)) == "invalid:not_proven"
        assert status(state11(c, tc, "pass", IV(), atol=lo, **kw)) == "invalid:not_proven"
        assert status(state11(c, tc, "fail", IV(), atol=lo, **kw)) == "valid"
    # a global phase matters only when it counts: rz(0.3)|0> = e^(-0.15 i)|0>
    kw = dict(qubits=[0], target_circuit=circ(1))
    assert status(state11(circ(1, RZ(0.3)), tc, "pass", IV(), phase=True, **kw)) == "valid"
    assert status(state11(circ(1, RZ(0.3)), tc, "pass", IV(), phase=False, **kw)) == "invalid:not_proven"
    assert status(state11(circ(1, RZ(0.3)), tc, "fail", IV(), phase=False, **kw)) == "valid"


def test_state_probabilities_and_threshold():
    c = circ(1, RX(0.3))
    p0 = math.cos(0.15) ** 2
    exactish = {"kind": "probabilities", "entries": [[0, [8009, 8192]], [1, [183, 8192]]]}
    tv = abs(p0 - 8009 / 8192)
    assert status(state11(c, exactish, "pass", IV(), qubits=[0], atol=rat(F(tv) + F(1, 10**12)))) == "valid"
    assert status(state11(c, exactish, "pass", IV(), qubits=[0], atol=rat(F(tv) - F(1, 10**12)))) == "invalid:not_proven"
    assert status(state11(c, exactish, "fail", IV(), qubits=[0], atol=rat(F(tv) - F(1, 10**12)))) == "valid"
    assert status(state11(c, exactish, "fail", IV(), qubits=[0], atol=rat(F(tv) + F(1, 10**12)))) == "invalid:not_proven"
    # h|0>: p = (1/2, 1/2) up to the fixed-point error: TV ~ 2^-128, e = 2 * 14 / 2^128
    h = circ(1, g("h", 0))
    half = {"kind": "probabilities", "entries": [[0, [1, 2]], [1, [1, 2]]]}
    assert status(state11(h, half, "pass", IV(), qubits=[0], atol=rat(F(1, 2**100)))) == "valid"
    assert status(state11(h, half, "pass", IV(), qubits=[0], atol=rat(0))) == "unsupported:undecided"
    assert status(state11(h, half, "fail", IV(), qubits=[0], atol=rat(0))) == "unsupported:undecided"
    assert status(state11(h, half, "fail", IV(), qubits=[0], atol=rat(F(1, 2**100)))) == "invalid:not_proven"
    # subset of a 3-qubit state, qubit order of the claim
    c3 = circ(3, g("x", 0), g("h", 1), RX(0.0))
    assert status(state11(c3, {"kind": "probabilities", "entries": [[2, [1, 1]]]}, "pass", IV(), qubits=[2, 0])) == "valid"
    assert status(state11(c3, {"kind": "probabilities", "entries": [[1, [1, 1]]]}, "fail", IV(), qubits=[2, 0])) == "valid"


def test_state_reduced_and_ancillas():
    tc = {"kind": "circuit", "circuit": "target", "logical_qubits": 1}
    # qubit 0 of |psi>|+> with psi = rx(0.3)|0>: reduced state pure, equal to the target
    c = circ(2, RX(0.3), g("h", 1))
    kw = dict(qubits=[0], target_circuit=circ(1, RX(0.3)))
    assert status(state11(c, tc, "pass", IV(), **kw)) == "valid"
    assert status(state11(c, tc, "fail", IV(), **kw)) == "invalid:not_proven"
    # qubit 0 of a Bell pair against |0>: F = 1/2: pass iff sqrt(1 - F) <= tau - e, fail iff F < 1 - tau - 2e
    bell = circ(2, g("h", 0), g("x", 1, c=[(0, 1)]))
    kw = dict(qubits=[0], target_circuit=circ(1))
    assert status(state11(bell, tc, "pass", IV(), atol=rat("708/1000"), **kw)) == "valid"
    assert status(state11(bell, tc, "pass", IV(), atol=rat("707/1000"), **kw)) == "unsupported:undecided"
    assert status(state11(bell, tc, "pass", IV(), atol=rat("1/2"), **kw)) == "unsupported:undecided"
    assert status(state11(bell, tc, "fail", IV(), atol=rat("1/2"), **kw)) == "unsupported:undecided"
    assert status(state11(bell, tc, "fail", IV(), atol=rat("499/1000"), **kw)) == "valid"
    assert status(state11(bell, tc, "pass", IV(), atol=rat("499/1000"), **kw)) == "invalid:not_proven"
    # 18.4: a reduced state needs logical_qubits = num_qubits
    c3 = circ(3, g("h", 0))
    assert status(state11(c3, tc, "pass", IV(), logical=2, **kw)) == "invalid:malformed"
    one = {"kind": "probabilities", "entries": [[0, [1, 1]]]}
    assert status(state11(c3, one, "pass", IV(), logical=2, qubits=[1])) == "invalid:malformed"
    # ancillas with k = n: the leak
    leaky = circ(2, g11("ry", 1, a=[rad(0.2)]))  # ancilla amplitude sin(0.1): leak = sin(0.1)
    kw = dict(qubits=[0], logical=1, target_circuit=circ(1))
    assert status(state11(leaky, tc, "pass", IV(), atol=rat(F(math.sin(0.1)) + F(1, 10**12)), **kw)) == "valid"
    assert status(state11(leaky, tc, "pass", IV(), atol=rat(F(math.sin(0.1)) - F(1, 10**12)), **kw)) == "invalid:not_proven"
    assert status(state11(leaky, tc, "fail", IV(), atol=rat(F(math.sin(0.1)) - F(1, 10**12)), **kw)) == "valid"
    assert status(state11(leaky, one, "fail", IV(), atol=rat(F(math.sin(0.1)) - F(1, 10**12)), qubits=[0], logical=1)) == "valid"


def test_state_structure():
    tc = {"kind": "circuit", "circuit": "target", "logical_qubits": 1}
    c = circ(1, RX(0.3))
    m = "invalid:malformed"
    assert status(state11(c, tc, "pass", IV(phase=ONE), qubits=[0], target_circuit=circ(1))) == m
    assert status(state11(c, tc, "pass", WIT(0, 0), qubits=[0], target_circuit=circ(1))) == m
    assert status(state11(c, tc, "pass", IV(), qubits=[0], target_circuit=circ(2))) == m  # exactly k wires
    vec = {"kind": "vector", "amplitudes": {"exponent": 0, "elements": [[[0, 1]], []]}}
    assert status(state11(c, vec, "pass", IV(), qubits=[0])) == m
    half = {"kind": "probabilities", "entries": [[0, [1, 2]], [1, [1, 2]]]}
    assert status(state11(c, half, "pass", IV(), qubits=[0], phase=False)) == m
    for entries in ([[0, [1, 2]]], [[1, [1, 2]], [0, [1, 2]]], [[0, [1, 2]], [2, [1, 2]]], [[0, [2, 4]], [1, [1, 2]]],
                    [[0, [3, 2]], [1, [-1, 2]]], [["0", [1, 1]]], [[0, 1]], {}):  # fmt: skip
        bad = {"kind": "probabilities", "entries": entries}
        assert status(state11(c, bad, "pass", IV(), qubits=[0])) == m, entries


def test_agrees_with_the_float_oracle():
    """Random small circuits with random angles and a tolerance away from the distance: interval
    evidence proves exactly the verdict that the float computation gives."""
    pytest.importorskip("numpy")
    from oracle import claim_holds, equivalence_distance
    from test_fixed import F as _F  # noqa: F401
    from qucert.gates import VOCABULARY

    rng = random.Random(9)
    names = [name for name in VOCABULARY]
    decided = 0
    for trial in range(60):
        n = rng.randrange(1, 4)

        def gates():
            out = []
            for _ in range(rng.randrange(0, 7)):
                name = rng.choice(names)
                targets, kinds = VOCABULARY[name]
                if targets > n:
                    continue
                qubits = rng.sample(range(n), targets)
                rest = [q for q in range(n) if q not in qubits]
                controls = sorted((q, rng.randrange(2)) for q in rng.sample(rest, rng.randrange(len(rest) + 1)))
                out.append(g11(name, *qubits, c=controls, a=[rad(rng.uniform(-3, 3)) for _ in kinds]))
            return out

        ga = gates()
        gb = ga + [g11("rz", 0, a=[rad(rng.choice([1e-9, 1e-3, 0.5]))])] if rng.random() < 0.5 else gates()
        a, b = circ(n, *ga), circ(n, *gb)
        for with_phase in (True, False):
            probe = equiv11(a, b, "fail", WIT(0, 0), phase=with_phase, atol=rat(F(1, 1000)))
            dist = equivalence_distance(probe)
            # fail claims: valid for some witness only if the distance really exceeds atol
            for atol in (F(1, 10**6), F(1, 10), F(1)):
                valid = [w for w in [(x, y, s) for x in range(2**n) for y in range(x, 2**n) for s in ((0, 1, 2, 3) if x != y else (0,))]
                         if qucert.check(equiv11(a, b, "fail", WIT(*w, p=64), phase=with_phase, atol=rat(atol))).ok]  # fmt: skip
                if valid:
                    assert dist > float(atol) - 1e-9, (trial, ga, gb, atol, dist)
                    decided += 1
            # pass claims: valid only if the distance is at most atol
            for atol in (F(1, 10**6), F(1, 10), F(3)):
                ev = IV(64) if not with_phase else IV(64, phase=[integer(2**64), 0])
                if qucert.check(equiv11(a, b, "pass", ev, phase=with_phase, atol=rat(atol))).ok:
                    assert dist < float(atol) + 1e-9, (trial, ga, gb, atol, dist)
                    decided += 1
    assert decided > 100


def test_work_and_limits():
    a, b = circ(2, RZ(0.3), g11("u", 1, a=[rad(0.1), rad(0.2), rad(0.3)])), circ(2, RZ(0.3))
    words = 128 // 64 + 1
    I_a, I_b = (4 + 1) * 4 * 8 * words**2, (1 + 1) * 4 * 8 * words**2
    result = qucert.check(equiv11(a, b, "fail", WIT(0, 0)))
    assert result.report["work"] == I_a + I_b
    result = qucert.check(equiv11(a, a, "pass", IV(), phase=False, atol=rat(1)))
    assert result.ok and result.report["work"] == 4 * (I_a + I_a)
    assert qucert.check(equiv11(a, a, "pass", IV(), phase=False, atol=rat(1)), limits=qucert.Limits(work_budget=8 * I_a)).ok
    refused = qucert.check(equiv11(a, a, "pass", IV(), phase=False, atol=rat(1)), limits=qucert.Limits(work_budget=8 * I_a - 1))
    assert (refused.status, refused.reason) == ("unsupported", "resource_limit")
    # L(p): p = 64 -> 2 words, p = 191 -> 3, p = 192 -> 4
    for p, w in ((64, 2), (127, 2), (128, 3), (191, 3), (192, 4), (384, 7)):
        assert qucert.check(equiv11(a, b, "fail", WIT(0, 0, p=p))).report["work"] == (5 + 2) * 4 * 8 * w * w
    tc = {"kind": "circuit", "circuit": "target", "logical_qubits": 1}
    result = qucert.check(state11(a, tc, "fail", IV(), qubits=[0], target_circuit=circ(1, g("h", 0))))
    assert result.report["work"] == I_a + (1 + 1) * 2 * 8 * words**2
    # widths: a unitary has n <= 8, a state simulation n <= 16
    wide = circ(9)
    assert status(equiv11(wide, wide, "pass", IV(), phase=False)) == "unsupported:resource_limit"
    assert status(equiv11(circ(8), circ(8), "pass", IV(), phase=False, atol=rat(1)), limits=qucert.Limits(work_budget=0)) == "unsupported:resource_limit"
    assert status(equiv11(circ(16), circ(16, g("x", 3)), "fail", WIT(0, 0))) == "valid"
    assert status(equiv11(circ(17), circ(17, g("x", 3)), "fail", WIT(0, 0))) == "unsupported:resource_limit"
    one = {"kind": "probabilities", "entries": [[0, [1, 1]]]}
    assert status(state11(circ(17), one, "pass", IV(), qubits=[0])) == "unsupported:resource_limit"
    assert status(state11(circ(65), one, "pass", IV(), qubits=[0])) == "invalid:malformed"  # wide needs 20 or 21
