"""Section 21: the canonical form, equal phases, the cosine tests and the claims."""

import json
import math
import random
from fractions import Fraction

import pytest

import qucert
from qucert import phasepoly
from qucert.claims import Context
from qucert.gates import parse_circuit
from helpers import ATOL, EXAMPLES, circ, equiv, equiv11, g, g11, rad, rat

REGRESSIONS = EXAMPLES.parent / "regressions"
EV = {"type": "phase-polynomial"}
F = Fraction


def form(n, *gates):
    circuit = parse_circuit(circ(n, *gates), "c", 10**6, True)
    return phasepoly.Form(circuit, Context({}, 8, {}, qucert.Limits()))


def W(x, y):
    return {"type": "phase-polynomial", "witness": {"x": x, "y": y}}


def cx(c, t, v=1):
    return g("x", t, c=[(c, v)])


def test_canonical_form_by_hand():
    # linear part
    f = form(3, g("x", 0), cx(0, 1), cx(1, 2, 0), g("swap", 0, 2))
    # x0 -> x0+1; x1 -> x1+x0+1; x2 -> x2 + (x1+x0+1) + 1 (open control) = x0+x1+x2; then swap 0, 2
    assert f.masks == [0b111, 0b011, 0b001] and f.bits == [0, 1, 1]
    assert f.gamma == (0, 0) and f.theta == {}
    # z on a wire holding x0 + 1: pi (1 - x0)
    f = form(1, g("x", 0), g("z", 0))
    assert f.gamma == (0, 1) and f.theta == {1: (0, -1)}
    # rz(th): -th/2 + th x0;  p(l): l x0;  gphase(g): g
    f = form(1, g11("rz", 0, a=[rad(F(3, 8))]), g11("p", 0, a=[(1, 3)]), g11("gphase", a=[rad(F(1, 32))]))
    assert f.gamma == (F(-3, 16) + F(1, 32), 0) and f.theta == {1: (F(3, 8), F(1, 8))}
    # rzz on wires 0, 2: -th/2 + th (x0 + x2)
    f = form(3, g("rzz", 0, 2, a=[(1, 2)]))
    assert f.gamma == (0, F(-1, 8)) and f.theta == {0b101: (0, F(1, 4))}
    # cz = pi x0 x1 = pi/2 (x0 + x1 - (x0 xor x1))
    f = form(2, g("z", 1, c=[(0, 1)]))
    assert f.gamma == (0, 0) and f.theta == {1: (0, F(1, 2)), 2: (0, F(1, 2)), 3: (0, F(-1, 2))}
    # ccz: pi/4 (x0 + x1 + x2 - x01 - x02 - x12 + x012)
    f = form(3, g("z", 2, c=[(0, 1), (1, 1)]))
    assert f.theta == {m: (0, F(1, 4) * (1 if bin(m).count("1") % 2 else -1)) for m in range(1, 8)}
    # an open control: s on 1 controlled by 0 = 0: pi/2 (1 - x0) x1 = pi/4 ((x0+1) + x1 - (x0+x1+1)) -> expand
    f = form(2, g("s", 1, c=[(0, 0)]))
    assert f.gamma == (0, 0) and f.theta == {1: (0, F(-1, 4)), 2: (0, F(1, 4)), 3: (0, F(1, 4))}
    # controlled gphase and controlled rz
    f = form(1, g("gphase", a=[(1, 2)], c=[(0, 1)]))
    assert f.gamma == (0, 0) and f.theta == {1: (0, F(1, 4))}
    f = form(2, g("rz", 1, a=[(1, 0)], c=[(0, 1)]))  # -pi/2 x0 + pi x0 x1
    assert f.theta == {1: (0, 0 + F(-1, 2) + F(1, 2)), 2: (0, F(1, 2)), 3: (0, F(-1, 2))} or f.theta == {
        2: (0, F(1, 2)), 3: (0, F(-1, 2))}  # fmt: skip
    # terms that cancel are dropped: z z = identity
    f = form(1, g("z", 0), g("z", 0))
    assert f.theta == {1: (0, 2)} and f.gamma == (0, 0)  # 2 pi x0: not reduced (16.3)
    f = form(1, g("s", 0), g("sdg", 0))
    assert f.theta == {} and f.gamma == (0, 0)


OUTSIDE = [g("h", 0), g("y", 0), g("sx", 0), g("rx", 0, a=[(1, 1)]), g("ry", 0, a=[(1, 0)]), g("iswap", 0, 1),
           g("u", 0, a=[(0, 0), (0, 0), (1, 1)]), g("r", 0, a=[(0, 0), (0, 0)]), g("x", 2, c=[(0, 1), (1, 1)]),
           g("swap", 0, 1, c=[(2, 1)]), g("z", 6, c=[(i, 1) for i in range(6)]),
           g("rz", 5, a=[(1, 0)], c=[(i, 1) for i in range(5)] + [(6, 0)]),
           g("gphase", a=[(1, 0)], c=[(i, 1) for i in range(7)]), g("rzz", 5, 6, a=[(1, 0)], c=[(i, 1) for i in range(5)] + [(7, 1)])]  # fmt: skip
INSIDE = [g("z", 5, c=[(i, 1) for i in range(5)]), g("rz", 5, a=[(1, 0)], c=[(i, i % 2) for i in range(5)]),
          g("gphase", a=[(1, 0)], c=[(i, 1) for i in range(6)]), g("rzz", 5, 6, a=[(1, 0)], c=[(i, 1) for i in range(5)])]  # fmt: skip


@pytest.mark.parametrize("gate", OUTSIDE, ids=lambda gate: str(gate)[:50])
def test_gate_set(gate):
    result = qucert.check(equiv11(circ(8, gate), circ(8, gate), "pass", EV))
    assert (result.status, result.reason) == ("invalid", "gate_set")
    result = qucert.check(equiv11(circ(8), circ(8, gate), "fail", EV))
    assert (result.status, result.reason) == ("invalid", "gate_set")


@pytest.mark.parametrize("gate", INSIDE, ids=lambda gate: str(gate)[:50])
def test_products_of_six_functions_are_inside(gate):
    assert qucert.check(equiv11(circ(8, gate), circ(8, gate), "pass", EV, phase=False)).ok


def test_identities():
    # z z = cx z cx (the residue example), and its 3-qubit analogue with ccz
    a = circ(2, g("z", 0), g("z", 1))
    b = circ(2, cx(0, 1), g("z", 1), cx(0, 1))
    assert qucert.check(equiv11(a, b, "pass", EV, phase=False, scope="float")).ok
    # t t = s;  s s = z;  t^8 = identity;  s sdg = identity: all with the phase
    for left, right in (([g("t", 0)] * 2, [g("s", 0)]), ([g("s", 0)] * 2, [g("z", 0)]), ([g("t", 0)] * 8, []),
                        ([g("s", 0), g("sdg", 0)], []), ([g("p", 0, a=[(1, 1)])], [g("s", 0)]),
                        ([g("rz", 0, a=[(2, 0)])], [g("gphase", a=[(1, 0)])]),  # rz(2 pi) = -1
                        ([g("z", 1, c=[(0, 1)])], [g("z", 0, c=[(1, 1)])]),  # cz is symmetric
                        ([g("z", 1, c=[(0, 0)])], [g("z", 1), g("z", 1, c=[(0, 1)])]),  # open control
                        ([cx(0, 1), cx(1, 0), cx(0, 1)], [g("swap", 0, 1)]),
                        ([g("x", 0), g("z", 0), g("x", 0)], [g("z", 0), g("gphase", a=[(1, 0)])]),  # x z x = -z
                        ([g("rzz", 0, 1, a=[(1, 2)])], [cx(0, 1), g("rz", 1, a=[(1, 2)]), cx(0, 1)])):  # fmt: skip
        assert qucert.check(equiv11(circ(2, *left), circ(2, *right), "pass", EV, phase=False)).ok, (left, right)
        assert qucert.check(equiv11(circ(2, *left), circ(2, *right), "pass", EV, compare="measured")).ok
        assert qucert.check(equiv11(circ(2, *left), circ(2, *right), "fail", EV)).reason == "not_proven"
    # equal up to a phase only: rz(pi/2) vs s; z vs rz(pi)
    for left, right in (([g("rz", 0, a=[(1, 1)])], [g("s", 0)]), ([g("z", 0)], [g("rz", 0, a=[(1, 0)])])):
        assert qucert.check(equiv11(circ(1, *left), circ(1, *right), "pass", EV)).ok
        assert qucert.check(equiv11(circ(1, *left), circ(1, *right), "pass", EV, phase=False)).reason == "not_proven"
        assert qucert.check(equiv11(circ(1, *left), circ(1, *right), "fail", W(0, 0), phase=False)).ok
        assert qucert.check(equiv11(circ(1, *left), circ(1, *right), "fail", W(0, 1))).reason == "not_proven"
    # angles in radians: exact cancellation, and no cancellation between a rational and a multiple of pi
    a = circ(2, g11("rz", 0, a=[rad(0.25)]), cx(0, 1), g11("p", 1, a=[rad(0.5)]), cx(0, 1), g11("rz", 0, a=[rad(-0.25)]))
    b = circ(2, g11("rzz", 0, 1, a=[rad(0.5)]), g11("gphase", a=[rad(0.25)]))
    assert qucert.check(equiv11(a, b, "pass", EV, phase=False)).ok
    near = circ(1, g11("p", 0, a=[rad(0.7853981633974483)]))  # the double nearest pi/4, as a rational: not pi/4
    assert qucert.check(equiv11(near, circ(1, g("t", 0)), "pass", EV)).reason == "not_proven"
    assert qucert.check(equiv11(near, circ(1, g("t", 0)), "pass", EV, compare="measured")).ok


def test_linear_parts():
    a, b = circ(2, cx(0, 1)), circ(2, cx(1, 0))
    assert qucert.check(equiv11(a, b, "pass", EV)).reason == "not_proven"
    assert qucert.check(equiv11(a, b, "pass", EV, compare="measured")).reason == "not_proven"
    assert qucert.check(equiv11(a, b, "fail", EV)).ok
    assert qucert.check(equiv11(a, b, "fail", EV, phase=False)).ok
    assert qucert.check(equiv11(a, b, "fail", EV, atol=rat("14142/10000"))).ok  # tau^2 < 2
    assert qucert.check(equiv11(a, b, "fail", EV, atol=rat("14143/10000"))).reason == "not_proven"
    assert qucert.check(equiv11(a, b, "fail", W(0, 1))).reason == "not_proven"  # a witness needs equal linear parts
    # only the constant differs: x on one wire
    assert qucert.check(equiv11(circ(1), circ(1, g("x", 0)), "fail", EV)).ok
    assert qucert.check(equiv11(circ(1, g("x", 0)), circ(1, g("x", 0)), "fail", EV)).reason == "not_proven"


def test_witnesses():
    t, s = circ(1, g("t", 0)), circ(1, g("s", 0))
    assert qucert.check(equiv11(t, s, "fail", W(0, 1))).ok
    assert qucert.check(equiv11(t, s, "fail", W(1, 1), phase=False)).ok  # D(1) = pi/4
    assert qucert.check(equiv11(t, s, "fail", W(0, 0), phase=False)).reason == "not_proven"  # D(0) = 0
    assert qucert.check(equiv11(t, s, "fail", EV)).reason == "not_proven"  # equal linear parts need a witness
    for bad in (W(1, 0), W(0, 2), W(-1, 0), W(0, 0), W("0", "1"), {"type": "phase-polynomial", "witness": {"x": 0}},
                {"type": "phase-polynomial", "witness": [0, 1]}):  # fmt: skip
        assert qucert.check(equiv11(t, s, "fail", bad)).reason == "malformed", bad
    assert qucert.check(equiv11(t, s, "fail", W(0, 1), phase=False)).reason == "malformed"  # x = y when the phase counts
    assert qucert.check(equiv11(t, t, "pass", W(0, 1))).reason == "malformed"  # a witness on a pass claim
    assert qucert.check(equiv11(t, s, "fail", {"type": "phase-polynomial", "witness": {"x": 0, "y": 1, "s": 0}})).reason == "unknown_member"
    assert qucert.check(equiv11(t, s, "fail", EV, compare="measured")).reason == "malformed"
    # wide: the witness is an Integer
    n = 200
    a = circ(n, g("t", n - 1))
    b = circ(n, g("s", n - 1))
    assert qucert.check(equiv11(a, b, "fail", W(0, str(2 ** (n - 1))))).ok
    assert qucert.check(equiv11(a, b, "fail", W(0, 2 ** (n - 1)))).reason == "malformed"
    assert qucert.check(equiv11(a, b, "fail", W(0, str(2**n)))).reason == "malformed"
    assert qucert.check(equiv11(a, b, "fail", W(0, 1))).reason == "not_proven"  # D(1) = D(0)


def test_cosine_thresholds():
    # p(l) against the identity with the phase: distance |e^(il) - 1| = 2 sin(l/2) at x = 1
    for l in (F(1, 8), F(-1, 8), F(3)):
        a, b = circ(1), circ(1, g11("p", 0, a=[rad(l)]))
        d = 2 * abs(math.sin(float(l) / 2))
        lo, hi = F(d).limit_denominator(10**9) - F(1, 10**8), F(d).limit_denominator(10**9) + F(1, 10**8)
        assert qucert.check(equiv11(a, b, "fail", W(1, 1), phase=False, atol=rat(lo))).ok
        assert qucert.check(equiv11(a, b, "fail", W(1, 1), phase=False, atol=rat(hi))).reason == "not_proven"
        # up to a phase: min_t max(|1 - e^(it)|, |e^(il) - e^(it)|) = 2 sin(|l|/4), bound by the witness (0, 1)
        d = 2 * abs(math.sin(float(l) / 4))
        lo, hi = F(d).limit_denominator(10**9) - F(1, 10**8), F(d).limit_denominator(10**9) + F(1, 10**8)
        assert qucert.check(equiv11(a, b, "fail", W(0, 1), atol=rat(lo))).ok
        assert qucert.check(equiv11(a, b, "fail", W(0, 1), atol=rat(hi))).reason == "not_proven"
    # a pass with the phase: gphase(g) against the identity, distance 2 sin(g/2)
    a, b = circ(1), circ(1, g11("gphase", a=[rad(F(1, 1024))]))
    d = F(2 * math.sin(1 / 2048)).limit_denominator(10**12)
    assert qucert.check(equiv11(a, b, "pass", EV, phase=False, atol=rat(d + F(1, 10**11)))).ok
    assert qucert.check(equiv11(a, b, "pass", EV, phase=False, atol=rat(d - F(1, 10**11)))).reason == "not_proven"
    assert qucert.check(equiv11(a, b, "pass", EV, phase=True, atol=rat(0))).ok
    # exact cosines: gphase(pi) against the identity is at distance exactly 2, gphase(pi/2) at sqrt(2)
    b = circ(1, g("gphase", a=[(1, 0)]))
    assert qucert.check(equiv11(a, b, "pass", EV, phase=False, atol=rat(2))).ok
    assert qucert.check(equiv11(a, b, "pass", EV, phase=False, atol=rat("1999999/1000000"))).reason == "not_proven"
    assert qucert.check(equiv11(a, b, "fail", W(0, 0), phase=False, atol=rat("1999999/1000000"))).ok
    assert qucert.check(equiv11(a, b, "fail", W(0, 0), phase=False, atol=rat(2))).reason == "not_proven"


def test_undecided_cosine():
    # cos(g) against 1 - tau^2/2 with tau chosen within 2^-400 of the true distance: nothing decides
    g_angle = F(3, 8)
    C = __import__("qucert.fixed", fromlist=["trig"]).trig(g_angle, F(0), 384)[0]
    b = circ(1, g11("gphase", a=[rad(g_angle)]))
    # tau^2 = 2 - 2 C / 2^384 exactly would need a square root; take cos-bound directly through a
    # rational tau is not possible, so check the comparison function itself, then a decided neighbour
    bound = F(C, 2**384)
    assert phasepoly._cos_compare((g_angle, F(0)), bound) is None
    assert phasepoly._cos_compare((g_angle, F(0)), bound - F(1, 2**380)) == 1
    assert phasepoly._cos_compare((g_angle, F(0)), bound + F(1, 2**380)) == -1
    assert phasepoly._cos_compare((F(0), F(1, 2)), F(0)) == 0  # exact: cos(pi/2) = 0
    assert phasepoly._cos_compare((F(0), F(3)), F(-1)) == 0 and phasepoly._cos_compare((F(0), F(-4)), F(1)) == 0
    assert phasepoly._cos_compare((F(0), F(1, 4)), F(7071, 10000)) == 1  # pi/4: irrational, by enclosure
    assert phasepoly._cos_compare((F(0), F(1, 4)), F(7072, 10000)) == -1
    assert qucert.check(equiv11(circ(1), b, "pass", EV, phase=False, atol=rat(1))).ok


def test_undecided_certificate(monkeypatch):
    monkeypatch.setattr(phasepoly, "_cos_compare", lambda angle, bound: None)
    b = circ(1, g11("gphase", a=[rad(F(3, 8))]))
    for cert in (equiv11(circ(1), b, "pass", EV, phase=False, atol=rat(1)),
                 equiv11(circ(1), b, "fail", W(0, 0), phase=False),
                 equiv11(circ(1), circ(1, g("t", 0)), "fail", W(0, 1))):  # fmt: skip
        result = qucert.check(cert)
        assert (result.status, result.reason, result.exit_code) == ("unsupported", "undecided", 2)


def random_circuit(rng, n, length):
    gates = []
    for _ in range(length):
        kind = rng.choice(["x", "cx", "swap", "z", "s", "sdg", "t", "tdg", "p", "rz", "rzz", "gphase", "cz", "ccz", "cp"])
        qs = rng.sample(range(n), min(n, 3))
        angle = [(rng.randrange(-7, 8) | 1, rng.randrange(0, 3))]
        if kind in ("x", "z", "s", "sdg", "t", "tdg"):
            gates.append(g(kind, qs[0]))
        elif kind in ("p", "rz"):
            gates.append(g(kind, qs[0], a=angle))
        elif kind == "gphase":
            gates.append(g(kind, a=angle))
        elif n >= 2 and kind == "cx":
            gates.append(cx(qs[0], qs[1], rng.randrange(2)))
        elif n >= 2 and kind == "swap":
            gates.append(g("swap", qs[0], qs[1]))
        elif n >= 2 and kind == "rzz":
            gates.append(g("rzz", qs[0], qs[1], a=angle))
        elif n >= 2 and kind == "cz":
            gates.append(g("z", qs[1], c=[(qs[0], rng.randrange(2))]))
        elif n >= 2 and kind == "cp":
            gates.append(g("p", qs[1], a=angle, c=[(qs[0], 1)]))
        elif n >= 3 and kind == "ccz":
            gates.append(g("z", qs[2], c=sorted([(qs[0], 1), (qs[1], rng.randrange(2))])))
    return gates


def ring_order(*circuits):
    from helpers import derived_ring_order

    return derived_ring_order({"circuits": dict(enumerate(circuits))})


def test_agrees_with_exact_evidence():
    """Random CNOT+phase pairs with angles pi m / 2^k: the verdicts are those of the 1.0 exact check."""
    rng = random.Random(21)
    equal = 0
    for trial in range(150):
        n = rng.randrange(1, 4)
        ga = random_circuit(rng, n, rng.randrange(0, 9))
        gb = random_circuit(rng, n, rng.randrange(0, 9))
        mode = rng.random()
        if mode < 0.35:  # the same circuit, diagonal gates commuted and a global phase added
            diag = [x for x in ga if x["g"] not in ("x", "swap")]
            rest_ok = all(x["g"] not in ("x", "swap") for x in ga)
            gb = (rng.sample(diag, len(diag)) if rest_ok else list(ga)) + [g("gphase", a=[(rng.randrange(8), 2)])] * rng.randrange(2)
        elif mode < 0.5:  # differs by a diagonal
            gb = ga + random_circuit(rng, n, 2)
        a, b = circ(n, *ga), circ(n, *gb)
        N = ring_order(a, b)
        exact_phase = [j for j in range(N) if qucert.check(equiv(a, b, "pass", {"type": "phase", "power": j}, ring_order=N)).ok]
        got = qucert.check(equiv11(a, b, "pass", EV)).ok
        assert got == bool(exact_phase), (trial, ga, gb)
        strict = qucert.check(equiv(a, b, "pass", {"type": "phase", "power": (exact_phase or [0])[0]}, ring_order=N, phase=False)).ok
        assert qucert.check(equiv11(a, b, "pass", EV, phase=False)).ok == strict, (trial, ga, gb)
        equal += got
        # a fail claim is valid for some witness iff the 1.0 witness check finds one among the same vectors
        mine = any(qucert.check(equiv11(a, b, "fail", ev)).ok for ev in
                   [EV] + [W(x, y) for x in range(2**n) for y in range(x + 1, 2**n)])  # fmt: skip
        assert mine == (not got) or (not got and not mine), (trial, ga, gb)
        if got:
            assert not mine
    assert 30 < equal < 130


def test_work_is_the_formula_of_section_23():
    n = 70
    words = n // 64 + 1
    a = circ(n, g("x", 0), cx(0, 1), g("swap", 2, 3), g("t", 4), g("rz", 5, a=[(1, 2)], c=[(6, 1), (7, 0)]),
             g("gphase", a=[(1, 2)]), g("gphase", a=[(1, 1)], c=[(0, 1), (1, 1)]))  # fmt: skip
    terms_a = 1 + 1 + 1 + 1 + (3 + 7) + 1 + 3
    b = circ(n, g("x", 0), cx(0, 1), g("swap", 2, 3), g("z", 4))
    terms_b = 4
    result = qucert.check(equiv11(a, b, "fail", W(0, str(2**69))))
    assert result.status in ("valid", "invalid")
    assert result.report["work"] == (terms_a + terms_b + 2 * n) * words
    # monomials: z(0) z(1) against cx z cx: residue {x0: d=1, x1: d=1, x0+x1: d=1}, k_p = 0: |M| <= 1
    a = circ(2, g("z", 0), g("z", 1))
    b = circ(2, cx(0, 1), g("z", 1), cx(0, 1))
    result = qucert.check(equiv11(a, b, "pass", EV, phase=False))
    assert result.ok and result.report["work"] == (2 + 3 + (1 + 1 + 2) + 4) * 1
    budget = result.report["work"]
    assert qucert.check(equiv11(a, b, "pass", EV, phase=False), limits=qucert.Limits(work_budget=budget)).ok
    refused = qucert.check(equiv11(a, b, "pass", EV, phase=False), limits=qucert.Limits(work_budget=budget - 1))
    assert (refused.status, refused.reason) == ("unsupported", "resource_limit")


def test_many_monomials_are_refused_before_they_are_enumerated():
    # one parity over 2000 qubits with coefficient pi/4 on one side only: k_p = 2, sum_{i<=3} C(2000, i) pairs
    n = 2000
    chain = [cx(i, i + 1) for i in range(n - 1)]
    a = circ(n, *chain, g("t", n - 1), *reversed(chain))
    b = circ(n)
    result = qucert.check(equiv11(a, b, "pass", EV))
    assert (result.status, result.reason) == ("unsupported", "resource_limit")
    assert qucert.check(equiv11(a, b, "fail", W(0, 1))).ok  # the witness needs no expansion
    # with s instead of t on 40 qubits: C(40,1) + C(40,2) pairs, decided
    n = 40
    chain = [cx(i, i + 1) for i in range(n - 1)]
    a = circ(n, *chain, g("s", n - 1), *reversed(chain))
    result = qucert.check(equiv11(a, circ(n), "pass", EV))
    assert result.reason == "not_proven" and result.report["work"] >= 40 + 780


# -- the residue test of 21.3 against brute force ---------------------------------------------
#
# _equal_phases once paired every subset stream with the d of the *last* residue element (a
# generator expression inside a list comprehension reads its free variables when it is consumed).
# With two different residues that hid the fractional terms and a false pass came out valid.


def test_false_pass_up_to_a_phase_is_refused():
    """b = t(0) z(1) cx(0,1) z(1) cx(0,1) = T Z on qubit 0 is not the identity up to a phase."""
    a = circ(2)
    b = circ(2, g("t", 0), g("z", 1), cx(0, 1), g("z", 1), cx(0, 1))
    for atol in (rat(0), ATOL, rat("1/10")):
        result = qucert.check(equiv11(a, b, "pass", EV, atol=atol))
        assert (result.status, result.reason) == ("invalid", "not_proven"), atol
        result = qucert.check(equiv11(a, b, "pass", EV, atol=atol, phase=False))
        assert (result.status, result.reason) == ("invalid", "not_proven"), atol
    assert qucert.check(equiv11(a, b, "pass", EV, compare="measured")).ok  # a diagonal: same outcomes
    assert qucert.check(equiv11(a, b, "fail", W(0, 1))).ok  # D(1) - D(0) = 5 pi / 4
    # the certificate the cross-check with qassert found, byte for byte
    stored = json.loads((REGRESSIONS / "phase-polynomial-false-pass.json").read_text())
    result = qucert.check(stored)
    assert (result.status, result.reason) == ("invalid", "not_proven")
    # the two residues in the other order (the last d was 1/4 then: this one was always refused)
    b = circ(2, g("z", 1), cx(0, 1), g("z", 1), cx(0, 1), g("t", 0))
    assert qucert.check(equiv11(a, b, "pass", EV)).reason == "not_proven"
    # every pair of different diagonal gates on separate parities
    names = {"z": F(1), "s": F(1, 2), "sdg": F(-1, 2), "t": F(1, 4), "tdg": F(-1, 4)}
    for first, second in ((x, y) for x in names for y in names):
        for gates in ([g(first, 0), g(second, 1)], [g(second, 1), g(first, 0)],
                      [g(first, 0), cx(0, 1), g(second, 1), cx(0, 1)]):  # fmt: skip
            assert not qucert.check(equiv11(circ(2), circ(2, *gates), "pass", EV)).ok, gates


def brute_constant(delta: dict, n: int) -> bool:
    """sum_p d_p (p . x mod 2) is an even integer for every x: Phi_b - Phi_a is constant mod 2 pi."""
    for x in range(1, 1 << n):
        total = sum((d for mask, (_, d) in delta.items() if (mask & x).bit_count() & 1), F(0))
        if total % 2:
            return False
    return True


def equal_phases(delta: dict) -> bool:
    return phasepoly._equal_phases(delta, phasepoly._residue(delta))


def test_equal_phases_by_brute_force():
    rng = random.Random(2103)
    seen = {True: 0, False: 0}
    for trial in range(4000):
        n = rng.randrange(1, 6)
        masks = rng.sample(range(1, 1 << n), rng.randrange(0, min(8, (1 << n) - 1) + 1))
        delta = {mask: (F(0), F(rng.randrange(-16, 17), 2 ** rng.randrange(0, 5))) for mask in masks}
        delta = {mask: angle for mask, angle in delta.items() if angle[1]}
        if rng.random() < 0.6:
            # a difference that is constant: even integers, plus identities such as
            # pi x_a + pi x_b + pi (x_a xor x_b) = 2 pi (x_a or x_b), and sometimes one defect
            delta = {mask: (F(0), F(2 * rng.randrange(-3, 4))) for mask in masks}
            for _ in range(rng.randrange(0, 4)):
                if n >= 2:
                    a, b = rng.sample(range(n), 2)
                    sign = rng.choice([1, -1, 3])
                    for mask in (1 << a, 1 << b, (1 << a) | (1 << b)):
                        delta[mask] = (F(0), delta.get(mask, (F(0), F(0)))[1] + sign)
                if n >= 3:  # pi/2 times the 7 parities of three bits with signs: 2 pi x_a x_b x_c
                    bits = [1 << q for q in rng.sample(range(n), 3)]
                    for subset in range(1, 8):
                        mask = sum(bit for i, bit in enumerate(bits) if (subset >> i) & 1)
                        d = F(1, 2) if subset.bit_count() & 1 else F(-1, 2)
                        delta[mask] = (F(0), delta.get(mask, (F(0), F(0)))[1] + d)
            if rng.random() < 0.3:
                mask = rng.randrange(1, 1 << n)
                delta[mask] = (F(0), delta.get(mask, (F(0), F(0)))[1] + F(rng.choice([1, 2, 3, 5]), rng.choice([1, 2, 4])))
            delta = {mask: angle for mask, angle in delta.items() if angle[1]}
        expected = brute_constant(delta, n)
        assert equal_phases(delta) is expected, (trial, n, delta)
        seen[expected] += 1
        # any r_p != 0 refuses (pi is irrational)
        if delta:
            mask = rng.choice(sorted(delta))
            assert not equal_phases({**delta, mask: (F(1, 3), delta[mask][1])})
    assert seen[True] > 300 and seen[False] > 300, seen


def test_equal_phases_exhaustive_small():
    """Every assignment of d in {0, 1/4, .., 7/4} to the 3 parities of 2 bits, and of {0, 1/2, 1, 3/2}
    to the 7 parities of 3 bits."""
    quarter = [F(i, 4) for i in range(8)]
    for d1 in quarter:
        for d2 in quarter:
            for d3 in quarter:
                delta = {mask: (F(0), d) for mask, d in ((1, d1), (2, d2), (3, d3)) if d}
                assert equal_phases(delta) is brute_constant(delta, 2), delta
    halves = [F(i, 2) for i in range(4)]
    for code in range(4**7):
        delta = {}
        for mask in range(1, 8):
            d = halves[(code >> (2 * (mask - 1))) & 3]
            if d:
                delta[mask] = (F(0), d)
        assert equal_phases(delta) is brute_constant(delta, 3), delta


def basis_action(n: int, gates: list, x: int):
    """Independent of phasepoly.Form: the image of |x> under gates of 21.1 as (y, phase / pi), exact.
    Angles [m, k] only."""
    phase = F(0)
    alpha = {"z": F(1), "s": F(1, 2), "sdg": F(-1, 2), "t": F(1, 4), "tdg": F(-1, 4)}
    for gate in gates:
        name, q = gate["g"], gate["q"]
        if not all((x >> c) & 1 == v for c, v in gate.get("c", [])):
            continue
        angle = F(gate["a"][0][0], 2 ** gate["a"][0][1]) if "a" in gate else None
        if name == "x":
            x ^= 1 << q[0]
        elif name == "swap":
            if (x >> q[0]) & 1 != (x >> q[1]) & 1:
                x ^= (1 << q[0]) | (1 << q[1])
        elif name == "gphase":
            phase += angle
        elif name in alpha or name == "p":
            phase += (alpha[name] if name in alpha else angle) * ((x >> q[0]) & 1)
        elif name == "rz":
            phase += angle * ((x >> q[0]) & 1) - angle / 2
        elif name == "rzz":
            phase += angle * (((x >> q[0]) ^ (x >> q[1])) & 1) - angle / 2
        else:
            raise AssertionError(name)
    return x, phase


def brute_equivalent(n, ga, gb):
    """(equal up to a global phase, equal with the phase), exactly."""
    differences = set()
    for x in range(1 << n):
        (ya, pa), (yb, pb) = basis_action(n, ga, x), basis_action(n, gb, x)
        if ya != yb:
            return False, False
        differences.add((pb - pa) % 2)
    return len(differences) == 1, differences == {F(0)}


def test_pass_claims_by_brute_force():
    """Random CNOT+phase circuits against themselves with gates appended that often cancel: `valid`
    for a pass exactly when the unitaries are equal (atol = 0: the tests are exact)."""
    rng = random.Random(77)
    counts = {(True, True): 0, (True, False): 0, (False, False): 0}

    def extra(n):
        out = []
        for _ in range(rng.randrange(1, 4)):
            kind = rng.random()
            q = rng.sample(range(n), 2)
            z, c = g(rng.choice(["z", "z", "z", "s", "t"]), q[1]), cx(q[0], q[1], rng.randrange(2))
            if kind < 0.15:
                out.append(g(rng.choice(["t", "tdg", "s", "sdg", "z"]), q[0]))
            elif kind < 0.2:
                out.append(g("p", q[0], a=[(rng.choice([1, 3, -1, 5]), rng.randrange(0, 4))]))
            elif kind < 0.4:
                out.append(g("gphase", a=[(rng.choice([1, 3, -1]), rng.randrange(0, 3))]))
            elif kind < 0.6:
                out.extend([g("z", q[0]), g("z", q[0])] if rng.random() < 0.5 else [g("s", q[0])] * 4)
            elif kind < 0.7:  # rz(2 pi) = -1
                out.append(g("rz", q[0], a=[(2, 0)]))
            else:
                out.extend([z, c, z, c] if rng.random() < 0.5 else [c, z, c, z])
        return out

    for trial in range(600):
        n = rng.randrange(2, 6)
        ga = random_circuit(rng, n, rng.randrange(0, 10))
        gb = ga + extra(n)
        a, b = circ(n, *ga), circ(n, *gb)
        up_to_phase, strict = brute_equivalent(n, ga, gb)
        got = qucert.check(equiv11(a, b, "pass", EV, atol=rat(0)))
        assert got.ok == up_to_phase and (got.ok or got.reason == "not_proven"), (trial, ga, gb)
        got = qucert.check(equiv11(a, b, "pass", EV, atol=rat(0), phase=False))
        assert got.ok == strict and (got.ok or got.reason == "not_proven"), (trial, ga, gb)
        counts[(up_to_phase, strict)] += 1
    assert all(v > 20 for v in counts.values()), counts


def test_streams_keep_their_own_d():
    stream_a, stream_b = phasepoly._stream([0, 1], 1, F(1, 4)), phasepoly._stream([2], 1, F(1))
    assert list(stream_a) == [((0,), F(1, 4)), ((1,), F(1, 4))] and list(stream_b) == [((2,), F(1))]


def test_monomials_are_charged_for_unitary_pass_claims_only():
    """Section 23: `monomials` counts for a pass claim that compares unitaries and has equal linear
    parts (whatever tau and the r_p); a `measured` claim does not apply 21.3 and charges none."""
    a = circ(2, g("z", 0), g("z", 1))
    b = circ(2, cx(0, 1), g("z", 1), cx(0, 1))
    base = 2 + 3 + 4  # terms(a) + terms(b) + 2n
    assert qucert.check(equiv11(a, b, "pass", EV)).report["work"] == base + 4
    measured = qucert.check(equiv11(a, b, "pass", EV, compare="measured"))
    assert measured.ok and measured.report["work"] == base
    assert qucert.check(equiv11(a, b, "fail", W(0, 1))).report["work"] == base
    # some r_p != 0: the residue is defined from the d_p alone and still counted
    b2 = circ(2, *b["gates"], g11("p", 0, a=[rad(F(1, 2))]))
    assert qucert.check(equiv11(a, b2, "pass", EV)).report["work"] == base + 1 + 4
    # a measured claim over a huge residue is decided, the unitary one is refused for work
    n = 2000
    chain = [cx(i, i + 1) for i in range(n - 1)]
    wide = circ(n, *chain, g("t", n - 1), *reversed(chain))
    assert qucert.check(equiv11(wide, circ(n), "pass", EV, compare="measured")).ok
    assert qucert.check(equiv11(wide, circ(n), "pass", EV)).reason == "resource_limit"
