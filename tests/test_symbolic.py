"""Section 19: the relation, the degrees, the grid, and identities in the angles."""

from fractions import Fraction

import pytest

import qucert
from helpers import circ, equiv11, g, g11, rad, rat

F = Fraction


def SY(symbols, coefficients):
    return {"type": "symbolic", "symbols": [rat(F(w)) for w in symbols], "coefficients": coefficients}


def status(cert, **kw):
    result = qucert.check(cert, **kw)
    return result.status if result.ok else f"{result.status}:{result.reason}"


TH = F(0.3)
HALF = TH / 2


def test_h_rz_h_is_rx():
    a = circ(1, g("h", 0), g11("rz", 0, a=[rad(0.3)]), g("h", 0))
    b = circ(1, g11("rx", 0, a=[rad(0.3)]))
    ev = SY([HALF], [[1], [1]])
    for kw in (dict(phase=False), dict(phase=True), dict(compare="measured"), dict(phase=False, atol=rat(0), scope="float")):
        assert status(equiv11(a, b, "pass", ev, **kw)) == "valid", kw
    result = qucert.check(equiv11(a, b, "pass", ev, phase=False))
    # K = 1 - (-1) + 1 = 3, N_1 = 4, N* = 8; W = 3 * 2 * (S*(a) + S*(b))
    assert result.report["grid_points"] == 3 and result.report["grid_ring_order"] == 8
    assert result.report["work"] == 3 * 2 * ((3 + 1) * 2 * 4 * 4 + (1 + 1) * 2 * 4 * 4)
    # up to a phase: K = 2 + 2 + 1 = 5, N_1 = 8
    result = qucert.check(equiv11(a, b, "pass", ev))
    assert result.report["grid_points"] == 5 and result.report["grid_ring_order"] == 8
    assert status(equiv11(a, b, "fail", ev)) == "invalid:malformed"
    # the same symbol with other integer coefficients: the symbol is a quarter of the angle
    assert status(equiv11(a, b, "pass", SY([HALF / 2], [[2], [2]]), phase=False)) == "valid"
    assert status(equiv11(a, b, "pass", SY([HALF / 2, F(1, 7)], [[2, 0], [2, 0]]), phase=False)) == "valid"


def test_symbol_relation():
    a = circ(1, g("h", 0), g11("rz", 0, a=[rad(0.3)]), g("h", 0))
    b = circ(1, g11("rx", 0, a=[rad(0.3)]))
    for ev in (SY([HALF], [[2], [1]]), SY([HALF], [[1], [-1]]), SY([TH], [[1], [1]]), SY([HALF, F(1, 3)], [[1, 1], [1, 0]]),
               SY([HALF + F(1, 2**80)], [[1], [1]]), SY([F(0)], [[1], [1]])):  # fmt: skip
        assert status(equiv11(a, b, "pass", ev)) == "invalid:symbol_relation", ev
    # the relation is checked for every angle, also when the identity would hold
    assert status(equiv11(b, b, "pass", SY([HALF], [[1], [2]]))) == "invalid:symbol_relation"


def test_not_an_identity():
    # rz(0.3) rz(0.3) = rz(0.6) as an identity with one symbol ...
    a = circ(1, g11("rz", 0, a=[rad(0.3)]), g11("rz", 0, a=[rad(0.3)]))
    b = circ(1, g11("rz", 0, a=[{"rad": rat(2 * TH)}]))
    assert status(equiv11(a, b, "pass", SY([HALF], [[1], [1], [2]]), phase=False)) == "valid"
    # ... but not with independent symbols for the three angles
    ev = SY([HALF, HALF, TH], [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    assert status(equiv11(a, b, "pass", ev, phase=False)) == "invalid:not_proven"
    # rx(th) is not rz(th); rx(th) is not ry(th) up to a phase, but they are measured-equivalent? no:
    rx, ry, rz = (circ(1, g11(name, 0, a=[rad(0.3)])) for name in ("rx", "ry", "rz"))
    ev = SY([HALF], [[1], [1]])
    assert status(equiv11(rx, rz, "pass", ev)) == "invalid:not_proven"
    assert status(equiv11(rx, ry, "pass", ev)) == "invalid:not_proven"
    assert status(equiv11(rx, ry, "pass", ev, compare="measured")) == "invalid:not_proven"
    # p(th) = rz(th) up to a phase, and measured; not with the phase
    p, u1 = circ(1, g11("p", 0, a=[rad(0.3)])), circ(1, g11("u", 0, a=[[0, 0], [0, 0], rad(0.3)]))
    assert status(equiv11(p, rz, "pass", ev)) == "valid"
    assert status(equiv11(p, rz, "pass", ev, compare="measured")) == "valid"
    assert status(equiv11(p, rz, "pass", ev, phase=False)) == "invalid:not_proven"
    assert status(equiv11(p, u1, "pass", ev, phase=False)) == "valid"
    # measured: a diagonal after the circuit; h rz(th) vs h is measured-equal only as rz(th) h vs h
    h_rz, h = circ(1, g("h", 0), g11("rz", 0, a=[rad(0.3)])), circ(1, g("h", 0))
    rz_h = circ(1, g11("rz", 0, a=[rad(0.3)]), g("h", 0))
    assert status(equiv11(h_rz, h, "pass", SY([HALF], [[1]]), compare="measured")) == "valid"
    assert status(equiv11(rz_h, h, "pass", SY([HALF], [[1]]), compare="measured")) == "invalid:not_proven"
    assert status(equiv11(h_rz, h, "pass", SY([HALF], [[1]]))) == "invalid:not_proven"
    # an equivalence that holds for this value only (theta = 0) is not an identity
    zero = circ(1, g11("rx", 0, a=[{"rad": [0, 1]}]))
    assert status(equiv11(zero, circ(1), "pass", SY([F(0)], [[1]]), phase=False)) == "invalid:not_proven"
    assert status(equiv11(zero, circ(1), "pass", SY([F(1)], [[0]]), phase=False)) == "valid"  # coefficient 0: a constant


def test_identities_with_every_kind_of_angle():
    al, be, ga = F(0.3), F(-1.25), F(2.5)
    A, B, C = ({"rad": rat(x)} for x in (al, be, ga))
    syms = [al / 2, be / 2, ga / 2]
    I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    # u(th, phi, lam) = p(phi) ry(th) p(lam), phase included
    u = circ(1, g11("u", 0, a=[A, B, C]))
    prp = circ(1, g11("p", 0, a=[C]), g11("ry", 0, a=[A]), g11("p", 0, a=[B]))
    assert status(equiv11(u, prp, "pass", SY(syms, I3 + [I3[2], I3[0], I3[1]]), phase=False)) == "valid"
    wrong = circ(1, g11("p", 0, a=[B]), g11("ry", 0, a=[A]), g11("p", 0, a=[C]))
    assert status(equiv11(u, wrong, "pass", SY(syms, I3 + [I3[1], I3[0], I3[2]]), phase=False)) == "invalid:not_proven"
    # r(th, phi) = rz(phi) rx(th) rz(-phi)
    r = circ(1, g11("r", 0, a=[A, B]))
    rzs = circ(1, g11("rz", 0, a=[{"rad": rat(-be)}]), g11("rx", 0, a=[A]), g11("rz", 0, a=[B]))
    ev = SY(syms, [I3[0], I3[1], [0, -1, 0], I3[0], I3[1]])
    assert status(equiv11(r, rzs, "pass", ev, phase=False)) == "valid"
    # rzz(th) = cx rz(th) cx; controlled p symmetric; gphase(th) rz(th) ~ p(th) with the phase: p = gphase(th/2) rz
    rzz = circ(2, g11("rzz", 0, 1, a=[A]))
    cxs = circ(2, g("x", 1, c=[(0, 1)]), g11("rz", 1, a=[A]), g("x", 1, c=[(0, 1)]))
    assert status(equiv11(rzz, cxs, "pass", SY([al / 2], [[1], [1]]), phase=False)) == "valid"
    cp01, cp10 = circ(2, g11("p", 1, a=[A], c=[(0, 1)])), circ(2, g11("p", 0, a=[A], c=[(1, 1)]))
    assert status(equiv11(cp01, cp10, "pass", SY([al / 2], [[1], [1]]), phase=False)) == "valid"
    p = circ(1, g11("p", 0, a=[A]))
    gz = circ(1, g11("rz", 0, a=[A]), g11("gphase", a=[{"rad": rat(al / 2)}]))
    assert status(equiv11(p, gz, "pass", SY([al / 4], [[2], [2], [1]]), phase=False)) == "valid"
    # mixed with constants: rx(th) = h rz(th) h with an s sdg pair and a t^8
    a = circ(1, g("h", 0), g("t", 0), g11("rz", 0, a=[A]), g("tdg", 0), g("h", 0))
    assert status(equiv11(a, circ(1, g11("rx", 0, a=[A])), "pass", SY([al / 2], [[1], [1]]), phase=False)) == "valid"
    # two symbols, a larger grid: rz(a) rz(b) = rz(b) rz(a) and rx(a) rz(b) != rz(b) rx(a)
    ab = SY([al / 2, be / 2], [[1, 0], [0, 1], [0, 1], [1, 0]])
    assert status(equiv11(circ(1, g11("rz", 0, a=[A]), g11("rz", 0, a=[B])), circ(1, g11("rz", 0, a=[B]), g11("rz", 0, a=[A])), "pass", ab, phase=False)) == "valid"
    assert status(equiv11(circ(1, g11("rx", 0, a=[A]), g11("rz", 0, a=[B])), circ(1, g11("rz", 0, a=[B]), g11("rx", 0, a=[A])), "pass", ab)) == "invalid:not_proven"


def test_structure_and_limits():
    a = circ(1, g("h", 0), g11("rz", 0, a=[rad(0.3)]), g("h", 0))
    b = circ(1, g11("rx", 0, a=[rad(0.3)]))
    m = "invalid:malformed"
    for ev in ({"type": "symbolic", "symbols": [], "coefficients": []}, SY([HALF], [[1]]), SY([HALF], [[1], [1], [1]]),
               SY([HALF], [[1, 0], [1, 0]]), SY([HALF], [[1], ["1"]]), SY([HALF], [[1], [2**20 + 1]]),
               SY([HALF], [[1], [-(2**20) - 1]]), SY([HALF], [1, 1]), {"type": "symbolic", "symbols": [[3, 6]], "coefficients": [[1], [1]]},
               {"type": "symbolic", "symbols": [0.15], "coefficients": [[1], [1]]}, {"type": "symbolic", "symbols": [rat(HALF)]},
               {"type": "symbolic", "coefficients": [[1], [1]]}):  # fmt: skip
        assert status(equiv11(a, b, "pass", ev)) == m, ev
    assert status(equiv11(a, b, "pass", dict(SY([HALF], [[1], [1]]), grid=4))) == "unsupported:unknown_member"
    # at most 8 symbols; at most 4096 grid points; n <= 7
    nine = SY([HALF] + [F(1)] * 8, [[1] + [0] * 8] * 2)
    assert status(equiv11(a, b, "pass", nine)) == "unsupported:resource_limit"
    eight = SY([HALF] + [F(1)] * 7, [[1] + [0] * 7] * 2)
    assert status(equiv11(a, b, "pass", eight)) == "valid"
    big = circ(1, g11("rz", 0, a=[{"rad": rat(HALF * 2 * 2048)}]))
    assert status(equiv11(big, big, "pass", SY([HALF], [[2048], [2048]]), phase=False)) == "unsupported:resource_limit"  # K = 4097
    ok = circ(1, g11("rz", 0, a=[{"rad": rat(HALF * 2 * 500)}]))
    result = qucert.check(equiv11(ok, ok, "pass", SY([HALF], [[500], [500]]), phase=False))
    assert result.ok and result.report["grid_points"] == 1001 and result.report["grid_ring_order"] == 1024
    wide = circ(8, g11("rz", 0, a=[rad(0.3)]))
    assert status(equiv11(wide, wide, "pass", SY([HALF], [[1], [1]]))) == "unsupported:resource_limit"
    # no angle in radians at all: one grid point, an exact check; requires is then empty
    t2, s = circ(1, g("t", 0), g("t", 0)), circ(1, g("s", 0))
    result = qucert.check(equiv11(t2, s, "pass", SY([F(1)], []), phase=False))
    assert result.ok and result.report["grid_points"] == 1 and result.report["requires"] == []
    assert status(equiv11(t2, circ(1, g("z", 0)), "pass", SY([F(1)], []))) == "invalid:not_proven"
    # tau < 0 (scope float with a shifted angle and atol = 0): every pass test is false
    f = "3fe921fb54442d18"
    shifted = circ(1, g("rz", 0, a=[(1, 2, f)]))
    cert = equiv11(shifted, shifted, "pass", SY([F(1)], []), atol=rat(0), scope="float")
    assert status(cert) == "invalid:not_proven"
    assert status(equiv11(shifted, shifted, "pass", SY([F(1)], []), atol=rat(0))) == "valid"


def test_work_budget_boundary():
    a = circ(1, g("h", 0), g11("rz", 0, a=[rad(0.3)]), g("h", 0))
    b = circ(1, g11("rx", 0, a=[rad(0.3)]))
    cert = equiv11(a, b, "pass", SY([HALF], [[1], [1]]), phase=False)
    work = qucert.check(cert).report["work"]
    assert qucert.check(cert, limits=qucert.Limits(work_budget=work)).ok
    refused = qucert.check(cert, limits=qucert.Limits(work_budget=work - 1))
    assert (refused.status, refused.reason) == ("unsupported", "resource_limit")


def test_agrees_with_the_float_oracle_at_random_angle_values():
    """A symbolic pass is an identity: it must hold numerically for any values of the angles."""
    np = pytest.importorskip("numpy")
    import random

    from oracle import unitary

    rng = random.Random(4)
    pairs = [
        (lambda A, B: [g("h", 0), g11("rz", 0, a=[A]), g("h", 0)], lambda A, B: [g11("rx", 0, a=[A])], [[1, 0], [1, 0]]),
        (lambda A, B: [g11("rz", 0, a=[A]), g11("rz", 0, a=[B])], lambda A, B: [g11("rz", 0, a=[B]), g11("rz", 0, a=[A])],
         [[1, 0], [0, 1], [0, 1], [1, 0]]),
        (lambda A, B: [g11("ry", 0, a=[A])], lambda A, B: [g("sdg", 0), g11("rx", 0, a=[A]), g("s", 0)], [[1, 0], [1, 0]]),
        (lambda A, B: [g11("rx", 0, a=[A]), g11("ry", 0, a=[B])], lambda A, B: [g11("ry", 0, a=[B]), g11("rx", 0, a=[A])],
         [[1, 0], [0, 1], [0, 1], [1, 0]]),
    ]  # fmt: skip
    for build_a, build_b, coefficients in pairs:
        x, y = rng.uniform(-3, 3), rng.uniform(-3, 3)
        a, b = circ(1, *build_a(rad(x), rad(y))), circ(1, *build_b(rad(x), rad(y)))
        ok = qucert.check(equiv11(a, b, "pass", SY([F(x) / 2, F(y) / 2], coefficients), phase=False)).ok
        assert ok == np.allclose(unitary(a), unitary(b)), (a, b)
