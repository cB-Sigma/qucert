"""Sections 18.1 to 18.3: TRIG, the fixed-point matrices and the error bound of the simulation."""

import math
import random
from fractions import Fraction

import pytest

from qucert import fixed
from qucert.gates import parse_circuit
from qucert.num import PI_HI, PI_LO
from helpers import circ, g11, rad

F = Fraction


def exact_cos_sin(r, d, bits):
    """Rational enclosures of cos and sin of r + pi d by an independent method: reduce with a
    rational pi, then Taylor with interval remainder; returns values good to 2^-bits."""
    pi = (PI_LO + PI_HI) / 2
    a = r + pi * d
    j = round(a / (pi / 2))
    x = a - j * pi / 2
    c = s = F(0)
    term, i = F(1), 0
    while abs(term) > F(1, 2 ** (bits + 8)):
        if i % 2 == 0:
            c += term * (-1) ** (i // 2)
        else:
            s += term * (-1) ** (i // 2)
        i += 1
        term = term * x / i
    return [(c, s), (-s, c), (-c, -s), (s, -c)][j % 4]


ANGLES = [(F(0), F(0)), (F(0), F(1, 2)), (F(0), F(1)), (F(0), F(3, 2)), (F(0), F(-1, 4)), (F(0), F(7, 8)),
          (F(3, 10), F(0)), (F(0.3), F(0)), (F(-5), F(0)), (F(100), F(1, 3 * 0 + 4)), (F(2**32 - 1), F(0)),
          (F(-(2**32) + 1), F(2**20 + 1, 2**24)), (F(1, 10**30), F(0)), (F(355, 113), F(-1)), (F(0), F(2**62 + 1, 2**24)),
          (F(11, 7), F(0)), (F(0.7853981633974483), F(0)), (F(-0.7853981633974483), F(1, 4))]  # fmt: skip


@pytest.mark.parametrize("p", [64, 128, 200, 384])
def test_trig_is_within_one_unit(p):
    for r, d in ANGLES:
        C, S = fixed.trig(r, d, p)
        c, s = exact_cos_sin(r, d, p + 40)
        assert abs(C - c * 2**p) <= 1 and abs(S - s * 2**p) <= 1, (r, d)
        assert abs(C * C + S * S - 4**p) <= 4 * 2**p + 2  # on the unit circle to within the rounding


def test_trig_exact_values_and_floats():
    p = 64
    one = 1 << p
    assert fixed.trig(F(0), F(0), p) == (one, 0)
    assert fixed.trig(F(0), F(1, 2), p) == (0, one)
    assert fixed.trig(F(0), F(1), p) == (-one, 0)
    assert fixed.trig(F(0), F(-1, 2), p) == (0, -one)
    assert fixed.trig(F(0), F(2**40), p) == (one, 0)  # nothing is reduced by the format, the method reduces
    rng = random.Random(1)
    for _ in range(300):
        x = rng.uniform(-50, 50)
        m, k = rng.randrange(-200, 200), rng.randrange(0, 8)
        C, S = fixed.trig(F(x), F(m, 2**k), p)
        a = x + math.pi * m / 2**k
        assert abs(C / one - math.cos(a)) < 1e-12 and abs(S / one - math.sin(a)) < 1e-12


def test_trig_precisions_agree():
    for r, d in ANGLES:
        hi = fixed.trig(r, d, 384)
        for p in (64, 128, 256):
            lo = fixed.trig(r, d, p)
            for a, b in zip(lo, hi):
                assert abs(a - (b >> (384 - p))) <= 2


def test_elementary_gates_and_eps():
    c = parse_circuit(circ(3, g11("u", 0, a=[rad(0.1), [1, 2], rad(0.3)]), g11("r", 1, a=[[1, 1], rad(0.5)]),
                           g11("h", 2), g11("gphase", a=[[1, 3]])), "c", 100, True)  # fmt: skip
    assert fixed.elementary_count(c) == 3 + 3 + 1 + 1
    assert fixed.eps(c, 64) == F(8 * (2**2 + 12), 2**64)  # ceil((3 + 1) / 2) = 2
    u, r = c.gates[0], c.gates[1]
    assert [name for name, _ in fixed.elementary(u)] == ["p", "ry", "p"]
    assert fixed.elementary(u)[0][1] == (F(0.3), 0) and fixed.elementary(u)[2][1] == (0, F(1, 4))
    assert fixed.elementary(r) == [("rz", (F(-0.5), 0)), ("rx", (0, F(1, 2))), ("rz", (F(0.5), 0))]
    for n, expected in ((0, 2), (1, 2), (2, 4), (3, 4), (4, 8), (16, 512)):
        one = parse_circuit(circ(n, g11("gphase", a=[[1, 0]])), "c", 100, True)
        assert fixed.eps(one, 64) == F(expected + 12, 2**64)


def test_exact_entries():
    p = 64
    one = 1 << p
    H = math.isqrt(1 << (2 * p - 1))
    assert H * H <= 1 << (2 * p - 1) < (H + 1) ** 2
    assert fixed._matrix("h", None, p) == [[(H, 0), (H, 0)], [(H, 0), (-H, 0)]]
    assert fixed._matrix("t", None, p)[1][1] == (H, H) and fixed._matrix("tdg", None, p)[1][1] == (H, -H)
    assert fixed._matrix("sx", None, p)[0] == [(one // 2, one // 2), (one // 2, -one // 2)]
    assert fixed._matrix("y", None, p) == [[(0, 0), (0, -one)], [(0, one), (0, 0)]]
    C, S = fixed.trig(F(3, 20), F(0), p)
    assert fixed._matrix("rz", (F(3, 10), F(0)), p) == [[(C, -S), (0, 0)], [(0, 0), (C, S)]]
    assert fixed._matrix("rx", (F(3, 10), F(0)), p) == [[(C, 0), (0, -S)], [(0, -S), (C, 0)]]
    assert fixed._matrix("ry", (F(3, 10), F(0)), p) == [[(C, 0), (-S, 0)], [(S, 0), (C, 0)]]
    C, S = fixed.trig(F(3, 10), F(0), p)
    assert fixed._matrix("p", (F(3, 10), F(0)), p) == [[(one, 0), (0, 0)], [(0, 0), (C, S)]]
    assert fixed._matrix("gphase", (F(3, 10), F(0)), p) == [[(C, S)]]


def test_simulation_is_within_eps_of_the_float_unitary():
    np = pytest.importorskip("numpy")
    from oracle import unitary

    rng = random.Random(5)
    names = ["x", "y", "z", "h", "s", "sdg", "t", "tdg", "sx", "sxdg", "swap", "iswap", "p", "rz", "rx", "ry",
             "rzz", "r", "u", "gphase"]  # fmt: skip
    from qucert.gates import VOCABULARY

    for trial in range(40):
        n = rng.randrange(1, 5)
        gates = []
        for _ in range(rng.randrange(1, 12)):
            name = rng.choice(names)
            targets, kinds = VOCABULARY[name]
            if targets > n:
                continue
            qubits = rng.sample(range(n), targets)
            rest = [q for q in range(n) if q not in qubits]
            controls = sorted((q, rng.randrange(2)) for q in rng.sample(rest, rng.randrange(len(rest) + 1)))
            angles = [rad(rng.uniform(-7, 7)) if rng.random() < 0.6 else [rng.randrange(-9, 9) | 1, rng.randrange(1, 5)]
                      for _ in kinds]  # fmt: skip
            gates.append(g11(name, *qubits, c=controls, a=angles))
        raw = circ(n, *gates)
        circuit = parse_circuit(raw, "c", 100, True)
        U = unitary(raw)
        p = 64
        x = rng.randrange(2**n)
        re, im = fixed.simulate(circuit, p, {x: (1 << p, 0)})
        mine = np.array([complex(a / 2**p, b / 2**p) for a, b in zip(re, im)])
        assert np.linalg.norm(mine - U[:, x]) < 1e-13, (trial, raw)
        # and far inside the proven bound, in exact arithmetic, against a 128-bit run
        re2, im2 = fixed.simulate(circuit, 128, {x: (1 << 128, 0)})
        diff2 = sum((F(a, 2**64) - F(b, 2**128)) ** 2 + (F(c, 2**64) - F(d, 2**128)) ** 2
                    for a, b, c, d in zip(re, re2, im, im2))  # fmt: skip
        bound = fixed.eps(circuit, 64) + fixed.eps(circuit, 128)
        assert diff2 <= bound * bound
