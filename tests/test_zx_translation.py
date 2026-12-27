"""Section 31: the translation of a gate list into a diagram.  For every gate of the vocabulary, without
and with controls (open controls too), the map of the translated diagram (evaluated by the test's own
code from section 30.3) equals the gate's matrix (section 4) up to a non-zero factor; and so does the
translation of the inverse of 20.4 with the inverse matrix.  Also the vertex numbering, the work of the
primitives, and the limits on the gate set and on the vertices the translation makes."""

import itertools
import random
from fractions import Fraction

import pytest

from qucert import gates as qgates
from qucert import zx
from qucert.errors import Invalid, Unsupported
from zxeval import dagger, evaluate, gate_unitary, ratio

VOCABULARY = {  # name: (targets, angles)
    "x": (1, 0), "y": (1, 0), "z": (1, 0), "h": (1, 0), "s": (1, 0), "sdg": (1, 0), "t": (1, 0),
    "tdg": (1, 0), "sx": (1, 0), "sxdg": (1, 0), "swap": (2, 0), "iswap": (2, 0), "p": (1, 1),
    "rz": (1, 1), "rx": (1, 1), "ry": (1, 1), "rzz": (2, 1), "r": (1, 2), "u": (1, 3), "gphase": (0, 1),
}  # fmt: skip
assert set(VOCABULARY) == set(qgates.VOCABULARY)


def random_angle(rng):
    if rng.random() < 0.5:
        k = rng.randint(0, 4)
        m = rng.choice([1, -1, 3, -3, 5, 7]) if k else rng.choice([0, 1, -1, 2, 3])
        return [m, k]
    num = rng.randint(-2**20, 2**20) | 1
    return {"rad": [num, 2**18]}


def make_gate(name, wires, controls, rng):
    """A gate dict (section 4) on `wires` (targets first, then the controls), parsed by qucert."""
    n_targets, n_angles = VOCABULARY[name]
    gate = {"g": name, "q": wires[:n_targets]}
    if controls:
        gate["c"] = sorted([q, v] for q, v in zip(wires[n_targets:], controls))
    if n_angles:
        gate["a"] = [random_angle(rng) for _ in range(n_angles)]
    return gate


def translated_map(n, ops):
    charged = []
    d, _ = zx.translate(ops, n, charged.append, 2**22)
    return evaluate(d.n, d.adj, d.phase), sum(charged), d


def proportional(A, B):
    c = ratio(A, B)
    return c is not None and c != 0


CASES = []
for name in sorted(VOCABULARY):
    for count in range(3):
        for values in itertools.product((1, 0), repeat=count):
            CASES.append((name, values))


@pytest.mark.parametrize("name,controls", CASES)
def test_gate_translation(name, controls):
    rng = random.Random(f"{name}{controls}")
    n_targets = VOCABULARY[name][0]
    k = n_targets + len(controls)
    for trial in range(3):
        n = k + (trial == 2)  # an idle wire in the last trial
        if n == 0:
            n = 1
        wires = rng.sample(range(n), k)
        gate = make_gate(name, wires, controls, rng)
        parsed = qgates._parse_gate(gate, n, "gate", True)
        U = gate_unitary(gate, n)
        D, _, _ = translated_map(n, [zx.gate_ops(parsed)])
        assert proportional(D, U), (gate, ratio(D, U))
        inverse = zx.inverse_ops(zx.gate_ops(parsed))
        D_inv, _, _ = translated_map(n, inverse)
        assert proportional(D_inv, dagger(U)), gate
        # the gate followed by its inverse: the identity, up to a factor
        D_id, _, _ = translated_map(n, [zx.gate_ops(parsed)] + inverse)
        assert proportional(D_id, [[1 if r == c else 0 for c in range(1 << n)] for r in range(1 << n)])


@pytest.mark.parametrize("name", ["x", "z", "p", "rz", "gphase", "u", "rzz", "swap"])
def test_gate_translation_many_controls(name):
    """Up to 4 controls for the gates on one wire (a phase product of 5 wires), fewer for two."""
    rng = random.Random(name)
    n_targets = VOCABULARY[name][0]
    count = 4 if n_targets < 2 else 3
    if name == "gphase":
        count = 5
    controls = [rng.randint(0, 1) for _ in range(count)]
    n = n_targets + count
    gate = make_gate(name, list(range(n)), controls, rng)
    parsed = qgates._parse_gate(gate, n, "gate", True)
    D, _, _ = translated_map(n, [zx.gate_ops(parsed)])
    assert proportional(D, gate_unitary(gate, n)), gate


def test_random_gate_lists():
    """Short random circuits of the whole vocabulary on 3 wires."""
    rng = random.Random(99)
    names = sorted(VOCABULARY)
    for _ in range(25):
        n = 3
        gate_list, ops = [], []
        for _ in range(rng.randint(1, 5)):
            name = rng.choice(names)
            nt = VOCABULARY[name][0]
            count = rng.randint(0, n - nt)
            wires = rng.sample(range(n), nt + count)
            gate = make_gate(name, wires, [rng.randint(0, 1) for _ in range(count)], rng)
            gate_list.append(gate)
            ops.append(zx.gate_ops(qgates._parse_gate(gate, n, "gate", True)))
        U = [[1 if r == c else 0 for c in range(8)] for r in range(8)]
        from zxeval import matmul

        for gate in gate_list:
            U = matmul(gate_unitary(gate, n), U)
        D, _, _ = translated_map(n, ops)
        assert proportional(D, U), gate_list


def test_vertex_numbering_toffoli():
    """31.3: x with controls 0, 1 on target 2 is H(2), PHASE(pi; {0, 1, 2}), H(2): seven GADGETs in the
    order j = 1 .. 7, each new vertex numbered by the counter."""
    n = 3
    gate = qgates._parse_gate({"g": "x", "q": [2], "c": [[0, 1], [1, 1]]}, n, "gate", True)
    charged = []
    d, made = zx.translate([zx.gate_ops(gate)], n, charged.append, 2**22)
    q4, mq4 = (Fraction(0), Fraction(1, 4)), (Fraction(0), Fraction(7, 4))
    assert made == 11 and d.next == 6 + 11
    assert d.phase == {6: q4, 7: q4, 8: zx.ZERO, 9: mq4, 10: q4, 11: zx.ZERO, 12: mq4, 13: zx.ZERO, 14: mq4,
                       15: zx.ZERO, 16: q4}  # fmt: skip
    edges = {(min(u, v), max(u, v), kind) for u, nbrs in d.adj.items() for v, kind in nbrs.items()}
    assert edges == {
        (0, 6, 0), (1, 7, 0), (2, 10, 1),  # the inputs
        (8, 9, 1), (6, 8, 1), (7, 8, 1),  # j = 3: {0, 1}
        (11, 12, 1), (6, 11, 1), (10, 11, 1),  # j = 5: {0, 2}
        (13, 14, 1), (7, 13, 1), (10, 13, 1),  # j = 6: {1, 2}
        (15, 16, 1), (6, 15, 1), (7, 15, 1), (10, 15, 1),  # j = 7
        (3, 6, 0), (4, 7, 0), (5, 10, 1),  # the outputs
    }
    # work: 2 H, three Z (1 each), three gadgets of 2 wires (4 each), one of 3 (5)
    assert charged and sum(charged) == 2 + 3 + 12 + 5


def test_primitive_work():
    """Section 34: 1 for H, Z, CZ, SWAP; |T| + 2 for a GADGET of two or more wires; an open control
    costs 3 before and 3 after."""
    def work(gate, n):
        parsed = qgates._parse_gate(gate, n, "gate", True)
        charged = []
        zx.translate([zx.gate_ops(parsed)], n, charged.append, 2**22)
        return sum(charged)

    assert work({"g": "h", "q": [0]}, 1) == 1
    assert work({"g": "t", "q": [0]}, 1) == 1
    assert work({"g": "x", "q": [0]}, 1) == 3
    assert work({"g": "y", "q": [0]}, 1) == 5
    assert work({"g": "x", "q": [1], "c": [[0, 1]]}, 2) == 3  # CX
    assert work({"g": "x", "q": [1], "c": [[0, 0]]}, 2) == 3 + 6
    assert work({"g": "z", "q": [1], "c": [[0, 1]]}, 2) == 1  # CZ
    assert work({"g": "s", "q": [1], "c": [[0, 1]]}, 2) == 1 + 1 + 4  # PHASE of 2 wires
    assert work({"g": "swap", "q": [0, 1]}, 2) == 1
    assert work({"g": "iswap", "q": [0, 1]}, 2) == 4
    assert work({"g": "rzz", "q": [0, 1], "a": [[1, 2]]}, 2) == 4
    assert work({"g": "gphase", "q": [], "a": [[1, 2]]}, 1) == 0
    assert work({"g": "gphase", "q": [], "a": [[1, 2]], "c": [[0, 1]]}, 1) == 1
    assert work({"g": "u", "q": [0], "a": [[1, 2], [1, 3], [1, 4]]}, 1) == 7


def test_gate_set_and_spider_limit():
    """31.3: a phase product of more than 6 wires is outside the gate set; 34: the vertices the
    translation makes are limited."""
    tr = zx.Translation(7, lambda w: None, 2**22)
    with pytest.raises(Invalid) as info:
        tr.PHASE((Fraction(0), Fraction(1)), range(7))
    assert info.value.code == "gate_set"
    assert zx.largest_phase_product("x", 5) == 6 and zx.largest_phase_product("x", 6) == 7
    assert zx.largest_phase_product("swap", 4) == 6 and zx.largest_phase_product("swap", 5) == 7
    assert zx.largest_phase_product("iswap", 0) == 0 and zx.largest_phase_product("z", 1) == 0
    assert zx.largest_phase_product("gphase", 6) == 6 and zx.largest_phase_product("gphase", 7) == 7
    tr = zx.Translation(1, lambda w: None, 3)
    tr.Z((Fraction(0), Fraction(1)), 0)
    tr.H(0)
    tr.Z((Fraction(0), Fraction(1)), 0)
    tr.H(0)
    tr.Z((Fraction(0), Fraction(1)), 0)
    tr.H(0)
    with pytest.raises(Unsupported) as info:
        tr.Z((Fraction(0), Fraction(1)), 0)
    assert info.value.code == "resource_limit"
