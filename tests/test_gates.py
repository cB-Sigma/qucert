"""Gate matrices and simulation against matrices derived independently from
the table in section 4 (floating point, in the tests only)."""

import cmath
import math
import random

import pytest

from qucert import gates
from qucert.errors import Invalid, Unsupported
from qucert.gates import Gate, VOCABULARY, gate_matrix, parse_circuit, simulate

try:  # optional: only the floating-point cross-checks need it
    import numpy as np
except ImportError:
    np = None

needs_numpy = pytest.mark.skipif(np is None, reason="numpy is not installed")


def ring_value(entry, N):
    return sum(c * cmath.exp(2j * math.pi * j / N) for j, c in entry.items())


def exact_matrix(name, angles, N):
    h, rows = gate_matrix(name, angles, N)
    return np.array([[ring_value(e, N) for e in row] for row in rows]) / 2**h


def table_matrix(name, th=()):
    """Section 4, typed in again from the table with floats."""
    i = 1j
    e = cmath.exp
    r = 1 / math.sqrt(2)
    c, s = (math.cos(th[0] / 2), math.sin(th[0] / 2)) if th else (None, None)
    return np.array({
        "x": lambda: [[0, 1], [1, 0]],
        "y": lambda: [[0, -i], [i, 0]],
        "z": lambda: [[1, 0], [0, -1]],
        "h": lambda: [[r, r], [r, -r]],
        "s": lambda: [[1, 0], [0, i]],
        "sdg": lambda: [[1, 0], [0, -i]],
        "t": lambda: [[1, 0], [0, e(i * math.pi / 4)]],
        "tdg": lambda: [[1, 0], [0, e(-i * math.pi / 4)]],
        "sx": lambda: [[(1 + i) / 2, (1 - i) / 2], [(1 - i) / 2, (1 + i) / 2]],
        "sxdg": lambda: [[(1 - i) / 2, (1 + i) / 2], [(1 + i) / 2, (1 - i) / 2]],
        "swap": lambda: [[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]],
        "iswap": lambda: [[1, 0, 0, 0], [0, 0, i, 0], [0, i, 0, 0], [0, 0, 0, 1]],
        "p": lambda: [[1, 0], [0, e(i * th[0])]],
        "rz": lambda: [[e(-i * th[0] / 2), 0], [0, e(i * th[0] / 2)]],
        "rx": lambda: [[c, -i * s], [-i * s, c]],
        "ry": lambda: [[c, -s], [s, c]],
        "rzz": lambda: np.diag([e(-i * th[0] / 2), e(i * th[0] / 2), e(i * th[0] / 2), e(-i * th[0] / 2)]),
        "r": lambda: [[c, -i * e(-i * th[1]) * s], [-i * e(i * th[1]) * s, c]],
        "u": lambda: [[c, -e(i * th[2]) * s], [e(i * th[1]) * s, e(i * (th[1] + th[2])) * c]],
        "gphase": lambda: [[e(i * th[0])]],
    }[name](), dtype=complex)  # fmt: skip


def random_angle(rng, max_k=3):
    k = rng.randrange(max_k + 1)
    m = rng.randrange(-40, 41) if k == 0 else rng.randrange(-41, 41) | 1
    return m, k


def order_for(name, angles):
    log_n = 3
    for (m, k), kind in zip(angles, VOCABULARY[name][1]):
        if m:
            log_n = max(log_n, k + (1 if kind == "full" else 2))
    return 1 << log_n


def test_vocabulary_is_the_table():
    assert len(VOCABULARY) == 20
    assert {n for n, (t, _) in VOCABULARY.items() if t == 2} == {"swap", "iswap", "rzz"}
    assert [n for n, (t, _) in VOCABULARY.items() if t == 0] == ["gphase"]
    assert {n: len(a) for n, (_, a) in VOCABULARY.items() if a} == {
        "p": 1, "rz": 1, "rx": 1, "ry": 1, "rzz": 1, "r": 2, "u": 3, "gphase": 1}  # fmt: skip


@needs_numpy
@pytest.mark.parametrize("name", sorted(VOCABULARY))
def test_gate_matrix_matches_table(name):
    rng = random.Random(name)
    n_angles = len(VOCABULARY[name][1])
    for _ in range(40 if n_angles else 1):
        angles = tuple(random_angle(rng) for _ in range(n_angles))
        minimal = order_for(name, angles)
        for N in (minimal, 4 * minimal, 256):
            got = exact_matrix(name, angles, N)
            want = table_matrix(name, [math.pi * m / 2**k for m, k in angles])
            assert np.allclose(got, want, atol=1e-12), (name, angles, N)
            assert np.allclose(got @ got.conj().T, np.eye(len(got)), atol=1e-12)


@needs_numpy
def test_angles_are_not_reduced_mod_2pi():
    assert np.allclose(exact_matrix("rz", ((2, 0),), 8), -np.eye(2))  # rz(2 pi) = -1
    assert np.allclose(exact_matrix("rx", ((2, 0),), 8), -np.eye(2))
    assert np.allclose(exact_matrix("p", ((2, 0),), 8), np.eye(2))


def test_ring_too_small_is_an_error_not_a_wrong_matrix():
    with pytest.raises(ArithmeticError):
        gate_matrix("rz", ((1, 2),), 8)
    with pytest.raises(ArithmeticError):
        gate_matrix("p", ((1, 3),), 8)


def dense(n, gate, N):
    """Full 2^n matrix of a controlled gate, built column by column from section 4."""
    m = table_matrix(gate.name, [math.pi * a / 2**k for a, k in gate.angles])
    size = 1 << n
    out = np.zeros((size, size), dtype=complex)
    for x in range(size):
        if x & gate.cmask != gate.cval:
            out[x, x] = 1
            continue
        col = sum(((x >> q) & 1) << j for j, q in enumerate(gate.targets))
        rest = x & ~sum(1 << q for q in gate.targets)
        for row in range(len(m)):
            y = rest | sum(((row >> j) & 1) << q for j, q in enumerate(gate.targets))
            out[y, x] = m[row, col]
    return out


def random_gate(rng, n, names):
    name = rng.choice([g for g in names if VOCABULARY[g][0] <= n])
    n_targets, kinds = VOCABULARY[name]
    qubits = rng.sample(range(n), n)
    targets, others = qubits[:n_targets], sorted(qubits[n_targets:])
    controls = [q for q in others if rng.random() < 0.35]
    obj = {"g": name, "q": targets}
    if controls:
        obj["c"] = [[q, rng.randrange(2)] for q in controls]
    if kinds:
        obj["a"] = [list(random_angle(rng)) for _ in kinds]
    return obj


@needs_numpy
@pytest.mark.parametrize("seed", range(30))
def test_simulation_matches_dense_matrices(seed):
    rng = random.Random(seed)
    n = rng.randrange(1, 5)
    raw = {"num_qubits": n, "gates": [random_gate(rng, n, sorted(VOCABULARY)) for _ in range(rng.randrange(1, 25))],
           "sha256": "0" * 64}  # fmt: skip
    circuit = parse_circuit(raw, "c", 2**20)
    N = gates.ring_order([circuit])
    d = N // 2
    unitary = np.eye(1 << n, dtype=complex)
    for gate in circuit.gates:
        unitary = dense(n, gate, N) @ unitary
    for column in rng.sample(range(1 << n), min(3, 1 << n)):
        e, amps = simulate(circuit, N, {column: [1] + [0] * (d - 1)})
        got = np.array([0 if v is None else ring_value(dict(enumerate(v)), N) for v in amps]) / 2**e
        assert np.allclose(got, unitary[:, column], atol=1e-9)
        coefficients = [c for v in amps if v is not None for c in v]
        assert e == 0 or any(c % 2 for c in coefficients)  # canonical form
        assert all(v is None or any(v) for v in amps)


def test_many_hadamards_stay_small():
    raw = {"num_qubits": 1, "gates": [{"g": "h", "q": [0]}] * 2001, "sha256": "0" * 64}
    e, amps = simulate(parse_circuit(raw, "c", 2**20), 8, {0: [1, 0, 0, 0]})
    assert e == 1 and amps == [[0, 1, 0, -1], [0, 1, 0, -1]]


def test_ring_order_derivation():
    def order(*gate_list):
        return gates.ring_order([parse_circuit({"num_qubits": 2, "gates": list(gate_list), "sha256": "0" * 64}, "c", 99)])

    assert order() == 8 and order({"g": "t", "q": [0]}) == 8
    assert order({"g": "p", "q": [0], "a": [[1, 2]]}) == 8  # full, k = 2
    assert order({"g": "p", "q": [0], "a": [[1, 3]]}) == 16
    assert order({"g": "rz", "q": [0], "a": [[1, 2]]}) == 16  # half, k = 2
    assert order({"g": "rz", "q": [0], "a": [[1, 0]]}) == 8
    assert order({"g": "rz", "q": [0], "a": [[0, 0]]}, {"g": "gphase", "q": [], "a": [[0, 0]]}) == 8
    assert order({"g": "u", "q": [0], "a": [[1, 1], [1, 4], [0, 0]]}) == 32
    assert order({"g": "u", "q": [0], "a": [[0, 0], [0, 0], [1, 24]]}) == 2**25
    assert order({"g": "rzz", "q": [0, 1], "a": [[1, 24]]}) == 2**26


GOOD = {"g": "x", "q": [1], "c": [[0, 1], [2, 0]]}


@pytest.mark.parametrize("gate", [
    GOOD, {"g": "gphase", "q": [], "a": [[1, 3]]}, {"g": "swap", "q": [2, 0], "c": [[1, 0]]},
    {"g": "u", "q": [0], "a": [[1, 1], [0, 0], [-3, 2]]},
])  # fmt: skip
def test_gate_parsing_accepts(gate):
    parse_circuit({"num_qubits": 3, "gates": [gate], "sha256": "0" * 64}, "c", 10)


@pytest.mark.parametrize("gate,code", [
    ({"g": "cx", "q": [0, 1]}, "unknown_gate"),
    ({"g": "X", "q": [0]}, "unknown_gate"),
    ({"g": "x", "q": [0], "params": []}, "unknown_member"),
    ({"g": 5, "q": [0]}, "malformed"),
    ({"g": ["x"], "q": [0]}, "malformed"),
    ({"q": [0]}, "malformed"),
    ({"g": "x"}, "malformed"),
    ("x", "malformed"),
    ({"g": "x", "q": [3]}, "malformed"),
    ({"g": "x", "q": [-1]}, "malformed"),
    ({"g": "x", "q": [True]}, "malformed"),
    ({"g": "x", "q": ["0"]}, "malformed"),
    ({"g": "x", "q": 0}, "malformed"),
    ({"g": "x", "q": [0, 1]}, "malformed"),
    ({"g": "x", "q": []}, "malformed"),
    ({"g": "swap", "q": [1, 1]}, "malformed"),
    ({"g": "gphase", "q": [0], "a": [[1, 0]]}, "malformed"),
    ({"g": "x", "q": [0], "c": []}, "malformed"),
    ({"g": "x", "q": [0], "c": [[0, 1]]}, "malformed"),
    ({"g": "x", "q": [0], "c": [[2, 1], [1, 1]]}, "malformed"),
    ({"g": "x", "q": [0], "c": [[1, 1], [1, 0]]}, "malformed"),
    ({"g": "x", "q": [0], "c": [[1, 2]]}, "malformed"),
    ({"g": "x", "q": [0], "c": [[1, True]]}, "malformed"),
    ({"g": "x", "q": [0], "c": [[1]]}, "malformed"),
    ({"g": "x", "q": [0], "c": [[3, 1]]}, "malformed"),
    ({"g": "x", "q": [0], "c": {"1": 1}}, "malformed"),
    ({"g": "x", "q": [0], "a": []}, "malformed"),
    ({"g": "x", "q": [0], "a": [[1, 0]]}, "malformed"),
    ({"g": "rz", "q": [0]}, "malformed"),
    ({"g": "rz", "q": [0], "a": []}, "malformed"),
    ({"g": "rz", "q": [0], "a": [[1, 0], [1, 0]]}, "malformed"),
    ({"g": "rz", "q": [0], "a": [[2, 1]]}, "malformed"),
    ({"g": "u", "q": [0], "a": [[1, 0], [1, 0]]}, "malformed"),
])  # fmt: skip
def test_gate_parsing_rejects(gate, code):
    with pytest.raises((Invalid, Unsupported)) as info:
        parse_circuit({"num_qubits": 3, "gates": [gate], "sha256": "0" * 64}, "c", 10)
    assert info.value.code == code


def test_gate_dataclass_is_plain():
    gate = parse_circuit({"num_qubits": 3, "gates": [GOOD], "sha256": "0" * 64}, "c", 10).gates[0]
    assert gate == Gate("x", (1,), 0b101, 0b001, (), ())
