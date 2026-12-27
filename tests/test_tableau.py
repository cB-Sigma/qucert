"""Section 20: Paulis, the Clifford-form table, SELECT, and the claims with stabilizer-tableau evidence."""

import itertools
import math
import random
from fractions import Fraction

import pytest

import qucert
from qucert import tableau
from qucert.gates import Circuit, parse_circuit, simulate
from qucert.ring import vadd, vnorm2
from helpers import ATOL, circ, equiv11, f64, g, g11, rad, rat, state11

EV = {"type": "stabilizer-tableau"}
PROBS = "probabilities"


def parsed(n, *gates):
    return parse_circuit(circ(n, *gates), "c", 10**6, True)


def rows(tab):
    """The tableau as a list of 2n Paulis (x, z, s) with x and z as bit masks over the qubits."""
    out = []
    for row in range(2 * tab.n):
        x = sum(((tab.X[q] >> row) & 1) << q for q in range(tab.n))
        z = sum(((tab.Z[q] >> row) & 1) << q for q in range(tab.n))
        out.append((x, z, ((tab.s0 >> row) & 1) + 2 * ((tab.s1 >> row) & 1)))
    return out


def run(n, *gates):
    tab = tableau.Tableau(n)
    tab.run(parsed(n, *gates).gates)
    return tab


def test_primitives_by_hand():
    # 20.1.  H: X -> Z, Z -> X, Y = iXZ -> i Z X = -Y.
    assert rows(run(1, g("h", 0))) == [(0, 1, 0), (1, 0, 0)]
    # S: X -> Y = i X Z, Z -> Z.
    assert rows(run(1, g("s", 0))) == [(1, 1, 1), (0, 1, 0)]
    # H then S (the circuit h; s): X -> Z -> Z, Z -> X -> Y.
    assert rows(run(1, g("h", 0), g("s", 0))) == [(0, 1, 0), (1, 1, 1)]
    # S then H: X -> Y -> -Y = -i X Z, Z -> X.
    assert rows(run(1, g("s", 0), g("h", 0))) == [(1, 1, 3), (1, 0, 0)]
    # CX(0, 1): X0 -> X0 X1, X1 -> X1, Z0 -> Z0, Z1 -> Z0 Z1.
    assert rows(run(2, g("x", 1, c=[(0, 1)]))) == [(3, 0, 0), (2, 0, 0), (0, 1, 0), (0, 3, 0)]
    # x: X -> X, Z -> -Z;  z: X -> -X;  y: both signs.
    assert rows(run(1, g("x", 0))) == [(1, 0, 0), (0, 1, 2)]
    assert rows(run(1, g("z", 0))) == [(1, 0, 2), (0, 1, 0)]
    assert rows(run(1, g("y", 0))) == [(1, 0, 2), (0, 1, 2)]
    # cz: X0 -> X0 Z1, X1 -> Z0 X1.
    assert rows(run(2, g("z", 1, c=[(0, 1)]))) == [(1, 2, 0), (2, 1, 0), (0, 1, 0), (0, 2, 0)]


def pauli_matrix(np, n, x, z, s):
    X, Z, I2 = np.array([[0, 1], [1, 0]]), np.array([[1, 0], [0, -1]]), np.eye(2)
    out = np.array([[1j**s]])
    for q in reversed(range(n)):  # qubit 0 is the least significant index bit
        factor = (X if (x >> q) & 1 else I2) @ (Z if (z >> q) & 1 else I2)
        out = np.kron(out, factor)
    return out


CLIFFORD_GATES = (
    [g(name, 0) for name in ("h", "s", "sdg", "z", "x", "y", "sx", "sxdg")]
    + [g("swap", 0, 1), g("swap", 1, 0), g("iswap", 0, 1), g("iswap", 1, 0)]
    + [g(name, 0, a=[(m, k)]) for name in ("p", "rz", "rx", "ry") for m, k in ((0, 0), (1, 1), (1, 0), (3, 1), (-1, 1), (5, 1), (-2, 0), (7, 0))]
    + [g("rzz", a, b, a=[(m, 1)]) for a, b in ((0, 1), (1, 0)) for m in (1, 3, -1)] + [g("rzz", 0, 1, a=[(1, 0)])]
    + [g("r", 0, a=[(m, 1), (j, 1)]) for m in range(-2, 3) for j in range(-1, 4) if m % 2 and j % 2]
    + [g("r", 0, a=[(1, 0), (1, 1)]), g("r", 0, a=[(1, 1), (0, 0)]), g("r", 0, a=[(1, 1), (1, 0)])]
    + [g("u", 0, a=[(a, 1 if a % 2 else 0), (b, 1 if b % 2 else 0), (c, 1 if c % 2 else 0)])
       for a in (0, 1, 2, 3) for b in (0, 1, 2, 3) for c in (0, 1, 2, 3)]
    + [g("u", 0, a=[(a // 2 if a % 2 == 0 else a, 0 if a % 2 == 0 else 1), (1, 1), (1, 0)]) for a in (-3, -2, 5)]
    + [g(name, t, c=[(c, v)]) for name in ("x", "y", "z") for c, t in ((0, 1), (1, 0)) for v in (0, 1)]
)  # fmt: skip


@pytest.mark.parametrize("gate", CLIFFORD_GATES, ids=lambda gate: str(gate)[:60])
def test_table_of_section_20_2_against_the_matrices(gate):
    """U P U^dagger for P = X_q, Z_q, from the float unitary of section 4, equals the Pauli of the tableau:
    the table's primitives are the gate up to a phase.  The same for the inverse of 20.4."""
    np = pytest.importorskip("numpy")
    from oracle import unitary

    n = 2
    U = unitary(circ(n, gate))
    circuit = parsed(n, gate)
    tab = tableau.Tableau(n)
    tab.run(circuit.gates)
    basis = [(1 << q, 0, 0) for q in range(n)] + [(0, 1 << q, 0) for q in range(n)]
    for before, after in zip(basis, rows(tab)):
        assert np.allclose(U @ pauli_matrix(np, n, *before) @ U.conj().T, pauli_matrix(np, n, *after)), (before, after)
    back = tableau.Tableau(n)
    back.run(circuit.gates)
    back.run(tableau.inverse(circuit.gates[0]))
    assert rows(back) == basis
    # and the inverse gates are the inverse matrix
    inv = np.eye(2**n)
    for item in tableau.inverse(circuit.gates[0]):
        raw = {"g": item.name, "q": list(item.targets)}
        if item.cmask:
            raw["c"] = [[c, (item.cval >> c) & 1] for c in range(n) if (item.cmask >> c) & 1]
        if item.angles:
            raw["a"] = [list(a) for a in item.angles]
        inv = unitary(circ(n, raw)) @ inv
    assert np.allclose(inv @ U, np.eye(2**n))


NOT_CLIFFORD_FORM = [
    g("t", 0), g("tdg", 0), g("p", 0, a=[(1, 2)]), g("rz", 0, a=[(1, 2)]), g("rx", 0, a=[(3, 2)]),
    g("u", 0, a=[(1, 1), (1, 2), (0, 0)]), g("r", 0, a=[(1, 1), (1, 3)]), g("rzz", 0, 1, a=[(1, 2)]),
    g("gphase", a=[(1, 1)], c=[(0, 1)]), g("gphase", a=[(1, 0)], c=[(0, 1)]), g("gphase", a=[(1, 2)], c=[(0, 0)]),
    g11("gphase", a=[rad(0.5)], c=[(0, 1)]), g("gphase", a=[(0, 0)], c=[(0, 1)]), g("h", 1, c=[(0, 1)]), g("s", 1, c=[(0, 1)]),
    g("swap", 0, 1, c=[(2, 1)]), g("x", 2, c=[(0, 1), (1, 1)]), g("z", 2, c=[(0, 1), (1, 0)]),
    g("p", 1, a=[(1, 0)], c=[(0, 1)]), g("rz", 1, a=[(1, 0)], c=[(0, 1)]), g("sx", 1, c=[(0, 1)]),
    g11("rz", 0, a=[rad(0.5)]), g11("p", 0, a=[{"rad": [0, 1]}]),
]  # fmt: skip


@pytest.mark.parametrize("gate", NOT_CLIFFORD_FORM, ids=lambda gate: str(gate)[:50])
def test_gates_outside_clifford_form(gate):
    a, b = circ(3, gate), circ(3, gate)
    result = qucert.check(equiv11(a, b, "pass", EV, scope="float"))
    assert (result.status, result.reason) == ("invalid", "gate_set")
    result = qucert.check(equiv11(circ(3), b, "fail", EV))
    assert (result.status, result.reason) == ("invalid", "gate_set")
    result = qucert.check(state11(circ(3), {"kind": "circuit", "circuit": "target", "logical_qubits": 3}, "pass", EV,
                                  qubits=[0, 1, 2], target_circuit=a))  # fmt: skip
    assert (result.status, result.reason) == ("invalid", "gate_set")


GLOBAL_PHASES = [g("gphase", a=[(0, 0)]), g("gphase", a=[(1, 1)]), g("gphase", a=[(1, 0)]), g("gphase", a=[(1, 2)]),
                 g("gphase", a=[(-3, 10)]), g("gphase", a=[(1, 3, f64(math.pi / 8))]), g11("gphase", a=[rad(1.1)]),
                 g11("gphase", a=[rad(math.pi / 4)]), g11("gphase", a=[rad(Fraction(-7, 2**40), with_f=False)]),
                 g11("gphase", a=[{"rad": [0, 1]}])]  # fmt: skip


@pytest.mark.parametrize("gate", GLOBAL_PHASES, ids=lambda gate: str(gate)[:50])
def test_an_uncontrolled_gphase_is_nothing_whatever_its_angle(gate):
    """20.2: `gphase(g)` without controls -> nothing, for every angle: no claim that a tableau
    proves depends on a global phase (up_to_global_phase is true or the claim is about probabilities)."""
    circuit = parsed(2, g("h", 0), gate)
    assert tableau.primitives(circuit.gates[1]) == [] and tableau.inverse(circuit.gates[1]) == []
    bell = [g("h", 0), g("x", 1, c=[(0, 1)])]
    a, b = circ(2, *bell), circ(2, gate, bell[0], gate, bell[1], gate)
    scope = "interpreted" if any(isinstance(x, list) and len(x) == 3 for x in gate["a"]) else "float"
    assert qucert.check(equiv11(a, b, "pass", EV, scope=scope)).ok
    assert qucert.check(equiv11(b, a, "pass", EV, compare="measured", scope=scope)).ok
    assert qucert.check(equiv11(a, b, "fail", EV)).reason == "not_proven"
    assert qucert.check(equiv11(a, circ(2, gate), "fail", EV)).ok  # still different circuits
    # a strict claim is not available with this evidence, with or without a gphase
    assert qucert.check(equiv11(a, b, "pass", EV, phase=False)).reason == "malformed"
    half = [rat("1/2"), rat("1/2")]
    probabilities = {"kind": PROBS, "entries": [[0, half[0]], [3, half[1]]]}
    assert qucert.check(state11(b, probabilities, "pass", EV, qubits=[0, 1], scope=scope)).ok
    target = {"kind": "circuit", "circuit": "target", "logical_qubits": 2}
    # in the main circuit, in the target circuit (whose inverse is run, 20.4), in both
    for main, other in ((b, a), (a, b), (b, b)):
        assert qucert.check(state11(main, target, "pass", EV, qubits=[0, 1], target_circuit=other, scope=scope)).ok
        assert qucert.check(state11(main, target, "fail", EV, qubits=[0, 1], target_circuit=other)).reason == "not_proven"
    assert qucert.check(state11(circ(2, gate), target, "fail", EV, qubits=[0, 1], target_circuit=b)).ok


def random_clifford(rng, n, length):
    gates = []
    for _ in range(length):
        gate = rng.choice(CLIFFORD_GATES)
        targets = len(gate["q"]) + len(gate.get("c", []))
        if targets > n:
            continue
        perm = rng.sample(range(n), n)
        new = dict(gate, q=[perm[q] for q in gate["q"]])
        if "c" in gate:
            new["c"] = [[perm[c], v] for c, v in gate["c"]]
        gates.append(new)
    return gates


def exact_state(n, gates):
    """Exact amplitudes by the 1.0 simulator: (scale, [|amp|^2 as ring vectors])."""
    circuit = parsed(n, *gates)
    N = 8
    e, amps = simulate(circuit, N, {0: [1, 0, 0, 0]})
    return e, amps


def test_select_against_exact_simulation():
    """SELECT probabilities of random Clifford states equal the exact outcome probabilities."""
    rng = random.Random(11)
    for trial in range(120):
        n = rng.randrange(1, 5)
        gates = random_clifford(rng, n, rng.randrange(0, 14))
        e, amps = exact_state(n, gates)
        norms = [vnorm2(v) if v is not None else [0, 0, 0, 0] for v in amps]
        assert all(v[1] == v[2] == v[3] == 0 for v in norms)  # stabilizer states: rational probabilities
        probs = [Fraction(v[0], 4**e) for v in norms]
        tab = tableau.Tableau(n)
        tab.run(parsed(n, *gates).gates)
        order = rng.sample(range(n), n)
        for outcome in range(2**n):
            state, p = tab.copy(), Fraction(1)
            for q in order:
                step = state.select(q, (outcome >> q) & 1)
                if step is None:
                    p = Fraction(0)
                    break
                p /= 2**step
                assert state.select(q, (outcome >> q) & 1) == 0  # now determined
                assert state.select(q, 1 - ((outcome >> q) & 1)) is None
            assert p == probs[outcome], (trial, gates, outcome)


def test_select_by_hand():
    # Bell pair: Z_0 random; then Z_1 determined and equal.
    tab = run(2, g("h", 0), g("x", 1, c=[(0, 1)]))
    assert tab.select(0, 1) == 1 and tab.select(1, 1) == 0 and tab.select(1, 0) is None
    # |1>: determined.
    tab = run(1, g("x", 0))
    assert tab.select(0, 0) is None and tab.select(0, 1) == 0
    # |+>: random, either outcome.
    assert run(1, g("h", 0)).select(0, 0) == 1 and run(1, g("h", 0)).select(0, 1) == 1


def ghz(n):
    return [g("h", 0)] + [g("x", i + 1, c=[(i, 1)]) for i in range(n - 1)]


def big(x):
    return x if x < 2**53 else str(x)


def test_state_claims_probabilities():
    n = 5
    target = {"kind": PROBS, "entries": [[0, [1, 2]], [2**n - 1, [1, 2]]]}
    assert qucert.check(state11(circ(n, *ghz(n)), target, "pass", EV, qubits=list(range(n)))).ok
    assert qucert.check(state11(circ(n, *ghz(n)), target, "fail", EV, qubits=list(range(n)))).reason == "not_proven"
    # a wrong distribution: TV distance 1/2
    wrong = {"kind": PROBS, "entries": [[0, [1, 2]], [1, [1, 2]]]}
    assert qucert.check(state11(circ(n, *ghz(n)), wrong, "fail", EV, qubits=list(range(n)))).ok
    assert qucert.check(state11(circ(n, *ghz(n)), wrong, "pass", EV, qubits=list(range(n)))).reason == "not_proven"
    # the threshold is exact: TV = 1/2, so pass iff atol >= 1/2
    for atol, verdict in (("1/2", "pass"), ("499999/1000000", "fail")):
        assert qucert.check(state11(circ(n, *ghz(n)), wrong, verdict, EV, qubits=list(range(n)), atol=rat(atol))).ok
        other = "fail" if verdict == "pass" else "pass"
        result = qucert.check(state11(circ(n, *ghz(n)), wrong, other, EV, qubits=list(range(n)), atol=rat(atol)))
        assert result.reason == "not_proven"
    # a subset, and the qubit order of the claim: qubits [4, 0] of x(0); h(1)
    c = circ(5, g("x", 0), g("h", 1))
    assert qucert.check(state11(c, {"kind": PROBS, "entries": [[2, [1, 1]]]}, "pass", EV, qubits=[4, 0])).ok
    assert qucert.check(state11(c, {"kind": PROBS, "entries": [[1, [1, 1]]]}, "pass", EV, qubits=[4, 0])).reason == "not_proven"
    assert qucert.check(state11(c, {"kind": PROBS, "entries": [[0, [1, 2]], [1, [1, 2]]]}, "pass", EV, qubits=[1])).ok
    # entries with probability 0 may be listed
    listed = {"kind": PROBS, "entries": [[0, [1, 2]], [1, [0, 1]], [2**n - 1, [1, 2]]]}
    assert qucert.check(state11(circ(n, *ghz(n)), listed, "pass", EV, qubits=list(range(n)))).ok


def test_state_claims_wide():
    n = 300
    target = {"kind": PROBS, "entries": [[0, [1, 2]], [big(2**n - 1), [1, 2]]]}
    result = qucert.check(state11(circ(n, *ghz(n)), target, "pass", EV, qubits=list(range(n)), scope="float"))
    assert result.ok and result.report["requires"] == ["wide"]
    # section 23: W = B(g, n_w) + sel * 4 n_w L(2 n_w) + Pq, sel = k * entries, Pq = 1 + 1 + 2 * 2 * L(2)
    words = 2 * n // 64 + 1
    assert result.report["work"] == (16 * n + 4 * n) * words + 2 * n * 4 * n * words + 6
    odd = {"kind": PROBS, "entries": [[1, [1, 2]], [big(2**n - 1), [1, 2]]]}
    assert qucert.check(state11(circ(n, *ghz(n)), odd, "pass", EV, qubits=list(range(n)))).reason == "not_proven"
    assert qucert.check(state11(circ(n, *ghz(n)), odd, "fail", EV, qubits=list(range(n)))).ok
    # outcomes are Integers: 2^53 and above must be strings, below must be numbers
    for entries in ([[0, [1, 2]], [2**n - 1, [1, 2]]], [["0", [1, 2]], [big(2**n - 1), [1, 2]]],
                    [[0, [1, 2]], [big(2**n), [1, 2]]], [[big(2**n - 1), [1, 2]], [0, [1, 2]]]):  # fmt: skip
        bad = {"kind": PROBS, "entries": entries}
        assert qucert.check(state11(circ(n, *ghz(n)), bad, "pass", EV, qubits=list(range(n)))).reason == "malformed"
    # a target circuit of 300 wires: the same GHZ state written the other way round
    other = [g("h", n - 1)] + [g("x", i, c=[(i + 1, 1)]) for i in reversed(range(n - 1))]
    tc = {"kind": "circuit", "circuit": "target", "logical_qubits": n}
    assert qucert.check(state11(circ(n, *ghz(n)), tc, "pass", EV, qubits=list(range(n)), target_circuit=circ(n, *other))).ok
    flipped = other + [g("z", 7)]  # (|0..0> - |1..1>)/sqrt(2): orthogonal
    assert qucert.check(state11(circ(n, *ghz(n)), tc, "fail", EV, qubits=list(range(n)), target_circuit=circ(n, *flipped))).ok
    assert qucert.check(state11(circ(n, *ghz(n)), tc, "pass", EV, qubits=list(range(n)),
                                target_circuit=circ(n, *flipped))).reason == "not_proven"  # fmt: skip


def test_state_claims_target_circuit_and_reduced_state():
    tc = {"kind": "circuit", "circuit": "target", "logical_qubits": 2}
    bell = [g("h", 0), g("x", 1, c=[(0, 1)])]
    # full register, compared in the order of `qubits`
    c = circ(2, g("h", 0), g("s", 0))  # (|0> + i|1>)/sqrt(2) on qubit 0
    t = circ(2, g("h", 1), g("s", 1))  # the same on its qubit 1
    assert qucert.check(state11(c, tc, "pass", EV, qubits=[1, 0], target_circuit=t)).ok
    assert qucert.check(state11(c, tc, "pass", EV, qubits=[0, 1], target_circuit=t)).reason == "not_proven"
    assert qucert.check(state11(c, tc, "fail", EV, qubits=[0, 1], target_circuit=t)).ok
    # reduced state: qubits 0, 1 of bell (x) |+> are the Bell state
    c3 = circ(3, *bell, g("h", 2))
    assert qucert.check(state11(c3, tc, "pass", EV, qubits=[0, 1], target_circuit=circ(2, *bell))).ok
    # qubits 0, 2: rho = I/2 (x) |+><+|; against |0>|+>: F = 1/2: neither pass nor fail below 1/2 ...
    t02 = circ(2, g("h", 1))
    for verdict in ("pass", "fail"):
        result = qucert.check(state11(c3, tc, verdict, EV, qubits=[0, 2], target_circuit=t02, atol=rat("1/2")))
        assert result.reason == "not_proven"
    # ... fail is proven when F = 1/2 < 1 - tau, pass when 1 - tau^2 <= 1/2
    assert qucert.check(state11(c3, tc, "fail", EV, qubits=[0, 2], target_circuit=t02, atol=rat("499/1000"))).ok
    assert qucert.check(state11(c3, tc, "pass", EV, qubits=[0, 2], target_circuit=t02, atol=rat("708/1000"))).ok
    assert qucert.check(state11(c3, tc, "pass", EV, qubits=[0, 2], target_circuit=t02, atol=rat("707/1000"))).reason == "not_proven"
    # structure: the target has exactly k wires, phase must be ignored, no vector target
    assert qucert.check(state11(c3, tc, "pass", EV, qubits=[0, 1], target_circuit=circ(3, *bell))).reason == "malformed"
    assert qucert.check(state11(c, tc, "pass", EV, qubits=[1, 0], target_circuit=t, phase=False)).reason == "malformed"
    vec = {"kind": "vector", "amplitudes": {"exponent": 0, "elements": [[[0, 1]], [], [], []]}}
    assert qucert.check(state11(circ(2), vec, "pass", EV, qubits=[0, 1])).reason == "malformed"
    assert qucert.check(state11(circ(2), {"kind": "tensor"}, "pass", EV, qubits=[0, 1])).reason == "target_kind"
    assert qucert.check(state11(circ(2), {"kind": PROBS, "entries": [[0, [1, 1]]]}, "pass",
                                {"type": "stabilizer-tableau", "note": 1}, qubits=[0, 1])).reason == "unknown_member"  # fmt: skip


def test_ancillas_and_leak():
    one = {"kind": PROBS, "entries": [[0, [1, 1]]]}
    # the ancilla (wire 1) ends in |0>: no leak
    clean = circ(2, g("x", 1), g("x", 1))
    assert qucert.check(state11(clean, one, "pass", EV, qubits=[0], logical=1)).ok
    # the ancilla is |+>: leak2 = 1/2, W = 1/2; p_0 = 1/2, TV sum = 1/2
    leaky = circ(2, g("h", 1))
    assert qucert.check(state11(leaky, one, "pass", EV, qubits=[0], logical=1)).reason == "not_proven"
    assert qucert.check(state11(leaky, one, "fail", EV, qubits=[0], logical=1)).ok
    # leak = sqrt(1/2) = 0.7071...: pass needs atol^2 >= 1/2
    assert qucert.check(state11(leaky, one, "pass", EV, qubits=[0], logical=1, atol=rat("70711/100000"))).ok
    assert qucert.check(state11(leaky, one, "fail", EV, qubits=[0], logical=1, atol=rat("7071/10000"))).ok
    # the ancilla is |1>: W = 0
    lost = circ(2, g("x", 1))
    assert qucert.check(state11(lost, one, "fail", EV, qubits=[0], logical=1)).ok
    tc = {"kind": "circuit", "circuit": "target", "logical_qubits": 1}
    assert qucert.check(state11(lost, tc, "fail", EV, qubits=[0], logical=1, target_circuit=circ(1))).ok
    assert qucert.check(state11(clean, tc, "pass", EV, qubits=[0], logical=1, target_circuit=circ(1))).ok
    # entangled with the ancilla, then post-selected: (|00> + |11>)/sqrt(2), keep ancilla 0: a = |0>/sqrt(2)
    ent = circ(2, g("h", 0), g("x", 1, c=[(0, 1)]))
    assert qucert.check(state11(ent, tc, "fail", EV, qubits=[0], logical=1, target_circuit=circ(1))).ok  # the leak
    # leak2 = 1/2 <= tau^2, W - tau^2 <= G = 1/2
    assert qucert.check(state11(ent, tc, "pass", EV, qubits=[0], logical=1, target_circuit=circ(1), atol=rat("71/100"))).ok


def test_equivalence_claims():
    cz, hcxh = circ(2, g("z", 1, c=[(0, 1)])), circ(2, g("h", 1), g("x", 1, c=[(0, 1)]), g("h", 1))
    assert qucert.check(equiv11(cz, hcxh, "pass", EV, scope="float")).ok
    assert qucert.check(equiv11(cz, hcxh, "pass", EV, compare="measured")).ok
    assert qucert.check(equiv11(cz, hcxh, "fail", EV)).reason == "not_proven"
    assert qucert.check(equiv11(cz, hcxh, "pass", EV, phase=False)).reason == "malformed"
    assert qucert.check(equiv11(cz, hcxh, "fail", EV, compare="measured")).reason == "malformed"
    cx = circ(2, g("x", 1, c=[(0, 1)]))
    assert qucert.check(equiv11(cz, cx, "pass", EV)).reason == "not_proven"
    assert qucert.check(equiv11(cz, cx, "fail", EV)).ok
    assert qucert.check(equiv11(cz, cx, "fail", EV, phase=False)).ok
    # s vs z: same up to a phase? no.  rz(pi/2) vs s: yes, up to a phase.
    s, rz = circ(1, g("s", 0)), circ(1, g("rz", 0, a=[(1, 1)]))
    assert qucert.check(equiv11(s, rz, "pass", EV)).ok
    assert qucert.check(equiv11(s, circ(1, g("z", 0)), "fail", EV)).ok
    # measured: a diagonal gate after the circuit does not change outcomes; before it, it can
    assert qucert.check(equiv11(circ(1, g("h", 0)), circ(1, g("h", 0), g("s", 0)), "pass", EV, compare="measured")).ok
    assert qucert.check(equiv11(circ(1, g("h", 0)), circ(1, g("s", 0), g("h", 0)), "pass", EV,
                                compare="measured")).reason == "not_proven"  # fmt: skip
    assert qucert.check(equiv11(circ(1, g("h", 0)), circ(1, g("h", 0), g("x", 0)), "pass", EV,
                                compare="measured")).reason == "not_proven"  # fmt: skip
    # the fail threshold: tau < sqrt(2 - sqrt(2)) = 0.76536686...
    assert qucert.check(equiv11(s, circ(1), "fail", EV, atol=rat("76536/100000"))).ok
    assert qucert.check(equiv11(s, circ(1), "fail", EV, atol=rat("76537/100000"))).reason == "not_proven"
    assert qucert.check(equiv11(s, circ(1), "fail", EV, atol=rat("3/2"))).reason == "not_proven"
    # width 0 and empty circuits
    assert qucert.check(equiv11(circ(0), circ(0, g("gphase", a=[(1, 1)])), "pass", EV)).ok
    assert qucert.check(equiv11(circ(0), circ(0), "fail", EV)).reason == "not_proven"
    assert qucert.check(equiv11(circ(1), circ(2), "pass", EV)).reason == "malformed"


def test_equivalence_agrees_with_exact_evidence():
    """Random Clifford pairs: the tableau verdict is the verdict of the 1.0 exact check."""
    from helpers import equiv

    rng = random.Random(3)
    agree = 0
    for trial in range(60):
        n = rng.randrange(1, 4)
        ga = random_clifford(rng, n, rng.randrange(0, 8))
        gb = list(ga) if rng.random() < 0.3 else random_clifford(rng, n, rng.randrange(0, 8))
        if rng.random() < 0.3:  # the same unitary written differently
            extra = random_clifford(rng, n, 3)
            gb = ga + extra + [x for item in reversed(extra) for x in to_raw(tableau.inverse(parsed(n, item).gates[0]))]
        a, b = circ(n, *ga), circ(n, *gb)
        tab = qucert.check(equiv11(a, b, "pass", EV)).ok
        exact = any(qucert.check(equiv(a, b, "pass", {"type": "phase", "power": j})).ok for j in range(8))
        assert tab == exact, (trial, ga, gb)
        assert qucert.check(equiv11(a, b, "fail", EV)).ok == (not exact)
        agree += exact
    assert 10 < agree < 50


def to_raw(gates):
    out = []
    for item in gates:
        raw = {"g": item.name, "q": list(item.targets)}
        if item.cmask:
            raw["c"] = [[c, (item.cval >> c) & 1] for c in range(item.cmask.bit_length()) if (item.cmask >> c) & 1]
        if item.angles:
            raw["a"] = [list(a) for a in item.angles]
        out.append(raw)
    return out


def test_wide_equivalence_and_work():
    n = 16384
    a = circ(n, g("z", n - 1, c=[(0, 1)]))
    b = circ(n, g("h", n - 1), g("x", n - 1, c=[(0, 1)]), g("h", n - 1))
    result = qucert.check(equiv11(a, b, "pass", EV, scope="float"))
    assert result.ok
    words = 2 * n // 64 + 1
    assert result.report["work"] == (32 * 1 + 4 * n) * words + (32 * 3 + 4 * n) * words
    assert qucert.check(equiv11(a, b, "pass", EV), limits=qucert.Limits(work_budget=result.report["work"])).ok
    refused = qucert.check(equiv11(a, b, "pass", EV), limits=qucert.Limits(work_budget=result.report["work"] - 1))
    assert (refused.status, refused.reason) == ("unsupported", "resource_limit")
    too_wide = equiv11(circ(n + 1), circ(n + 1), "pass", EV)
    assert qucert.check(too_wide).reason == "malformed"
