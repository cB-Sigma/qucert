"""Hostile input: fuzzing and the resource limits of section 11."""

import copy
import math
import json
import random
from fractions import Fraction

import pytest

import qucert
from qucert import Limits
from helpers import ATOL, EXAMPLES, circ, equiv, g, load, rat, seal, state, vector

FILES = sorted(EXAMPLES.rglob("*.json"))
ALLOWED = {
    "valid": {None},
    "invalid": {"malformed", "hash_mismatch", "source_mismatch", "angle_rule", "ring_order", "not_proven",
                "gate_set", "symbol_relation", "source_profile", "rewrite_step"},
    "unsupported": {"version", "unknown_member", "unknown_gate", "claim_type", "evidence_type", "target_kind",
                    "angle_rule_name", "resource_limit", "feature", "undecided", "rewrite_rule"},
}  # fmt: skip


def sane(result):
    assert result.reason in ALLOWED[result.status], (result.status, result.reason, result.message)
    json.dumps(result.to_json())
    return result


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.name)
def test_fuzz_bytes(path):
    data = path.read_bytes().rstrip()
    rng = random.Random(path.name)
    for cut in list(range(0, len(data), 7)) + [len(data) - 1]:
        assert sane(qucert.check(data[:cut])).status == "invalid"
    for _ in range(1500):
        mutated = bytearray(data)
        for _ in range(rng.randrange(1, 4)):
            op, pos = rng.randrange(4), rng.randrange(len(mutated))
            if op == 0:
                mutated[pos] = rng.randrange(256)
            elif op == 1:
                del mutated[pos : pos + rng.randrange(1, 8)]
            elif op == 2:
                mutated[pos:pos] = bytes(rng.randrange(256) for _ in range(rng.randrange(1, 4)))
            else:
                mutated[pos:pos] = rng.choice([b"[", b"{", b'"', b"1e9", b"-", b"\\", b"}", b"]", b",", b"null", b"NaN"])
        result = sane(qucert.check(bytes(mutated)))
        # the hash covers everything: a mutated file is valid only if it parses to the same value
        if result.ok:
            assert json.loads(mutated) == json.loads(data)


JUNK = [None, True, False, 0, 1, -1, 2**53 - 1, "", "a", "state", "pass", "1.0", "x", [], {}, [[]], [0, 1], [1, 2],
        {"type": "state"}, {"kind": "vector"}, "9" * 30, "3fe921fb54442d18", [[0, 1]], {"a": 1},
        "1.1", {"rad": [1, 3]}, {"rad": [1, 2], "f": "3fe0000000000000"}, ["wide"], 64, 128, 16384, {"type": "interval"},
        {"type": "phase-polynomial"}, {"type": "stabilizer-tableau"}, "OPENQASM 2.0;\nqreg q[1];\nh q;\n", [1, 1],
        {"x": 0, "y": 1}, {"x": 0, "y": 1, "s": 0}, "h", "rz", "u"]  # fmt: skip


def random_json(rng, depth=0):
    if depth > 3 or rng.random() < 0.4:
        return copy.deepcopy(rng.choice(JUNK))
    if rng.random() < 0.5:
        return [random_json(rng, depth + 1) for _ in range(rng.randrange(4))]
    keys = ["type", "kind", "g", "q", "c", "a", "num_qubits", "gates", "sha256", "claim", "evidence", "circuits",
            "qucert_version", "angle_rule", "ring_order", "exponent", "elements", "power", "x", "y", "s",
            "requires", "rad", "f", "text", "source", "precision", "phase", "witness", "symbols", "coefficients"]
    return {rng.choice(keys): random_json(rng, depth + 1) for _ in range(rng.randrange(5))}


def test_fuzz_structure():
    """Replace random subtrees of valid certificates by junk, hashes recomputed,
    so the mutation reaches the code behind the hash check."""
    rng = random.Random(7)
    base = [json.loads(p.read_text()) for p in FILES]
    seen = set()
    for _ in range(6000):
        cert = copy.deepcopy(rng.choice(base))
        for _ in range(rng.randrange(1, 3)):
            node = cert
            while True:
                keys = list(node) if isinstance(node, dict) else list(range(len(node)))
                if not keys:
                    break
                key = rng.choice(keys)
                if isinstance(node[key], (dict, list)) and node[key] and rng.random() < 0.75:
                    node = node[key]
                    continue
                node[key] = random_json(rng)
                break
        if rng.random() < 0.9:
            seal(cert)
        result = sane(qucert.check(cert))
        seen.add((result.status, result.reason))
    assert len(seen) >= 8, seen


def test_fuzz_top_level_values():
    rng = random.Random(8)
    for value in JUNK + [random_json(rng) for _ in range(2000)]:
        sane(qucert.check(json.dumps(value).encode()))
    for data in (b"", b"\x00", b"\xff\xfe", b"{}", b"[]", b"null", b'{"qucert_version":"1.0"}', b" " * 1000,
                 b'{"sha256":' * 40, bytes(range(256))):
        assert sane(qucert.check(data)).status == "invalid"


def test_random_gate_lists_never_crash():
    rng = random.Random(9)
    names = ["x", "y", "z", "h", "s", "sdg", "t", "tdg", "sx", "sxdg", "swap", "iswap", "p", "rz", "rx", "ry", "rzz",
             "r", "u", "gphase", "cx"]  # fmt: skip
    for _ in range(1500):
        n = rng.randrange(0, 4)
        gates = []
        for _ in range(rng.randrange(6)):
            gate = {"g": rng.choice(names), "q": [rng.randrange(-1, 4) for _ in range(rng.randrange(3))]}
            if rng.random() < 0.4:
                gate["c"] = [[rng.randrange(-1, 4), rng.randrange(3)] for _ in range(rng.randrange(3))]
            if rng.random() < 0.6:
                gate["a"] = [[rng.randrange(-9, 9), rng.randrange(-1, 5)] for _ in range(rng.randrange(4))]
            gates.append(gate)
        a = {"num_qubits": n, "gates": gates, "sha256": ""}
        cert = equiv(a, copy.deepcopy(a), "pass", {"type": "phase", "power": 0}, ring_order=rng.choice([8, 16, 32, 64]))
        result = sane(qucert.check(cert))
        if result.ok:  # a circuit always equals itself
            assert result.report["ring_order"] == cert["ring_order"]
        else:
            assert result.reason in ("malformed", "unknown_gate", "ring_order")


# -- limits -------------------------------------------------------------------------

EV0 = {"type": "phase", "power": 0}


def reason(cert, **kw):
    result = sane(qucert.check(cert, **kw))
    return result.status if result.ok else f"{result.status}:{result.reason}"


def test_file_size_limit():
    data = (EXAMPLES / "bell-state-pass.json").read_bytes()
    assert qucert.check(data, limits=Limits(max_file_bytes=len(data))).ok
    assert reason(data, limits=Limits(max_file_bytes=len(data) - 1)) == "unsupported:resource_limit"
    assert reason(EXAMPLES / "bell-state-pass.json", limits=Limits(max_file_bytes=100)) == "unsupported:resource_limit"


def test_nesting_depth_limit():
    cert = load("bell-state-pass.json")
    deep = 1
    for _ in range(30):  # the members of context are at depth 3, so this value reaches depth 32
        deep = [deep]
    cert["context"]["deep"] = deep
    assert qucert.check(json.dumps(seal(cert)).encode()).ok
    cert["context"]["deep"] = [deep]
    assert reason(json.dumps(seal(cert)).encode()) == "invalid:malformed"
    assert reason(b'{"context":' + b"[" * 100_000 + b"]" * 100_000 + b"}") == "invalid:malformed"


def test_integer_string_limit_and_big_numbers():
    big = "1" + "0" * 4999  # 5000 characters
    ok = state(circ(1), vector([[[0, big]], []]), "pass", qubits=[0])
    assert qucert.check(ok).ok
    too_long = state(circ(1), vector([[[0, "1" + "0" * 5000]], []]), "pass", qubits=[0])
    assert reason(too_long) == "invalid:malformed"
    huge_atol = state(circ(1), vector([[[0, 1]], []]), "pass", qubits=[0], atol=["1" + "0" * 4998 + "1", big])
    assert qucert.check(huge_atol).ok  # report must not choke on long integers
    raw = json.dumps(ok).replace(f'"{big}"', big).encode()  # the same number as a JSON number
    assert reason(raw) == "invalid:malformed"


def test_gate_count_limit():
    many = circ(1, *[g("t", 0)] * 16)
    cert = equiv(many, circ(1), "pass", EV0)
    assert qucert.check(cert).ok
    assert qucert.check(cert, limits=Limits(max_gates=16)).ok
    assert reason(cert, limits=Limits(max_gates=15)) == "unsupported:resource_limit"
    assert Limits().max_gates == 2**20


def test_num_qubits_limit():
    assert reason(equiv(circ(65), circ(65), "pass", EV0)) == "invalid:malformed"
    assert reason(equiv(circ(64), circ(64), "pass", EV0)) == "unsupported:resource_limit"
    assert reason(equiv(circ(64), circ(64), "fail", {"type": "witness", "x": 0, "y": 0, "s": 0})) == "unsupported:resource_limit"
    assert reason(state(circ(64), vector([[[0, 1]], []]), "pass", qubits=[0])) == "unsupported:resource_limit"


def test_simulation_limits():
    """2^n d <= 2^22 and 2^n d^2 <= 2^26 for a state; 4^n for a unitary."""
    witness = {"type": "witness", "x": 0, "y": 1, "s": 0}

    def state_run(n, k=None):  # a fail claim runs two state simulations of n wires
        a = circ(n, g("z", 0)) if k is None else circ(n, g("z", 0), g("p", 0, a=[(1, k)]))
        return reason(equiv(a, circ(n), "fail", witness, ring_order=8 if k is None else 2 ** (k + 1)))

    assert state_run(14) == "valid"
    assert state_run(15) == "unsupported:resource_limit"  # n <= 14 for a state simulation
    assert state_run(21) == "unsupported:resource_limit"  # also 2^21 * 4 > 2^22
    assert state_run(2, k=11) == "valid"  # d = 2^11: 2^2 d^2 = 2^24
    assert state_run(4, k=11) == "valid"  # 2^4 d^2 = 2^26
    assert state_run(5, k=11) == "unsupported:resource_limit"
    assert state_run(1, k=24) == "unsupported:resource_limit"  # d = 2^24

    def unitary_run(n):
        return reason(equiv(circ(n, g("z", 0), g("z", 0)), circ(n), "pass", EV0))

    assert unitary_run(7) == "valid"
    assert unitary_run(8) == "unsupported:resource_limit"  # n <= 7 for a unitary
    assert unitary_run(11) == "unsupported:resource_limit"  # also 4^11 * 4 > 2^22
    # limits can be lowered or raised, never skipped
    tight = Limits(max_coefficients=2**7)
    assert reason(equiv(circ(2, g("z", 0), g("z", 0)), circ(2), "pass", EV0), limits=tight) == "valid"
    assert reason(equiv(circ(3, g("z", 0), g("z", 0)), circ(3), "pass", EV0), limits=tight) == "unsupported:resource_limit"


def test_simulation_limit_boundary_values():
    from qucert.claims import Context
    from qucert.errors import Unsupported

    def allowed(n, columns, d, limits=Limits()):
        try:
            Context({}, 2 * d, {}, limits).need(n, columns, "x")
            return True
        except Unsupported:
            return False

    assert allowed(14, 0, 4) and not allowed(15, 0, 4)  # n <= 14 (state)
    assert allowed(7, 7, 4) and not allowed(8, 8, 4)  # n <= 7 (unitary)
    assert allowed(14, 0, 64) and not allowed(14, 0, 128)  # 2^14 d^2 <= 2^26
    assert allowed(7, 7, 64) and not allowed(7, 7, 128)  # 4^7 d^2 <= 2^26
    wide = Limits(max_state_qubits=64, max_unitary_qubits=64)  # the coefficient limits alone
    assert allowed(20, 0, 4, wide) and not allowed(21, 0, 4, wide)  # 2^n d <= 2^22
    assert allowed(10, 10, 4, wide) and not allowed(11, 11, 4, wide)  # 4^n d <= 2^22
    assert allowed(0, 0, 2**13) and not allowed(1, 0, 2**13)  # 2^n d^2 <= 2^26
    assert allowed(4, 4, 2**9) and not allowed(5, 5, 2**9)  # 4^n d^2 <= 2^26
    assert not allowed(64, 64, 4)


def test_work_budget():
    a = circ(3, *[g("h", 0)] * 10)
    cert = equiv(a, circ(3), "pass", EV0)
    assert qucert.check(cert).ok
    # 8 columns * ((10 + 1) + (0 + 1)) gates * 8 amplitudes * d=4 * 4 = 12288 operations
    assert qucert.check(cert, limits=Limits(work_budget=12288)).ok
    assert reason(cert, limits=Limits(work_budget=12287)) == "unsupported:resource_limit"
    assert reason(cert, limits=Limits(work_budget=0)) == "unsupported:resource_limit"
    assert qucert.check(cert).report["work"] == 12288
    assert Limits().work_budget == 2**32


def test_width_limits_count_the_wires_of_every_simulated_circuit():
    """n is num_qubits of the simulated circuit (ancillas included), for target circuits as well."""
    one = vector([[[0, 1]], []])
    assert qucert.check(state(circ(14), one, "pass", qubits=[0], logical=1)).ok
    assert reason(state(circ(15), one, "pass", qubits=[0], logical=1)) == "unsupported:resource_limit"
    target = {"kind": "circuit", "circuit": "target", "logical_qubits": 1}
    assert qucert.check(state(circ(1), target, "pass", qubits=[0], target_circuit=circ(14))).ok
    too_wide = state(circ(1), target, "pass", qubits=[0], target_circuit=circ(15))
    assert reason(too_wide) == "unsupported:resource_limit"
    assert qucert.check(too_wide, limits=Limits(max_state_qubits=15)).ok  # raisable, never skipped


def test_default_work_budget_boundary():
    """W = 2^32 exactly is checked with the default limits; one more gate is not.

    n = 10 wires at N = 512 (d = 256): S = (g + 1) * 2^10 * 256 * 4 = (g + 1) * 2^20, so a circuit of
    4094 gates (S = 4095 * 2^20) and an empty target circuit (S = 2^20) make W = 2^32.
    """
    n = 10
    p = g("p", 0, c=[(1, 1)], a=[(1, 8)])  # under a control in |0>: N = 2^9, no effect
    cx = g("x", 0, c=[(1, 1)])
    target = {"kind": "circuit", "circuit": "target", "logical_qubits": n}

    def make(gates):
        return state(circ(n, p, *[cx] * (gates - 1)), target, "pass", qubits=list(range(n)),
                     target_circuit=circ(n), ring_order=512)

    at = qucert.check(make(4094))
    assert at.ok and at.report["work"] == 2**32
    over = qucert.check(make(4095))
    assert (over.status, over.reason) == ("unsupported", "resource_limit")
    assert qucert.check(make(4095), limits=Limits(work_budget=2**32 + 2**20)).report["work"] == 2**32 + 2**20


def test_default_limits_are_the_specified_ones():
    limits = Limits()
    assert (limits.max_file_bytes, limits.max_coefficients, limits.max_ring_work) == (64 * 2**20, 2**22, 2**26)
    assert (limits.max_gates, limits.max_state_qubits, limits.max_unitary_qubits) == (2**20, 14, 7)
    assert limits.work_budget == 2**32
    from qucert import jsonio, num, ring

    assert (jsonio.MAX_DEPTH, num.MAX_INT_STRING, ring.SIGN_MAX_BITS) == (32, 5000, 2**17)


def test_internal_errors_become_unsupported(monkeypatch):
    from qucert import checker

    def boom(*args, **kwargs):
        raise ZeroDivisionError

    monkeypatch.setattr(checker, "verify", boom)
    result = qucert.check(EXAMPLES / "bell-state-pass.json")
    assert (result.status, result.reason, result.exit_code) == ("unsupported", "internal_error", 2)
    monkeypatch.setattr(checker, "verify", lambda *a, **k: (_ for _ in ()).throw(RecursionError()))
    assert qucert.check(EXAMPLES / "bell-state-pass.json").status == "unsupported"
    monkeypatch.setattr(checker, "verify", lambda *a, **k: (_ for _ in ()).throw(MemoryError()))
    assert qucert.check(EXAMPLES / "bell-state-pass.json").status == "unsupported"


def test_larger_instances_within_limits():
    """A 10-qubit GHZ state and a 4-qubit unitary with T gates stay quick."""
    n = 10
    ghz = circ(n, g("h", 0), *[g("x", q + 1, c=[(q, 1)]) for q in range(n - 1)])
    elements = [[] for _ in range(2**n)]
    elements[0] = elements[-1] = [[0, 1]]
    assert qucert.check(state(ghz, vector(elements), "pass", qubits=list(range(n)), phase=False)).ok
    elements[-1] = [[0, -1]]
    assert qucert.check(state(ghz, vector(elements), "fail", qubits=list(range(n)))).ok
    rng = random.Random(11)
    gates = []
    for _ in range(60):
        q = rng.sample(range(4), 2)
        gates.append(rng.choice([g("h", q[0]), g("t", q[0]), g("x", q[1], c=[(q[0], 1)]), g("sx", q[0])]))
    inverse = {"h": "h", "t": "tdg", "x": "x", "sx": "sxdg"}
    undo = [dict(gate, g=inverse[gate["g"]]) for gate in reversed(gates)]
    assert qucert.check(equiv(circ(4, *gates, *undo), circ(4), "pass", EV0, phase=False, atol=[0, 1])).ok
    assert ATOL[0] > 0


def test_hostile_probabilities_are_charged_to_the_budget():
    def primes():
        found, n = [], 1000
        while len(found) < 3000:
            n += 1
            if all(n % p for p in range(2, int(n**0.5) + 1)):
                found.append(n)
        return found

    entries = [[x, [1, p]] for x, p in enumerate(primes())]  # the common denominator has ~30000 bits
    cert = state(circ(12), {"kind": "probabilities", "entries": entries}, "pass", qubits=list(range(12)))
    assert reason(cert) == "invalid:malformed"  # they do not sum to 1
    assert reason(cert, limits=Limits(work_budget=10**5)) == "unsupported:resource_limit"


def spec_work(cert):
    """W of section 11, computed from the certificate as the specification states it."""
    d = cert["ring_order"] // 2
    circuits, claim = cert["circuits"], cert["claim"]

    def S(name):
        c = circuits[name]
        return (len(c["gates"]) + 1) * 2 ** c["num_qubits"] * d * 4

    if claim["type"] == "equivalence":
        both = S(claim["a"]) + S(claim["b"])
        return both if cert["evidence"]["type"] == "witness" else 2 ** circuits["a"]["num_qubits"] * both
    work, target = S(claim["circuit"]), claim["target"]
    if target["kind"] == "circuit":
        work += S(target["circuit"])
    elif target["kind"] == "probabilities":
        D, m = 1, len(target["entries"])
        for _, (_, den) in target["entries"]:
            b = int(den)
            work += (D.bit_length() + b.bit_length()) // 64 + 1
            D = math.lcm(D, b)
        L = D.bit_length() // 64 + 1
        work += m * L + 2 ** len(claim["qubits"]) * d * L
    elif target["kind"] == "vector":  # V = 2^n d^2 (L(c)^2 - 1), c the largest |coefficient|
        c = max(abs(int(v)) for element in target["amplitudes"]["elements"] for _, v in element)
        L = c.bit_length() // 64 + 1
        work += 2 ** claim["logical_qubits"] * d * d * (L * L - 1)
    return work


def test_charged_work_is_the_formula_of_section_11():
    big = [3**40, 5**30, 7**25]  # denominators past 64 bits
    entries = [[x, rat(Fraction(1, b))] for x, b in enumerate(big)]
    entries.append([3, rat(1 - sum(Fraction(1, b) for b in big))])
    bell = circ(2, g("h", 0), g("x", 1, c=[(0, 1)]))
    certs = [
        state(bell, vector([[[0, 1]], [], [], [[0, 1]]]), "pass", qubits=[0, 1]),
        state(bell, {"kind": "probabilities", "entries": [[0, [1, 2]], [3, [1, 2]]]}, "pass", qubits=[0, 1]),
        state(circ(2, g("h", 0), g("h", 1)), {"kind": "probabilities", "entries": entries}, "fail", qubits=[0, 1]),
        state(bell, {"kind": "circuit", "circuit": "target", "logical_qubits": 2}, "pass", qubits=[0, 1],
              target_circuit=circ(3, g("h", 0), g("x", 1, c=[(0, 1)]))),
        equiv(circ(3, *[g("h", 0)] * 10), circ(3), "pass", EV0),
        equiv(circ(2, g("s", 0)), circ(2, g("t", 0), g("t", 0)), "pass",
              {"type": "row_phases", "powers": [0, 0, 0, 0]}, compare="measured"),
        equiv(circ(2, g("h", 0)), circ(2, g("x", 0)), "fail", {"type": "witness", "x": 0, "y": 1, "s": 0}),
    ]
    for cert in certs:
        result = qucert.check(cert)
        assert result.ok, (result.reason, result.message)
        assert result.report["work"] == spec_work(cert)
        assert qucert.check(cert, limits=Limits(work_budget=spec_work(cert))).ok
        assert reason(cert, limits=Limits(work_budget=spec_work(cert) - 1)) == "unsupported:resource_limit"


def test_vector_target_long_integers_are_charged():
    """Section 11, V: the long-integer work on a target vector counts toward the budget, before it is done."""
    bell = circ(2, g("h", 0), g("x", 1, c=[(0, 1)]))
    small = state(bell, vector([[[0, 1]], [], [], [[0, 1]]]), "pass", qubits=[0, 1])
    assert qucert.check(small).report["work"] == spec_work(small) == 192  # single-word coefficients: V = 0
    c = 2**63 + 1  # 64 bits: L = 2
    scaled = state(bell, vector([[[0, str(c)]], [], [], [[0, str(c)]]]), "pass", qubits=[0, 1])
    result = qucert.check(scaled)
    assert result.ok and result.report["work"] == spec_work(scaled) == 192 + 4 * 16 * 3
    assert qucert.check(scaled, limits=Limits(work_budget=384)).ok
    assert reason(scaled, limits=Limits(work_budget=383)) == "unsupported:resource_limit"
    below = 2**63 - 1  # 63 bits: L = 1
    same = state(bell, vector([[[0, str(below)]], [], [], [[0, str(below)]]]), "pass", qubits=[0, 1])
    assert qucert.check(same).report["work"] == 192
    # with ancillas, n is the claim's logical_qubits
    wide = state(circ(3, g("h", 0)), vector([[[0, str(c)]], [[0, str(c)]]]), "pass", qubits=[0], logical=1)
    assert qucert.check(wide).ok and qucert.check(wide).report["work"] == spec_work(wide) == 2 * 8 * 16 + 2 * 16 * 3


def test_a_large_vector_target_is_refused_before_the_work():
    """A megabyte of 4000-digit coefficients at d = 512 would take minutes of long multiplications under a
    simulation charge of a few thousand operations: it is refused by the budget instead."""
    import time

    k = 8  # rz(pi / 2^8): N = 2^10, d = 512
    d = 2 ** (k + 1)
    big = "1" + "0" * 3998 + "7"  # 13285 bits: L = 208
    elements = [[[j, big] for j in range(d)] for _ in range(2)]
    cert = state(circ(1, g("rz", 0, a=[(1, k)]), g("h", 0)), vector(elements), "fail", qubits=[0],
                 ring_order=4 * 2**k)
    start = time.monotonic()
    result = qucert.check(cert)
    assert (result.status, result.reason) == ("unsupported", "resource_limit")
    assert time.monotonic() - start < 20
    # the charge is the specified one: V = 2 * d^2 * (L^2 - 1) with L = 13285 // 64 + 1
    work = spec_work(cert)
    assert work == 3 * 2 * d * 4 + 2 * d * d * (208**2 - 1) > 2**32
    # a smaller instance is within the budget: the work is done and the claim decided
    k = 3
    d = 2 ** (k + 1)
    elements = [[[j, big] for j in range(d)] for _ in range(2)]  # proportional to (1, 1), like the state
    cert = state(circ(1, g("rz", 0, a=[(1, k)]), g("h", 0)), vector(elements), "pass", qubits=[0],
                 ring_order=4 * 2**k)
    result = qucert.check(cert)
    assert result.ok and result.report["work"] == spec_work(cert) == 3 * 2 * d * 4 + 2 * d * d * (208**2 - 1)
    elements[1][0][1] = "1" + "0" * 3998 + "8"  # no longer proportional, by a relative 1e-3999
    cert = state(circ(1, g("rz", 0, a=[(1, k)]), g("h", 0)), vector(elements), "pass", qubits=[0],
                 ring_order=4 * 2**k, atol=[0, 1])
    assert reason(cert) == "invalid:not_proven"
    cert["claim"]["verdict"] = "fail"
    assert qucert.check(seal(cert)).ok


# -- version 1.1 (section 23) -------------------------------------------------------------


def _pq(denominators):
    """Pq of section 23, computed here from its definition."""
    common, total = 1, 0
    for b in denominators:
        total += (common.bit_length() + b.bit_length()) // 64 + 1
        common = math.lcm(common, b)
    return total + 2 * len(denominators) * (common.bit_length() // 64 + 1), common


def test_probabilities_work_of_section_23():
    from helpers import integer, state11

    primes = [2**127 - 1, 2**89 - 1, 2**61 - 1, 3]
    entries, rest = [], Fraction(1)
    for x, p in enumerate(primes):
        entries.append([x, [1, integer(p)]])
        rest -= Fraction(1, p)
    entries.append([4, rat(rest)])
    target = {"kind": "probabilities", "entries": entries}
    pq, common = _pq([Fraction(int(e[1][0]), int(e[1][1])).denominator for e in entries])
    words = common.bit_length() // 64 + 1
    assert words == 5
    # stabilizer-tableau: B(g, n_w) + sel * 4 n_w L(2 n_w) + Pq
    cert = state11(circ(3, g("h", 0)), target, "fail", {"type": "stabilizer-tableau"}, qubits=[0, 1, 2])
    result = qucert.check(cert)
    assert result.ok and result.report["work"] == (16 * 1 + 4 * 3) * 1 + 3 * 5 * 4 * 3 * 1 + pq
    assert qucert.check(cert, limits=Limits(work_budget=result.report["work"])).ok
    refused = qucert.check(cert, limits=Limits(work_budget=result.report["work"] - 1))
    assert (refused.status, refused.reason) == ("unsupported", "resource_limit")
    # interval: I(circuit) + Pq + 2^k L(bits(D))
    cert = state11(circ(3, g("h", 0)), target, "fail", {"type": "interval", "precision": 64}, qubits=[0, 1, 2])
    result = qucert.check(cert)
    assert result.ok and result.report["work"] == (1 + 1) * 8 * 8 * 4 + pq + 8 * words
    assert qucert.check(cert, limits=Limits(work_budget=result.report["work"])).ok
    refused = qucert.check(cert, limits=Limits(work_budget=result.report["work"] - 1))
    assert (refused.status, refused.reason) == ("unsupported", "resource_limit")


def test_hostile_probabilities_with_1_1_evidence_are_refused_by_the_budget():
    """Distinct huge prime-like denominators: the common denominator grows with every entry; the work
    Pq is charged while reading, so a small budget stops the check before the arithmetic."""
    import time

    from helpers import integer, state11

    base = 10**4000
    entries = [[x, [1, integer(base + 2 * x + 1)]] for x in range(400)]
    target = {"kind": "probabilities", "entries": entries}
    for evidence, n in (({"type": "stabilizer-tableau"}, 600), ({"type": "interval", "precision": 64}, 9)):
        cert = state11(circ(n), target, "pass", evidence, qubits=list(range(9)))
        start = time.perf_counter()
        result = qucert.check(cert, limits=Limits(work_budget=10**5))
        assert (result.status, result.reason) == ("unsupported", "resource_limit"), evidence
        assert time.perf_counter() - start < 20


def test_limits_of_section_23_are_the_defaults():
    limits = Limits()
    assert (limits.max_precision, limits.max_interval_state_qubits, limits.max_interval_unitary_qubits) == (384, 16, 8)
    assert (limits.max_symbolic_qubits, limits.max_symbols, limits.max_grid_points) == (7, 8, 4096)


def test_internal_errors_in_1_1_evidence_become_unsupported(monkeypatch):
    from qucert import fixed, phasepoly, tableau
    from helpers import equiv11

    def boom(*args, **kwargs):
        raise ZeroDivisionError("boom")

    a = circ(1, g("s", 0))
    for module, name, evidence in ((tableau.Tableau, "apply", {"type": "stabilizer-tableau"}), (phasepoly.Form, "_gate", {"type": "phase-polynomial"}),
                                   (fixed, "_apply", {"type": "interval", "precision": 64})):  # fmt: skip
        with monkeypatch.context() as patch:
            patch.setattr(module, name, boom)
            result = qucert.check(equiv11(a, a, "pass", evidence, phase=evidence["type"] == "stabilizer-tableau"))
            assert (result.status, result.reason) == ("unsupported", "internal_error"), evidence
