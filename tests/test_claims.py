"""Every claim type and evidence form of section 8, on hand-derived cases."""

import math

import pytest

import qcert
from helpers import ATOL, cert, circ, equiv, f64, g, rat, seal, state, vector


def status(c, **kwargs):
    result = qcert.check(c, **kwargs)
    return result.status if result.ok else f"{result.status}:{result.reason}"


def both(make):
    """Statuses of the same certificate with verdict pass and fail."""
    return status(make("pass")), status(make("fail"))


PASS_ONLY = ("valid", "invalid:not_proven")
FAIL_ONLY = ("invalid:not_proven", "valid")
NEITHER = ("invalid:not_proven", "invalid:not_proven")

CX01 = g("x", 1, c=[(0, 1)])
BELL = (g("h", 0), CX01)
GHZ = (g("h", 0), CX01, g("x", 2, c=[(1, 1)]))
TOFFOLI = [g("h", 2), g("x", 2, c=[(1, 1)]), g("tdg", 2), g("x", 2, c=[(0, 1)]), g("t", 2),
           g("x", 2, c=[(1, 1)]), g("tdg", 2), g("x", 2, c=[(0, 1)]), g("t", 1), g("t", 2), g("h", 2),
           g("x", 1, c=[(0, 1)]), g("t", 0), g("tdg", 1), g("x", 1, c=[(0, 1)])]  # fmt: skip

# (a, b, power j with U_b = zeta_N^j U_a, ring order N)
IDENTITIES = {
    "hzh=x": (circ(1, g("h", 0), g("z", 0), g("h", 0)), circ(1, g("x", 0)), 0, 8),
    "ss=z": (circ(1, g("s", 0), g("s", 0)), circ(1, g("z", 0)), 0, 8),
    "tt=s": (circ(1, g("t", 0), g("t", 0)), circ(1, g("s", 0)), 0, 8),
    "s.sdg=1": (circ(1, g("s", 0), g("sdg", 0), g("t", 0), g("tdg", 0)), circ(1), 0, 8),
    "sx.sx=x": (circ(1, g("sx", 0), g("sx", 0)), circ(1, g("x", 0)), 0, 8),
    "sx.sxdg=1": (circ(1, g("sx", 0), g("sxdg", 0)), circ(1), 0, 8),
    "y=i.x.z": (circ(1, g("z", 0), g("x", 0)), circ(1, g("y", 0)), 2, 8),  # XZ = -iY
    "rz(pi)=-i.z": (circ(1, g("rz", 0, a=[(1, 0)])), circ(1, g("z", 0)), 2, 8),
    "rx(pi)=-i.x": (circ(1, g("rx", 0, a=[(1, 0)])), circ(1, g("x", 0)), 2, 8),
    "ry(pi)=-i.y": (circ(1, g("ry", 0, a=[(1, 0)])), circ(1, g("y", 0)), 2, 8),
    "rz(2pi)=-1": (circ(1, g("rz", 0, a=[(2, 0)])), circ(1), 4, 8),
    "p(pi/4)=t": (circ(1, g("p", 0, a=[(1, 2)])), circ(1, g("t", 0)), 0, 8),
    "rz(pi/8)~p(pi/8)": (circ(1, g("rz", 0, a=[(1, 3)])), circ(1, g("p", 0, a=[(1, 3)])), 1, 32),
    "rx=h.rz.h": (circ(1, g("rx", 0, a=[(3, 3)])), circ(1, g("h", 0), g("rz", 0, a=[(3, 3)]), g("h", 0)), 0, 32),
    "ry=sdg.rx.s": (circ(1, g("ry", 0, a=[(1, 2)])), circ(1, g("sdg", 0), g("rx", 0, a=[(1, 2)]), g("s", 0)), 0, 16),
    "u=p.ry.p": (circ(1, g("u", 0, a=[(1, 2), (3, 1), (-1, 3)])),
                 circ(1, g("p", 0, a=[(-1, 3)]), g("ry", 0, a=[(1, 2)]), g("p", 0, a=[(3, 1)])), 0, 16),
    "r=rz.rx.rz": (circ(1, g("r", 0, a=[(1, 2), (1, 3)])),
                   circ(1, g("rz", 0, a=[(-1, 3)]), g("rx", 0, a=[(1, 2)]), g("rz", 0, a=[(1, 3)])), 0, 32),
    "h=u(pi/2,0,pi)": (circ(1, g("h", 0)), circ(1, g("u", 0, a=[(1, 1), (0, 0), (1, 0)])), 0, 8),
    "cz=h.cx.h": (circ(2, g("z", 1, c=[(0, 1)])), circ(2, g("h", 1), CX01, g("h", 1)), 0, 8),
    "swap=3cx": (circ(2, g("swap", 0, 1)), circ(2, CX01, g("x", 0, c=[(1, 1)]), CX01), 0, 8),
    "iswap": (circ(2, g("iswap", 0, 1)),
              circ(2, g("s", 0), g("s", 1), g("h", 0), CX01, g("x", 0, c=[(1, 1)]), g("h", 1)), 0, 8),
    "rzz=cx.rz.cx": (circ(2, g("rzz", 0, 1, a=[(1, 2)])), circ(2, CX01, g("rz", 1, a=[(1, 2)]), CX01), 0, 16),
    "open-control": (circ(2, g("x", 1, c=[(0, 0)])), circ(2, g("x", 0), CX01, g("x", 0)), 0, 8),
    "c-gphase=p": (circ(2, g("gphase", c=[(1, 1)], a=[(1, 2)])), circ(2, g("p", 1, a=[(1, 2)])), 0, 8),
    "gphase": (circ(2, g("h", 0)), circ(2, g("h", 0), g("gphase", a=[(1, 2)])), 1, 8),
    "ccx=clifford+t": (circ(3, g("x", 2, c=[(0, 1), (1, 1)])), circ(3, *TOFFOLI), 0, 8),
    "cswap": (circ(3, g("swap", 1, 2, c=[(0, 1)])),
              circ(3, g("x", 1, c=[(2, 1)]), g("x", 2, c=[(0, 1), (1, 1)]), g("x", 1, c=[(2, 1)])), 0, 8),
    "0-qubits": (circ(0, g("gphase", a=[(1, 1)])), circ(0), 6, 8),
}  # fmt: skip


@pytest.mark.parametrize("name", sorted(IDENTITIES))
def test_equivalence_pass_with_phase_evidence(name):
    a, b, j, N = IDENTITIES[name]
    assert status(equiv(a, b, "pass", {"type": "phase", "power": j}, ring_order=N)) == "valid"
    # strict comparison holds only for j = 0; a wrong power never does
    strict = status(equiv(a, b, "pass", {"type": "phase", "power": j}, phase=False, ring_order=N))
    assert strict == ("valid" if j == 0 else "invalid:not_proven")
    for wrong in {(j + 1) % N, (j + N // 2) % N, (j - 1) % N}:
        assert status(equiv(a, b, "pass", {"type": "phase", "power": wrong}, ring_order=N)) == "invalid:not_proven"
    # swapping the circuits conjugates the phase
    assert status(equiv(b, a, "pass", {"type": "phase", "power": -j % N}, ring_order=N)) == "valid"
    # the row-phase form with a constant diagonal
    powers = [j] * (1 << a["num_qubits"])
    assert status(equiv(a, b, "pass", {"type": "row_phases", "powers": powers}, compare="measured", ring_order=N)) == "valid"
    # a proportional pair is never a failure up to phase; strictly it is one iff j != 0
    witness = {"type": "witness", "x": 0, "y": 0, "s": 0}
    assert status(equiv(a, b, "fail", witness, ring_order=N)) == "invalid:not_proven"
    assert status(equiv(a, b, "fail", witness, phase=False, ring_order=N)) == ("valid" if j else "invalid:not_proven")


def test_strict_phase_threshold():
    """U_b = zeta_32 U_a: distance |zeta_32 - 1| = 2 sin(pi/32) = 0.19603..."""
    a, b, j, N = IDENTITIES["rz(pi/8)~p(pi/8)"]
    assert j == 1 and 2 * math.sin(math.pi / 32) == pytest.approx(0.196034, abs=1e-6)
    ev, witness = {"type": "phase", "power": 1}, {"type": "witness", "x": 0, "y": 0, "s": 0}
    for atol, passes in ((rat("0.19603"), False), (rat("0.19604"), True)):
        kw = dict(phase=False, ring_order=N, atol=atol)
        assert status(equiv(a, b, "pass", ev, **kw)) == ("valid" if passes else "invalid:not_proven")
        assert status(equiv(a, b, "fail", witness, **kw)) == ("invalid:not_proven" if passes else "valid")


def test_measured_equivalence():
    h, hz, zh = circ(1, g("h", 0)), circ(1, g("h", 0), g("z", 0)), circ(1, g("z", 0), g("h", 0))

    def measured(a, b, powers, **kw):
        return status(equiv(a, b, "pass", {"type": "row_phases", "powers": powers}, compare="measured", **kw))

    assert measured(h, hz, [0, 4]) == "valid"  # U_b = Z H
    assert measured(h, hz, [0, 4], phase=False) == "valid"
    assert measured(h, hz, [4, 0]) == "invalid:not_proven"
    assert measured(h, hz, [0, 0]) == "invalid:not_proven"
    for powers in ([0, 0], [0, 4], [4, 0], [2, 6]):
        assert measured(h, zh, powers) == "invalid:not_proven"  # H Z = X H is not D H
    two = circ(2, g("h", 0), CX01)
    two_d = circ(2, g("h", 0), CX01, g("t", 0), g("s", 1), g("z", 1, c=[(0, 1)]))
    assert measured(two, two_d, [0, 1, 2, 7]) == "valid"
    assert measured(two, two_d, [0, 1, 2, 3]) == "invalid:not_proven"
    assert measured(two, two_d, [0, 1, 2]) == "invalid:malformed"
    assert measured(two, two_d, [0, 1, 2, 8]) == "invalid:malformed"
    # the unitary claim does not hold for a non-constant diagonal
    assert status(equiv(h, hz, "pass", {"type": "phase", "power": 0})) == "invalid:not_proven"
    # a measured failure has no v1 form
    assert status(equiv(h, zh, "fail", {"type": "witness", "x": 0, "y": 0, "s": 0}, compare="measured")) == "invalid:malformed"


def test_witness_forms():
    one, z, y = circ(1), circ(1, g("z", 0)), circ(1, g("y", 0))

    def fails(a, b, x, yy, s, **kw):
        return status(equiv(a, b, "fail", {"type": "witness", "x": x, "y": yy, "s": s}, **kw))

    assert fails(one, z, 0, 0, 0) == "invalid:not_proven"  # <0|Z|0> = 1
    assert fails(one, z, 1, 1, 0) == "invalid:not_proven"  # v = -1, |v| = 1
    assert fails(one, z, 1, 1, 0, phase=False) == "valid"  # 2 - 2 Re v = 4
    assert fails(one, z, 0, 1, 0) == "valid"  # <+|Z|+> = 0
    assert fails(one, z, 0, 1, 3) == "valid"
    assert fails(one, y, 0, 1, 0) == "valid"  # <+|Y|+> = 0
    assert fails(one, y, 0, 1, 1) == "invalid:not_proven"  # (|0> + i|1>)/sqrt(2) is an eigenvector
    assert fails(one, y, 0, 1, 3) == "invalid:not_proven"
    assert fails(one, y, 0, 1, 1, phase=False) == "invalid:not_proven"  # eigenvalue +1
    assert fails(one, y, 0, 1, 3, phase=False) == "valid"  # eigenvalue -1
    for x, yy, s in ((1, 0, 0), (0, 0, 1), (0, 2, 0), (2, 2, 0), (0, 1, 4), (-1, 0, 0)):
        assert fails(one, z, x, yy, s) == "invalid:malformed"
    # threshold: h vs x, v = 1/sqrt(2); fail iff tau^2 < 2 - sqrt(2), tau < 0.76536...
    h, x = circ(1, g("h", 0)), circ(1, g("x", 0))
    assert fails(h, x, 0, 0, 0, atol=rat("0.7653")) == "valid"
    assert fails(h, x, 0, 0, 0, atol=rat("0.7654")) == "invalid:not_proven"
    assert fails(h, x, 0, 0, 0, atol=rat(2)) == "invalid:not_proven"  # tau^2 >= 2
    # strict: 2 - 2 Re v = 2 - sqrt(2) as well
    assert fails(h, x, 0, 0, 0, phase=False, atol=rat("0.7653")) == "valid"
    assert fails(h, x, 0, 0, 0, phase=False, atol=rat("0.7654")) == "invalid:not_proven"


def test_equivalence_structure():
    a, b = circ(1, g("h", 0)), circ(1, g("h", 0))
    ev = {"type": "phase", "power": 0}
    assert status(equiv(a, b, "pass", ev)) == "valid"
    assert status(equiv(a, circ(2, g("h", 0)), "pass", ev)) == "invalid:malformed"  # widths differ
    assert status(equiv(a, b, "pass", {"type": "phase", "power": 8})) == "invalid:malformed"
    assert status(equiv(a, b, "pass", {"type": "phase", "power": "0"})) == "invalid:malformed"
    assert status(equiv(a, b, "pass", {"type": "phase", "power": True})) == "invalid:malformed"
    assert status(equiv(a, b, "pass", {"type": "phase"})) == "invalid:malformed"
    assert status(equiv(a, b, "pass", {"type": "recompute"})) == "invalid:malformed"
    assert status(equiv(a, b, "pass", {"type": "witness", "x": 0, "y": 0, "s": 0})) == "invalid:malformed"
    assert status(equiv(a, b, "pass", {"type": "row_phases", "powers": [0, 0]})) == "invalid:malformed"
    assert status(equiv(a, b, "pass", {"type": "zx-rewrite", "steps": []})) == "unsupported:evidence_type"
    assert status(equiv(a, b, "pass", {"type": "phase", "power": 0, "hint": 1})) == "unsupported:unknown_member"
    assert status(equiv(a, b, "pass", ev, compare="state")) == "invalid:malformed"
    assert status(equiv(a, b, "pass", ev, phase=1)) == "invalid:malformed"
    for override in ({"b": "a"}, {"a": "c"}, {"verdict": "maybe"}, {"scope": "exact"}, {"atol": [-1, 2]},
                     {"atol": [2, 4]}, {"atol": 0}):
        c = equiv(a, b, "pass", ev)
        c["claim"].update(override)
        assert status(seal(c)) == "invalid:malformed", override
    c = equiv(a, b, "pass", ev)
    c["claim"]["note"] = "x"
    assert status(seal(c)) == "unsupported:unknown_member"
    c = equiv(a, b, "pass", ev)
    c["claim"]["type"] = "trace"
    assert status(seal(c)) == "unsupported:claim_type"
    c = equiv(a, b, "pass", ev)
    del c["claim"]["compare"]
    assert status(seal(c)) == "invalid:malformed"


# -- state claims -----------------------------------------------------------------

R = [[1, 1], [3, -1]]  # sqrt(2) in R_8
ONE, MINUS = [[0, 1]], [[0, -1]]


def bell(target, verdict, **kw):
    return state(circ(2, *BELL), target, verdict, qubits=[0, 1], **kw)


def test_state_vector_up_to_phase():
    assert both(lambda v: bell(vector([R, [], [], R], 1), v)) == PASS_ONLY
    assert both(lambda v: bell(vector([ONE, [], [], ONE]), v)) == PASS_ONLY  # unnormalised, T = 2
    assert both(lambda v: bell(vector([[[2, 7]], [], [], [[2, 7]]]), v)) == PASS_ONLY  # 7i (|00> + |11>)
    assert both(lambda v: bell(vector([ONE, [], [], MINUS]), v)) == FAIL_ONLY
    assert both(lambda v: bell(vector([ONE, ONE, [], []]), v)) == FAIL_ONLY
    # qubit order: bit j of a target index is qubits[j]
    plus0 = circ(2, g("h", 0))  # |0>_1 |+>_0 = (|00> + |01>)/sqrt(2), index bit 0 = qubit 0
    assert both(lambda v: state(plus0, vector([ONE, ONE, [], []]), v, qubits=[0, 1])) == PASS_ONLY
    assert both(lambda v: state(plus0, vector([ONE, [], ONE, []]), v, qubits=[0, 1])) == FAIL_ONLY
    assert both(lambda v: state(plus0, vector([ONE, [], ONE, []]), v, qubits=[1, 0])) == PASS_ONLY


def test_state_vector_distance_threshold():
    """Bell vs |00>: D = sqrt(1 - 1/2) = 0.70710..."""
    target = vector([ONE, [], [], []])
    assert both(lambda v: bell(target, v, atol=rat("0.7071"))) == FAIL_ONLY
    assert both(lambda v: bell(target, v, atol=rat("0.7072"))) == PASS_ONLY
    assert both(lambda v: bell(target, v, atol=rat(0))) == FAIL_ONLY
    exact = vector([R, [], [], R], 1)
    assert both(lambda v: bell(exact, v, atol=rat(0))) == PASS_ONLY  # D = 0 <= 0


def test_state_vector_with_phase():
    """||a - t/sqrt(T)|| decided through sqrt(T) (section 7)."""
    kw = dict(phase=False)
    assert both(lambda v: bell(vector([R, [], [], R], 1), v, **kw)) == PASS_ONLY
    assert both(lambda v: bell(vector([ONE, [], [], ONE]), v, **kw)) == PASS_ONLY  # T = 2, sqrt(T) irrational
    assert both(lambda v: bell(vector([MINUS, [], [], MINUS]), v, **kw)) == FAIL_ONLY  # distance 2
    assert both(lambda v: bell(vector([MINUS, [], [], MINUS]), v, atol=rat(2), **kw)) == PASS_ONLY
    assert both(lambda v: bell(vector([MINUS, [], [], MINUS]), v, atol=rat("1.9999"), **kw)) == FAIL_ONLY
    assert both(lambda v: bell(vector([[[2, 1]], [], [], [[2, 1]]]), v, **kw)) == FAIL_ONLY  # i * Bell: sqrt(2)
    assert both(lambda v: bell(vector([[[2, 1]], [], [], [[2, 1]]]), v, atol=rat("1.4143"), **kw)) == PASS_ONLY
    assert both(lambda v: bell(vector([[[2, 1]], [], [], [[2, 1]]]), v, atol=rat("1.4142"), **kw)) == FAIL_ONLY
    # Bell vs |00>: ||a - t||^2 = 2 - sqrt(2), D = 0.76536...
    zero = vector([[[0, 3]], [], [], []])  # 3 |00>, T = 9
    assert both(lambda v: bell(zero, v, atol=rat("0.7653"), **kw)) == FAIL_ONLY
    assert both(lambda v: bell(zero, v, atol=rat("0.7654"), **kw)) == PASS_ONLY
    # three-qubit GHZ against the unnormalised (1,0,...,0,1): T = 2
    ghz_t = vector([ONE, [], [], [], [], [], [], ONE])
    assert both(lambda v: state(circ(3, *GHZ), ghz_t, v, qubits=[0, 1, 2], **kw)) == PASS_ONLY
    # an unnormalised target with irrational norm sqrt(3): |00> vs (1,1,1,0)/sqrt(3)
    # D^2 = 2 - 2/sqrt(3), D = 0.91940...
    w = vector([ONE, ONE, ONE, []])
    assert both(lambda v: state(circ(2), w, v, qubits=[0, 1], atol=rat("0.9194"), **kw)) == FAIL_ONLY
    assert both(lambda v: state(circ(2), w, v, qubits=[0, 1], atol=rat("0.9195"), **kw)) == PASS_ONLY


def test_state_probabilities():
    def probs(entries):
        return {"kind": "probabilities", "entries": [[x, rat(q)] for x, q in entries]}

    assert both(lambda v: bell(probs([(0, "1/2"), (3, "1/2")]), v)) == PASS_ONLY
    assert both(lambda v: bell(probs([(0, "1/2"), (3, "1/2")]), v, atol=rat(0))) == PASS_ONLY
    assert both(lambda v: bell(probs([(0, "1/2"), (1, 0), (3, "1/2")]), v)) == PASS_ONLY
    assert both(lambda v: bell(probs([(1, "1/2"), (2, "1/2")]), v)) == FAIL_ONLY
    # total variation 1/4 exactly: pass at atol = 1/4, fail just below
    skew = probs([(0, "3/4"), (3, "1/4")])
    assert both(lambda v: bell(skew, v, atol=rat("1/4"))) == PASS_ONLY
    assert both(lambda v: bell(skew, v, atol=rat("249/1000"))) == FAIL_ONLY
    # irrational probabilities: ry(pi/4)|0>, p_0 = cos^2(pi/8) = 0.853553..., TV to (17/20, 3/20) = 0.003553...
    ry = circ(1, g("ry", 0, a=[(1, 2)]))
    target = probs([(0, "17/20"), (1, "3/20")])
    assert math.cos(math.pi / 8) ** 2 - 0.85 == pytest.approx(0.0035534, abs=1e-7)
    assert both(lambda v: state(ry, target, v, qubits=[0], ring_order=16, atol=rat("0.003553"))) == FAIL_ONLY
    assert both(lambda v: state(ry, target, v, qubits=[0], ring_order=16, atol=rat("0.003554"))) == PASS_ONLY
    # marginal of a subset: qubit 2 of GHZ is uniform
    ghz = circ(3, *GHZ)
    assert both(lambda v: state(ghz, probs([(0, "1/2"), (1, "1/2")]), v, qubits=[2])) == PASS_ONLY
    assert both(lambda v: state(ghz, probs([(0, 1)]), v, qubits=[2])) == FAIL_ONLY
    assert both(lambda v: state(ghz, probs([(0, 1)]), v, qubits=[2], atol=rat("1/2"))) == PASS_ONLY
    assert both(lambda v: state(ghz, probs([(0, "1/2"), (3, "1/2")]), v, qubits=[2, 0])) == PASS_ONLY
    for bad in ([(0, "1/2"), (3, "1/4")], [(3, "1/2"), (0, "1/2")], [(0, "1/2"), (0, "1/2")],
                [(0, "3/2"), (3, "-1/2")], [(0, "1/2"), (4, "1/2")], []):
        assert status(bell(probs(bad), "pass")) == "invalid:malformed", bad
    assert status(bell(probs([(0, "1/2"), (3, "1/2")]), "pass", phase=False)) == "invalid:malformed"
    assert status(bell({"kind": "probabilities", "entries": [[0, [1, 1]]], "x": 0}, "pass")) == "unsupported:unknown_member"


def test_state_reduced():
    ghz = circ(3, *GHZ)
    zero, one_c = circ(1), circ(1, g("x", 0))

    def sub(verdict, atol, target_circuit=zero, qubits=(0,), circuit=ghz, **kw):
        return state(circuit, {"kind": "circuit", "circuit": "target", "logical_qubits": len(qubits)}, verdict,
                     qubits=list(qubits), target_circuit=target_circuit, atol=rat(atol), **kw)

    # rho = I/2, F = 1/2: fail proven iff tau < 1 - F = 1/2; pass proven iff tau >= sqrt(1 - F) = 0.70710...
    assert both(lambda v: sub(v, "0.4999")) == FAIL_ONLY
    assert both(lambda v: sub(v, "1/2")) == NEITHER  # the gap
    assert both(lambda v: sub(v, "0.7071")) == NEITHER
    assert both(lambda v: sub(v, "0.7072")) == PASS_ONLY
    # a product state: qubit 1 of x(1) h(0) is exactly |1>
    prod = circ(2, g("h", 0), g("x", 1))
    assert both(lambda v: sub(v, 0, target_circuit=one_c, qubits=(1,), circuit=prod)) == PASS_ONLY
    assert both(lambda v: sub(v, 0, target_circuit=zero, qubits=(1,), circuit=prod)) == FAIL_ONLY
    # vector target on a subset; two-qubit subset of GHZ against Bell: F = 1/2
    target = vector([ONE, [], [], ONE])
    assert both(lambda v: state(ghz, target, v, qubits=[2, 0], atol=rat("0.4"))) == FAIL_ONLY
    assert both(lambda v: state(ghz, target, v, qubits=[2, 0], atol=rat("0.6"))) == NEITHER
    assert both(lambda v: state(ghz, target, v, qubits=[2, 0], atol=rat("0.8"))) == PASS_ONLY
    # a subset comparison is always up to phase
    assert status(state(ghz, target, "fail", qubits=[2, 0], phase=False)) == "invalid:malformed"


def test_state_circuit_target_full_register():
    a = circ(2, g("h", 0), CX01)
    same = circ(2, g("h", 1), g("x", 0, c=[(1, 1)]), g("gphase", a=[(1, 1)]))  # i * Bell

    def full(verdict, target_circuit, k=2, **kw):
        return state(a, {"kind": "circuit", "circuit": "target", "logical_qubits": k}, verdict, qubits=[0, 1],
                     target_circuit=target_circuit, **kw)

    assert both(lambda v: full(v, same)) == PASS_ONLY
    assert both(lambda v: full(v, same, phase=False)) == FAIL_ONLY
    # target ancilla (wire 2) stays |0>: fine; target ancilla excited: neither test holds
    assert both(lambda v: full(v, circ(3, g("h", 0), CX01, g("h", 2), g("h", 2)))) == PASS_ONLY
    assert both(lambda v: full(v, circ(3, g("h", 0), CX01, g("x", 2)))) == NEITHER
    assert both(lambda v: full(v, circ(3, g("h", 0), CX01, g("h", 2)))) == NEITHER
    assert status(full("pass", same, k=1)) == "invalid:malformed"  # logical_qubits != compared qubits
    assert status(full("pass", circ(1))) == "invalid:malformed"  # fewer wires than compared qubits


def test_state_ancillas_and_leak():
    def anc(verdict, *gates, atol="1/1000", qubits=(0,), logical=1, wires=2, target=None):
        return state(circ(wires, *gates), target or vector([[], ONE]), verdict, qubits=list(qubits),
                     logical=logical, atol=rat(atol))

    assert both(lambda v: anc(v, g("x", 0))) == PASS_ONLY
    assert both(lambda v: anc(v, g("x", 0), g("h", 1), g("z", 1), g("h", 1), g("x", 1))) == PASS_ONLY
    assert both(lambda v: anc(v, g("x", 0), g("x", 1))) == FAIL_ONLY  # leak = 1
    # leak^2 = 1/2 (h on the ancilla): fails until atol reaches 0.70710..., where D = 0.7071 too
    assert both(lambda v: anc(v, g("x", 0), g("h", 1), atol="0.7071")) == FAIL_ONLY
    assert both(lambda v: anc(v, g("x", 0), g("h", 1), atol="0.7072")) == PASS_ONLY
    # reduced state with W != 1: leak within tolerance, but neither case test holds
    assert both(lambda v: anc(v, g("h", 2), atol="0.9", wires=3, logical=2, target=vector([ONE, []]))) == NEITHER
    assert both(lambda v: anc(v, g("h", 2), atol="0.5", wires=3, logical=2, target=vector([ONE, []]))) == FAIL_ONLY


def test_state_structure():
    ok = vector([R, [], [], R], 1)
    assert status(bell(ok, "pass")) == "valid"
    bad_targets = [
        vector([R, [], [], R], 0) | {"extra": 1},
        vector([[], [], [], []]),  # zero vector
        vector([R, [], [], R], 2**20 + 1),
        vector([[[0, 2]], [], [], [[0, 2]]], 1),  # not canonical: all even with e > 0
        vector([R, [], []], 1), vector([R, [], [], R, []], 1),  # wrong length
        vector([[[3, -1], [1, 1]], [], [], R], 1),  # powers not increasing
        vector([[[1, 1], [1, 1]], [], [], R], 1),
        vector([[[4, 1]], [], [], R], 1),  # power >= d
        vector([[[0, 0]], [], [], R], 1),  # zero coefficient
        vector([[[0, "1"]], [], [], R], 1),  # small Integer as a string
        vector([[[0, 1, 2]], [], [], R], 1),
        vector([[0, 1], [], [], R], 1),
        {"kind": "vector", "amplitudes": {"exponent": 1, "elements": [R, [], [], R], "norm": 1}},
    ]
    expect = ["unsupported:unknown_member"] + ["invalid:malformed"] * 12 + ["unsupported:unknown_member"]
    assert [status(bell(t, "pass")) for t in bad_targets] == expect
    assert status(bell({"kind": "stabilizer", "generators": []}, "pass")) == "unsupported:target_kind"
    assert status(bell({"amplitudes": {}}, "pass")) == "invalid:malformed"
    big = vector([[[0, str(3 * 10**40)]], [], [], [[0, str(3 * 10**40)]]])
    assert status(bell(big, "pass")) == "valid"  # big Integers as strings, unnormalised
    for override in ({"qubits": [0, 0]}, {"qubits": []}, {"qubits": [0, 2]}, {"qubits": [0, True]},
                     {"logical_qubits": 3}, {"logical_qubits": -1}, {"circuit": "nope"}, {"up_to_global_phase": "yes"}):
        c = bell(ok, "pass")
        c["claim"].update(override)
        assert status(seal(c)) == "invalid:malformed", override
    c = bell(ok, "pass")
    c["evidence"] = {"type": "phase", "power": 0}
    assert status(seal(c)) == "invalid:malformed"
    # every circuit must be referred to, each at most once
    extra = cert({"circuit": circ(2, *BELL), "unused": circ(1)}, bell(ok, "pass")["claim"], {"type": "recompute"})
    assert status(extra) == "invalid:malformed"
    twice = state(circ(1), {"kind": "circuit", "circuit": "circuit", "logical_qubits": 1}, "pass", qubits=[0])
    assert status(twice) == "invalid:malformed"


# -- scope float (section 9) --------------------------------------------------------

PI4 = (1, 2, f64(math.pi / 4))


def test_float_scope_threshold():
    a, b, ev = circ(1, g("rz", 0, a=[PI4])), circ(1, g("t", 0)), {"type": "phase", "power": 1}
    kw = dict(ring_order=16)
    assert status(equiv(a, b, "pass", ev, scope="float", **kw)) == "valid"
    # delta = 3.06e-17: atol = 0 is proven for the interpreted circuit only
    assert status(equiv(a, b, "pass", ev, scope="interpreted", atol=rat(0), **kw)) == "valid"
    assert status(equiv(a, b, "pass", ev, scope="float", atol=rat(0), **kw)) == "invalid:not_proven"
    assert status(equiv(a, b, "pass", ev, scope="float", atol=rat("3/100000000000000000"), **kw)) == "invalid:not_proven"
    assert status(equiv(a, b, "pass", ev, scope="float", atol=rat("4/100000000000000000"), **kw)) == "valid"
    result = qcert.check(equiv(a, b, "pass", ev, scope="float", **kw))
    assert result.report["float_angles"] == 1 and result.report["delta"].startswith("3.06")
    # fail claims use atol + delta
    x = circ(1, g("x", 0))
    witness = {"type": "witness", "x": 0, "y": 0, "s": 0}
    assert status(equiv(a, x, "fail", witness, scope="float", **kw)) == "valid"
    # state: delta_circuit + 2 delta_target
    target = {"kind": "circuit", "circuit": "target", "logical_qubits": 1}
    s = state(a, target, "pass", qubits=[0], target_circuit=circ(1, g("rz", 0, a=[PI4])), scope="float", **kw)
    result = qcert.check(s)
    assert result.ok and result.report["delta"].startswith("9.18")  # 3 * 3.06e-17
    s = state(a, target, "pass", qubits=[0], target_circuit=circ(1, g("rz", 0, a=[PI4])), scope="float",
              atol=rat("9/100000000000000000"), **kw)
    assert status(s) == "invalid:not_proven"


def test_float_angles_in_certificates():
    one = circ(1)
    ev = {"type": "phase", "power": 0}
    residue = circ(1, g("gphase", a=[(0, 0, f64(4e-16))]))
    assert status(equiv(one, residue, "pass", ev, scope="float")) == "valid"
    assert status(equiv(one, residue, "pass", ev, scope="float", atol=rat("1/10000000000000000"))) == "invalid:not_proven"
    assert status(equiv(one, circ(1, g("rz", 0, a=[(0, 0, f64(4e-16))])), "pass", ev)) == "invalid:angle_rule"
    assert status(equiv(one, circ(1, g("rz", 0, a=[(0, 0, f64(0.0))])), "pass", ev, scope="float")) == "valid"
    assert status(equiv(one, circ(1, g("p", 0, a=[(2, 0, f64(2 * math.pi))])), "pass", ev, scope="float")) == "valid"
    assert status(equiv(one, circ(1, g("p", 0, a=[(2, 0, f64(6.28))])), "pass", ev)) == "invalid:angle_rule"
    assert status(equiv(one, circ(1, g("p", 0, a=[(2, 0, "7ff0000000000000")])), "pass", ev)) == "invalid:malformed"
    fine = circ(1, g("rz", 0, a=[(1, 11, f64(math.pi / 2**11))]))
    both_fine = dict(ring_order=2**13)
    assert status(equiv(fine, fine | {}, "pass", ev, **both_fine)) == "invalid:angle_rule"  # k > max_k = 10
    assert status(equiv(fine, fine | {}, "pass", ev, max_k=11, **both_fine)) == "valid"
    exact = circ(1, g("rz", 0, a=[(1, 11)]))  # no f: max_k does not apply
    assert status(equiv(exact, exact | {}, "pass", ev, **both_fine)) == "valid"
