"""Version 1.2 (spec part III): the file, evidence zx-rewrite, its examples, hostile certificates, and
random end-to-end proofs built by the tests' own rewriter (zxgreedy.py)."""

import copy
import json
import random

import pytest

import qucert
from helpers import EXAMPLES, EXAMPLES11, EXAMPLES12, circ, equiv, g, g11, load12, rad, seal, v11, v12, zx_cert
from qucert import zx
from qucert.errors import Limits
from zxeval import ratio, unitary
from zxgreedy import diagram_of, simplify

HAND = sorted(p.name for p in EXAMPLES12.glob("*.json"))
EMITTED = sorted(f"emitted/{p.name}" for p in (EXAMPLES12 / "emitted").glob("*.json"))
REJECTED = sorted(f"{kind}/{p.name}" for kind in ("invalid", "unsupported") for p in (EXAMPLES12 / kind).glob("*.json"))
# README of docs/examples/v1.2: steps and work W of every valid example
TABLE = {
    "hth-rx-pass.json": (1, 9), "hsh-sdg-h-sdg-pass.json": (3, 14), "cx-cx-cx-swap-pass.json": (5, 29),
    "rzz-cx-rz-cx-pass.json": (7, 41), "emitted/toffoli-clifford-t-equiv-pass.json": (21, 168),
    "emitted/layers12-cx-rz-equiv-pass.json": (131, 2417), "emitted/clifford-t5-pyzx-equiv-pass.json": (74, 2012),
    "emitted/clifford-t70-optimised-equiv-pass.json": (196, 3449),
}  # fmt: skip
ZX = {"type": "zx-rewrite", "steps": []}


def status(cert, **kw) -> str:
    result = qucert.check(cert, **kw)
    return f"{result.status}:{result.reason}" if result.reason else result.status


def documented(name: str) -> str:
    words = load12(name)["context"]["description"].split()
    return f"{words[-2]}:{words[-1]}"


# -- the examples (section 36) ---------------------------------------------------------------------


def test_example_set_is_complete():
    assert set(HAND) | set(EMITTED) == set(TABLE)
    assert len(REJECTED) == 14


@pytest.mark.parametrize("name", sorted(TABLE))
def test_valid_examples(name):
    result = qucert.check(EXAMPLES12 / name)
    assert result.status == "valid", result.message
    assert (result.report["steps"], result.report["work"]) == TABLE[name]
    assert result.report["evidence"] == "zx-rewrite" and result.report["qucert_version"] == "1.2"
    # 34: a budget of exactly W accepts, one less refuses
    assert status(EXAMPLES12 / name, limits=Limits(work_budget=TABLE[name][1])) == "valid"
    assert status(EXAMPLES12 / name, limits=Limits(work_budget=TABLE[name][1] - 1)) == "unsupported:resource_limit"


@pytest.mark.parametrize("name", REJECTED)
def test_rejected_examples(name):
    assert status(EXAMPLES12 / name) == documented(name)


def test_documented_results():
    """The results that section 36 and the README name, spelled out."""
    expect = {
        "invalid/missing-step.json": "invalid:not_proven", "invalid/lc-on-wrong-phase.json": "invalid:rewrite_step",
        "invalid/lc-on-boundary-spider.json": "invalid:rewrite_step", "invalid/pivot-not-adjacent.json": "invalid:rewrite_step",
        "invalid/vertex-reused.json": "invalid:rewrite_step", "invalid/t-vs-tdg.json": "invalid:rewrite_step",
        "invalid/zero-scalar.json": "invalid:rewrite_step", "invalid/fail-claim.json": "invalid:malformed",
        "invalid/strict-claim.json": "invalid:malformed", "invalid/unfuse-unsorted.json": "invalid:malformed",
        "invalid/missing-feature.json": "invalid:malformed", "invalid/six-controls.json": "invalid:gate_set",
        "unsupported/unknown-rule.json": "unsupported:rewrite_rule", "unsupported/version-1.1.json": "unsupported:feature",
    }  # fmt: skip
    assert set(expect) == set(REJECTED)
    for name, result in expect.items():
        assert status(EXAMPLES12 / name) == result, name
    report = qucert.check(EXAMPLES12 / "invalid" / "zero-scalar.json").report
    assert report["failed_step"] == 1
    report = qucert.check(EXAMPLES12 / "invalid" / "vertex-reused.json").report
    assert report["failed_step"] == 2


@pytest.mark.parametrize("name", EMITTED)
def test_emitted_examples_carry_their_source(name):
    """Section 22 with a 1.2 file: every circuit's text is lowered and compared; the source files of
    emitted/sources are those texts; a changed text is source_mismatch."""
    cert = load12(name)
    result = qucert.check(cert)
    assert result.ok and all(c["source_text_checked"] for c in result.report["circuits"].values())
    assert "source-text" in cert["requires"]
    sources = {}
    for cname, circuit in cert["circuits"].items():
        sources[cname] = (EXAMPLES12 / "emitted" / "sources" / circuit["source"]["name"]).read_bytes()
    result = qucert.check(cert, sources=sources)
    assert result.ok and all(c["source_compared"] for c in result.report["circuits"].values())
    bad = copy.deepcopy(cert)
    bad["circuits"]["b"]["source"]["text"] += "\n"
    assert status(seal(bad)) == "invalid:source_mismatch"
    assert status(cert, sources={"a": sources["a"] + b" "}) == "invalid:source_mismatch"


def test_earlier_versions_of_the_examples():
    """29.1: a minor-1 file that names zx-rewrite is unsupported (feature); a 1.0 file has no
    `requires` (unknown_member); a later minor version is processed by the rules of 1.2."""
    for name in sorted(TABLE):
        cert = load12(name)
        for version, expect in (("1.1", "unsupported:feature"), ("1.0", "unsupported:unknown_member"),
                                ("1.3", "valid"), ("1.10", "valid"), ("2.2", "unsupported:version")):  # fmt: skip
            c = copy.deepcopy(cert)
            c["qucert_version"] = version
            assert status(seal(c)) == expect, (name, version)
        c = copy.deepcopy(cert)  # a 1.1 file without the feature: the evidence type is unknown there
        c["qucert_version"] = "1.1"
        c["requires"].remove("zx-rewrite")
        assert status(seal(c)) == "unsupported:evidence_type", name


# -- the file (29) ---------------------------------------------------------------------------------


def base():
    """h t h equals rx(pi/4): the first example, built here."""
    return zx_cert(circ(1, g("h", 0), g("t", 0), g("h", 0)), circ(1, g("rx", 0, a=[[1, 2]])), [["id", 2]])


def test_base_is_the_example():
    cert = base()
    assert status(cert) == "valid" and cert["requires"] == ["zx-rewrite"]


def test_requires():
    cert = base()
    for requires, expect in (
        ([], "invalid:malformed"), (["wide", "zx-rewrite"], "invalid:malformed"), (["zx-rewrite", "zx-rewrite"], "invalid:malformed"),
        (["zx"], "unsupported:feature"), (["zx-rewrite", "zx-rewrite-2"], "unsupported:feature"), (["ZX-rewrite"], "unsupported:feature"),
        (["zx-rewrite", 3], "invalid:malformed"), ("zx-rewrite", "invalid:malformed"), (None, "invalid:malformed"),
    ):  # fmt: skip
        c = copy.deepcopy(cert)
        c["requires"] = requires
        assert status(seal(c)) == expect, requires
    c = copy.deepcopy(cert)
    del c["requires"]
    assert status(seal(c)) == "invalid:malformed"
    # sorted by byte order: rational-angles, source-text, wide, zx-rewrite
    r = circ(1, g11("rz", 0, a=[rad(0.5)]))
    c = zx_cert(r, r, [["id", 2]])
    assert c["requires"] == ["rational-angles", "zx-rewrite"] and status(c) == "valid"
    c["requires"] = ["zx-rewrite", "rational-angles"]
    assert status(seal(c)) == "invalid:malformed"
    # the feature without the evidence; other evidence in a 1.2 file
    pp = v12(equiv(circ(1, g("t", 0), g("t", 0)), circ(1, g("s", 0)), "pass", {"type": "phase-polynomial"}, phase=False))
    assert pp["requires"] == [] and status(pp) == "valid"
    pp["requires"] = ["zx-rewrite"]
    assert status(seal(pp)) == "invalid:malformed"
    # the order of the first checks of 16.1, with the names of 29.1
    c = copy.deepcopy(cert)
    c["requires"] = ["later", "zx-rewrite"]
    c["claim"] = 5
    assert status(c) == "unsupported:feature"


def test_minor_version_one_is_unchanged():
    """A 1.1 checker's answers for 1.1 files: zx-rewrite is not a feature there, and the evidence type is
    unknown; the 1.1 tests (test_v11.py) run unchanged."""
    c = v11(equiv(circ(1, g("t", 0)), circ(1, g("t", 0)), "pass", {"type": "zx-rewrite", "steps": []}))
    assert status(c) == "unsupported:evidence_type"
    c["requires"] = ["zx-rewrite"]
    assert status(seal(c)) == "unsupported:feature"
    wide = v11(equiv(circ(65), circ(65), "pass", {"type": "zx-rewrite", "steps": []}))
    assert status(wide) == "unsupported:evidence_type"
    assert status(v12(equiv(circ(65), circ(65), "pass", {"type": "zx-rewrite", "steps": []}))) == "valid"
    for path in sorted(EXAMPLES11.rglob("*.json")):  # the 1.1 examples are answered as before
        expect = "valid" if "invalid" not in path.parts else "invalid"
        assert qucert.check(path).status == expect, path.name
    for path in sorted(EXAMPLES.glob("*.json")):
        assert qucert.check(path).status == "valid"


# -- the claim (29.2, 33 point 1) and the tolerance (point 3) -----------------------------------------


def test_claims():
    cert = base()
    m = "invalid:malformed"
    for edit, expect in (
        (lambda c: c["claim"].update(verdict="fail"), m),
        (lambda c: c["claim"].update(up_to_global_phase=False), m),
        (lambda c: c["claim"].update(compare="measured"), m),
        (lambda c: c["claim"].update(up_to_global_phase=1), m),  # a boolean as an integer
        (lambda c: c["claim"].update(up_to_global_phase="true"), m),
        (lambda c: c["claim"].update(type="state"), m),
        (lambda c: c["claim"].update(type="trace"), "unsupported:claim_type"),
        (lambda c: c["claim"].update(extra=1), "unsupported:unknown_member"),
        (lambda c: c["claim"].update(atol=[-1, 1]), m),
        (lambda c: c["claim"].update(atol=[0, 1], scope="interpreted"), "valid"),
        (lambda c: c["claim"].update(b="a"), m),
        (lambda c: c.update(claim=[]), m),
    ):  # fmt: skip
        c = copy.deepcopy(cert)
        edit(c)
        assert status(seal(c)) == expect, c["claim"]
    # tau < 0: scope float, atol below delta (an angle read from a float has a shift)
    a = circ(1, g("rz", 0, a=[[1, 2, "3fe921fb54442d18"]]))
    c = zx_cert(a, a, [["id", 2]], atol=[0, 1], scope="float")
    assert status(c) == "invalid:not_proven"
    c = zx_cert(a, a, [["id", 2]], atol=[1, 1000], scope="float")
    assert status(c) == "valid"
    c = zx_cert(a, a, [["id", 2]], atol=[0, 1], scope="interpreted")
    assert status(c) == "valid"
    # widths differ
    c = zx_cert(circ(1), circ(2), [])
    assert status(c) == m


# -- the evidence (33 point 2) --------------------------------------------------------------------------


def with_steps(steps, cert=None):
    c = copy.deepcopy(cert or base())
    c["evidence"]["steps"] = steps
    return seal(c)


def test_evidence_members():
    c = copy.deepcopy(base())
    c["evidence"]["hint"] = 1
    assert status(seal(c)) == "unsupported:unknown_member"
    c["claim"]["verdict"] = "fail"  # an unknown member of the evidence is decided first
    assert status(seal(c)) == "unsupported:unknown_member"
    c = copy.deepcopy(base())
    del c["evidence"]["steps"]
    assert status(seal(c)) == "invalid:malformed"
    for steps in (None, {}, "id 2", 2, [[]]):
        assert status(with_steps(steps)) == "invalid:malformed", steps


def test_step_forms():
    m, r = "invalid:malformed", "unsupported:rewrite_rule"
    for steps, expect in (
        ([["id", 2]], "valid"),
        ([["id"]], m), ([["id", 2, 3]], m), ([["id", "2"]], m), ([["id", True]], m), ([["id", False]], m),
        ([["id", -1]], m), ([["id", [2]]], m), ([["id", None]], m), ([[2, "id"]], m), (["id", 2], m), ([[]], m),
        ([["id", 2**53 - 1]], "invalid:rewrite_step"),
        ([["pivot", 2]], m), ([["gf", 2, "3"]], m),
        ([["unfuse", 2, [], 2]], m), ([["unfuse", 2, [], True]], m), ([["unfuse", 2, [], -1]], m),
        ([["unfuse", 2, [1, 0], 0]], m), ([["unfuse", 2, [0, 0], 0]], m), ([["unfuse", 2, 0, 0]], m),
        ([["unfuse", 2, [True], 0]], m), ([["unfuse", 2, [0]]], m), ([["unfuse", 2, [0], 0, 1]], m),
        ([["supp", 2, 3]], r), ([["ID", 2]], r), ([["", 2]], r), ([["fuse", 2, 3]], r),
        # 33: each condition is decided for all steps before the next condition
        ([["supp"], ["id", "x"]], r), ([["id", "x"], ["supp"]], r), ([["supp"], 5], m), ([["supp"], []], m),
        ([["id", 2], ["supp"]], r),
    ):  # fmt: skip
        assert status(with_steps(steps)) == expect, steps


def test_step_limit():
    steps = [["id", 2]] + [["id", 3]] * 3
    assert status(with_steps(steps), limits=Limits(max_zx_steps=3)) == "unsupported:resource_limit"
    assert status(with_steps(steps), limits=Limits(max_zx_steps=4)) == "invalid:rewrite_step"
    assert status(with_steps([["id", 2], ["supp"]]), limits=Limits(max_zx_steps=1)) == "unsupported:resource_limit"
    assert Limits().max_zx_steps == 2**22 and Limits().max_zx_spiders == 2**22


def test_spider_limit_and_work():
    cert = base()  # the translation makes one spider
    assert status(cert, limits=Limits(max_zx_spiders=1)) == "valid"
    assert status(cert, limits=Limits(max_zx_spiders=0)) == "unsupported:resource_limit"
    # an invalid step found before the budget runs out is invalid; after, unsupported
    bad = with_steps([["id", 2], ["id", 2]])
    assert status(bad, limits=Limits(work_budget=9)) == "invalid:rewrite_step"
    assert status(bad, limits=Limits(work_budget=8)) == "unsupported:resource_limit"
    assert qucert.check(bad, limits=Limits(work_budget=8)).report["failed_step"] == 0
    # W = 2n + translation + steps; the report has it also when the end test fails
    assert qucert.check(with_steps([])).report["work"] == 8
    assert status(with_steps([])) == "invalid:not_proven"


# -- the replay (33 points 4 to 7) -------------------------------------------------------------------


def test_gate_set():
    x6 = g("x", 6, c=[[q, 1] for q in range(6)])
    assert status(zx_cert(circ(7, x6), circ(7, x6), [])) == "invalid:gate_set"
    x5 = g("x", 5, c=[[q, q % 2] for q in range(5)])
    assert status(zx_cert(circ(6, x5), circ(6, x5), [])) == "invalid:not_proven"  # in the gate set
    sw = g("swap", 4, 5, c=[[q, 1] for q in range(4)])
    assert status(zx_cert(circ(6, sw), circ(6), [])) == "invalid:not_proven"
    sw = g("swap", 5, 6, c=[[q, 1] for q in range(5)])
    assert status(zx_cert(circ(7), circ(7, sw), [])) == "invalid:gate_set"  # in b, inverted
    gp = g("gphase", a=[[1, 2]], c=[[q, 1] for q in range(6)])
    assert status(zx_cert(circ(6, gp), circ(6), [])) == "invalid:not_proven"
    gp = g("gphase", a=[[1, 2]], c=[[q, 0] for q in range(7)])
    assert status(zx_cert(circ(7, gp), circ(7), [])) == "invalid:gate_set"
    # the gate set is decided before the translation, before the budget can run out
    big = [g("h", 0)] * 50 + [x6]
    assert status(zx_cert(circ(7, *big), circ(7), []), limits=Limits(work_budget=20)) == "invalid:gate_set"
    # a tau < 0 is decided before the gate set (33 point 3)
    c = zx_cert(circ(7, x6, g("rz", 0, a=[[1, 2, "3fe921fb54442d18"]])), circ(7), [], atol=[0, 1], scope="float")
    assert status(c) == "invalid:not_proven"


def test_global_phase_and_angles():
    """gphase contributes nothing without controls; angle values are not reduced before they are
    scaled (30.2): rz(2 pi) under a control is a -pi on the control, not nothing."""
    assert status(zx_cert(circ(1, g("gphase", a=[[1, 1]])), circ(1), [])) == "valid"
    assert status(zx_cert(circ(1, g("z", 0)), circ(1, g("s", 0), g("s", 0)), [["id", 2]])) == "valid"
    # crz(2 pi) = diag(1, 1, 1, ... ) on the target with -1 on the control: it is z on the control
    crz = g("rz", 1, c=[[0, 1]], a=[[2, 0]])
    c = equiv(circ(2, crz), circ(2, g("z", 0)), "pass", ZX)
    d = diagram_of(c["circuits"])
    steps = simplify(d)
    assert d.is_identity()
    assert status(zx_cert(circ(2, crz), circ(2, g("z", 0)), steps)) == "valid"
    # and against the identity there is no derivation: a spider with phase pi remains
    d = diagram_of(equiv(circ(2, crz), circ(2), "pass", ZX)["circuits"])
    simplify(d)
    assert not d.is_identity()


def test_tampered_examples():
    """Tampering with the derivation of a valid example: the last step dropped, a step repeated, a step
    naming a vertex that is not there; and a changed circuit (a false claim) is never valid."""
    for name in sorted(TABLE):
        cert = load12(name)
        steps = cert["evidence"]["steps"]
        assert status(with_steps(steps[:-1], cert)) == "invalid:not_proven"
        for i in range(0, len(steps), max(1, len(steps) // 6)):
            if steps[i][0] in ("id", "lc", "pivot", "gf", "copy"):
                assert status(with_steps(steps[: i + 1] + [steps[i]] + steps[i + 1 :], cert)) == "invalid:rewrite_step"
            ghost = copy.deepcopy(steps)
            ghost[i][1] = 10**9
            assert status(with_steps(ghost, cert)) == "invalid:rewrite_step"
        # a different circuit b: an extra t gate, without the source text
        c = copy.deepcopy(cert)
        for circuit in c["circuits"].values():
            circuit.pop("source", None)
        c["circuits"]["b"]["gates"].append(g("t", 0))
        c["requires"] = [f for f in c["requires"] if f != "source-text"]
        assert status(seal(c)) in ("invalid:rewrite_step", "invalid:not_proven"), name


def test_zero_scalar_attempts():
    """x against nothing is false.  Its diagram is one spider with phase pi between Hadamard edges; no
    derivation reaches the identity, also none that tries to cut off the spider with phase pi."""
    a, b = circ(1, g("x", 0)), circ(1)
    for steps in (
        [["unfuse", 2, [0, 1], 0], ["id", 4]],
        [["unfuse", 2, [0, 1], 0], ["copy", 2], ["id", 4]],
        [["unfuse", 2, [0, 1], 0], ["id", 3], ["id", 2]],
        [["unfuse", 2, [], 1], ["copy", 4], ["id", 2]],
        [["unfuse", 2, [], 1], ["neg", 4]],
        [["unfuse", 2, [0], 1], ["lc", 3]],
        [["copy", 2]], [["neg", 2]], [["lc", 2]], [["id", 2]], [["pivot", 2, 0]],
    ):  # fmt: skip
        assert status(zx_cert(a, b, steps)).startswith("invalid:"), steps
    rng = random.Random(5)
    for _ in range(300):  # random applicable steps never reach the identity
        d = diagram_of(equiv(a, b, "pass", ZX)["circuits"])
        for _ in range(12):
            step = _random_step(d, rng)
            try:
                zx.apply_step(d, step, lambda w: None)
            except zx.StepFailure:
                continue
            assert not d.is_identity()


def _random_step(d, rng):
    vertices = sorted(d.adj)
    name = rng.choice(sorted(zx.RULES))
    v = rng.choice(vertices)
    if name in ("pivot", "gf"):
        return (name, v, rng.choice(vertices))
    if name == "unfuse":
        nbrs = sorted(d.adj[v])
        return (name, v, tuple(sorted(rng.sample(nbrs, rng.randint(0, len(nbrs))))), rng.randint(0, 1))
    return (name, v)


def test_reused_and_unknown_vertices():
    cert = load12("hsh-sdg-h-sdg-pass.json")
    assert status(with_steps([["lc", 3], ["id", 2], ["id", 2]], cert)) == "invalid:rewrite_step"
    assert status(with_steps([["lc", 3], ["lc", 3]], cert)) == "invalid:rewrite_step"
    assert status(with_steps([["lc", 5], ["id", 2]], cert)) == "invalid:rewrite_step"  # 5 is the next number
    assert status(with_steps([["lc", 0]], cert)) == "invalid:rewrite_step"  # a boundary vertex
    # unfuse makes the next two numbers; they can be named, and a removed number is not reused
    steps = [["unfuse", 2, [], 0], ["id", 5], ["lc", 3], ["id", 2], ["id", 4]]
    assert status(with_steps(steps, cert)) == "valid"
    assert status(with_steps([["unfuse", 2, [], 0], ["id", 6]] + steps[2:], cert)) == "invalid:rewrite_step"


# -- end to end: proofs built by the tests' own rewriter -------------------------------------------------

ONE = ["h", "s", "sdg", "t", "tdg", "x", "z", "y", "sx"]


def _random_circuit(rng, n, length):
    gates = []
    for _ in range(length):
        kind = rng.random()
        if kind < 0.45 or n == 1:
            gates.append(g(rng.choice(ONE), rng.randrange(n)))
        elif kind < 0.65:
            c, t = rng.sample(range(n), 2)
            gates.append(g("x", t, c=[[c, 1]]))
        elif kind < 0.75:
            c, t = rng.sample(range(n), 2)
            gates.append(g("z", t, c=[[c, 1]]))
        elif kind < 0.85:
            gates.append(g11("rz", rng.randrange(n), a=[rad(rng.choice([0.3, -1.25, 2.5]))]))
        elif kind < 0.93:
            gates.append(g("swap", *rng.sample(range(n), 2)))
        else:
            gates.append(g11("rzz", *rng.sample(range(n), 2), a=[rad(0.7)]))
    return gates


def _rewrite(gate, rng):
    """An equivalent sequence (up to a global phase) for one gate."""
    name, q, c = gate["g"], gate["q"], gate.get("c")
    if name == "t" and not c and rng.random() < 0.5:
        return [g("s", *q), g("tdg", *q)]
    if name == "s" and not c:
        return [g("t", *q), g("t", *q)]
    if name == "z" and not c:
        return [g("s", *q), g("s", *q)]
    if name == "x" and not c:
        return [g("h", *q), g("z", *q), g("h", *q)]
    if name == "x" and c and rng.random() < 0.7:
        return [g("h", *q), g("z", *q, c=c), g("h", *q)]
    if name == "z" and c:
        return [g("z", c[0][0], c=[[q[0], 1]])]
    if name == "swap":
        a, b = q
        return [g("x", b, c=[[a, 1]]), g("x", a, c=[[b, 1]]), g("x", b, c=[[a, 1]])]
    if name == "rzz":
        a, b = q
        return [g("x", b, c=[[a, 1]]), g11("rz", b, a=gate["a"]), g("x", b, c=[[a, 1]])]
    if name == "h" and rng.random() < 0.3:
        return [g("s", *q), g("sx", *q), g("s", *q)]
    return [gate] if rng.random() < 0.8 else [gate, g("h", q[0] if q else 0), g("h", q[0] if q else 0)]


def _equal_up_to_phase(n, a, b):
    c = ratio(unitary(n, a), unitary(n, b))
    return c is not None and abs(abs(c) - 1) < 1e-9


def test_end_to_end_random_proofs():
    rng = random.Random(2024)
    found = attempts = 0
    rules = set()
    for trial in range(80):
        n = rng.randint(1, 4)
        a = _random_circuit(rng, n, rng.randint(1, 12))
        b = [h for gate in a for h in _rewrite(gate, rng)] if trial % 3 else list(a)
        assert _equal_up_to_phase(n, a, b)
        circuits = {"a": circ(n, *a), "b": circ(n, *b)}
        d = diagram_of(circuits)
        steps = simplify(d)
        attempts += 1
        if not d.is_identity():
            continue
        found += 1
        rules.update(step[0] for step in steps)
        cert = zx_cert(circ(n, *a), circ(n, *b), steps)
        result = qucert.check(json.loads(json.dumps(cert)))
        assert result.ok, (result.reason, result.message)
        # mutations: the last step dropped, a step naming a vertex that is not there, a false claim
        if steps:
            assert status(with_steps(steps[:-1], cert)) == "invalid:not_proven"
            ghost = copy.deepcopy(steps)
            ghost[rng.randrange(len(ghost))][1] = 10**6
            assert status(with_steps(ghost, cert)) == "invalid:rewrite_step"
        extra = rng.choice([g("t", 0), g("h", 0), g("x", 0), g11("rz", 0, a=[rad(0.3)])])
        false = zx_cert(circ(n, *a), circ(n, *b, extra), steps)
        assert not _equal_up_to_phase(n, a, b + [extra])
        assert status(false) != "valid"
    print("end-to-end:", found, "of", attempts, sorted(rules))
    assert found >= attempts // 2 and rules == set(zx.RULES), (found, attempts, rules)


def test_false_claims_never_reach_the_identity():
    """The rewriter applied to false claims: whatever it finds is never a proof."""
    rng = random.Random(77)
    tried = 0
    for _ in range(60):
        n = rng.randint(1, 3)
        a = _random_circuit(rng, n, rng.randint(1, 6))
        extra = rng.choice([g("t", 0), g("h", 0), g("x", 0), g("s", 0), g11("rz", 0, a=[rad(1.5)])])
        if n > 1 and rng.random() < 0.5:
            extra = g("z", 1, c=[[0, 1]])
        b = [h for gate in a for h in _rewrite(gate, rng)] + [extra]
        if _equal_up_to_phase(n, a, b):
            continue
        tried += 1
        d = diagram_of({"a": circ(n, *a), "b": circ(n, *b)})
        steps = simplify(d)
        assert not d.is_identity()
        assert status(zx_cert(circ(n, *a), circ(n, *b), steps)) != "valid"
    assert tried >= 40


# -- 34: the size of a diagram; 38: clarifications within 1.2 --------------------------------------


def star(k):
    """A spider of phase pi/2 (vertex 5) with k + 2 neighbours of which no two are joined: `lc` on it makes
    (k + 2)(k + 1)/2 edges for k gates."""
    return [g("z", 0), g("h", 0), g("s", 0)] + [g("rzz", 0, 1, a=[[1, 3]])] * k + [g("h", 0), g("z", 0)]


def test_edge_limit():
    assert Limits().max_zx_edges == 2**22 == zx.MAX_EDGES and zx.MAX_SPIDERS == 2**22
    small = zx_cert(circ(2, *star(40)), circ(2), [["lc", 5]])
    d = diagram_of(small["circuits"])
    k = len(d.adj[5])
    assert k == 42 and d.phase[5] == zx.HALF_PI
    after = d.edges - k + k * (k - 1) // 2  # no two neighbours are joined: m = 0
    assert status(small) == "invalid:not_proven"
    assert status(small, limits=Limits(max_zx_edges=after)) == "invalid:not_proven"
    result = qucert.check(small, limits=Limits(max_zx_edges=after - 1))
    assert (result.status, result.reason, result.report["failed_step"]) == ("unsupported", "resource_limit", 0)
    full = qucert.check(small).report["work"]
    assert result.report["work"] == full  # the work of the step was charged before its size was tested
    # the translation: the limit is tested after every primitive and after the completion
    assert status(small, limits=Limits(max_zx_edges=d.edges)) == "unsupported:resource_limit"  # (the lc)
    assert status(zx_cert(circ(2, *star(40)), circ(2), []), limits=Limits(max_zx_edges=d.edges)) == "invalid:not_proven"
    result = qucert.check(small, limits=Limits(max_zx_edges=d.edges - 1))
    assert (result.status, result.reason) == ("unsupported", "resource_limit") and "failed_step" not in result.report
    # with the default limit: 2900 gates would make 4.2 million edges; refused without making them
    big = zx_cert(circ(2, *star(2900)), circ(2), [["lc", 5]])
    result = qucert.check(big)
    assert (result.status, result.reason, result.report["failed_step"]) == ("unsupported", "resource_limit", 0)
    # a pivot of the same shape
    fan = ([g("z", 0), g("h", 0), g("z", 1), g("h", 1), g("z", 1, c=[[0, 1]])] + [g("rzz", 0, 2, a=[[1, 3]])] * 2050
           + [g("rzz", 1, 2, a=[[1, 3]])] * 2050 + [g("h", 0), g("z", 0), g("h", 1), g("z", 1)])  # fmt: skip
    result = qucert.check(zx_cert(circ(3, *fan), circ(3), [["pivot", 8, 9]]))
    assert (result.status, result.reason, result.report["failed_step"]) == ("unsupported", "resource_limit", 0)


def test_spider_limit_counts_the_vertices_of_unfuse():
    cert = with_steps([["unfuse", 2, [], 0], ["id", 3], ["id", 2]])  # one spider, then three, then one
    assert status(cert) == "valid"
    assert status(cert, limits=Limits(max_zx_spiders=3)) == "valid"
    result = qucert.check(cert, limits=Limits(max_zx_spiders=2))
    assert (result.status, result.reason, result.report["failed_step"]) == ("unsupported", "resource_limit", 0)
    assert status(cert, limits=Limits(max_zx_edges=4)) == "valid"  # two boundary edges and the two of unfuse
    assert status(cert, limits=Limits(max_zx_edges=3)) == "unsupported:resource_limit"


def test_gf_on_two_spiders_that_are_each_others_hub():
    """32.5: `s` against `s` is one spider of phase 0; three unfuse and two pivot leave the pair 6-8 beside
    the wire, two spiders of phase 0 joined to each other only.  `gf` removes both (c = sqrt(2))."""
    a = circ(1, g("s", 0))
    steps = [["unfuse", 2, [], 1], ["unfuse", 3, [], 0], ["unfuse", 5, [], 1], ["pivot", 5, 7], ["pivot", 4, 3]]
    d = diagram_of(equiv(a, a, "pass", ZX)["circuits"])
    for step in steps:
        zx.apply_step(d, (step[0], *[tuple(x) if isinstance(x, list) else x for x in step[1:]]), lambda w: None)
    assert sorted(d.phase) == [2, 6, 8] and set(d.adj[6]) == {8} and set(d.adj[8]) == {6}
    assert d.phase[6] == d.phase[8] == zx.ZERO
    assert status(zx_cert(a, a, steps + [["gf", 6, 8], ["id", 2]])) == "valid"
    assert status(zx_cert(a, a, steps + [["gf", 8, 6], ["id", 2]])) == "valid"
    assert status(zx_cert(a, a, steps + [["id", 2]])) == "invalid:not_proven"


def test_order_of_checks_before_the_evidence():
    """29.1 (a) to (h): a file that is wrong in two places gets the result of the first."""
    t = circ(1, g("t", 0))
    cert = zx_cert(t, t, [["id", 2]])
    assert status(cert) == "valid"
    # an unknown member of the evidence and a wrong hash: the hashes come before anything looks into it
    c = copy.deepcopy(cert)
    c["evidence"]["hint"] = 1
    assert status(seal(copy.deepcopy(c))) == "unsupported:unknown_member"
    c["sha256"] = "0" * 64
    assert status(c) == "invalid:hash_mismatch"
    # a 1.1 file with this evidence and a circuit of 100 wires: malformed without `wide`, by the circuits
    wide = circ(100, g("t", 0))
    assert status(v11(equiv(wide, wide, "pass", {"type": "zx-rewrite", "steps": [["id", 200]]}), requires=[])) == (
        "invalid:malformed")
    assert status(v11(equiv(wide, wide, "pass", {"type": "zx-rewrite", "steps": [["id", 200]]}))) == (
        "unsupported:evidence_type")
    assert status(zx_cert(wide, wide, [["id", 200]])) == "valid"
    # `requires` with zx-rewrite and evidence of another type, and the reverse
    c = copy.deepcopy(cert)
    c["evidence"] = {"type": "phase-polynomial"}
    assert status(seal(c)) == "invalid:malformed"
    assert status(v12(equiv(t, t, "pass", {"type": "zx-rewrite", "steps": [["id", 2]]}), requires=[])) == (
        "invalid:malformed")
    # the ring order before the claim
    c = copy.deepcopy(cert)
    c["ring_order"], c["claim"]["verdict"] = 16, "fail"
    assert status(seal(c)) == "invalid:ring_order"


def test_gate_set_before_the_limits_of_the_translation():
    x5 = g("x", 0, c=[[q, 1] for q in range(1, 6)])
    x6 = g("x", 0, c=[[q, 1] for q in range(1, 7)])
    cert = zx_cert(circ(7, *([x5] * 30 + [x6])), circ(7), [])
    for limits in (Limits(), Limits(max_zx_spiders=10), Limits(max_zx_edges=10), Limits(work_budget=10)):
        result = qucert.check(cert, limits=limits)
        assert (result.status, result.reason, result.report["work"]) == ("invalid", "gate_set", 0)
    cert = zx_cert(circ(7, *([x5] * 30)), circ(7), [])
    for limits in (Limits(max_zx_spiders=10), Limits(max_zx_edges=10), Limits(work_budget=10)):
        assert status(cert, limits=limits) == "unsupported:resource_limit"
