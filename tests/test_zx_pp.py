"""Version 1.3 (spec part IV): the rule `pp` of evidence zx-rewrite, the file, its examples, hostile
steps, and end-to-end proofs found by the tests' own search (zxpp.py).

The soundness tests restate condition (A) and decide "the phase polynomial is kept" by brute force over
every assignment of bits (zxpp.py), not by the criterion (B) that qucert implements; on acceptance the
map of the diagram, evaluated as a tensor by the tests' own evaluator (zxeval.py), must be the same
before and after the step with the factor 1."""

import copy
import json
import random
import time
import tracemalloc
from fractions import Fraction
from itertools import combinations
from math import comb

import pytest

import qucert
from helpers import EXAMPLES12, EXAMPLES13, circ, equiv, g, load12, load13, seal, v12, v13, zx13_cert
from qucert import zx
from qucert.errors import Limits, Unsupported
from zxeval import evaluate
from zxgreedy import diagram_of
from zxpp import as_entry, condition_a, polynomial_kept, prove, terms, terms_closed

F = Fraction
HAND = sorted(p.name for p in EXAMPLES13.glob("*.json"))
EMITTED = sorted(f"emitted/{p.name}" for p in (EXAMPLES13 / "emitted").glob("*.json"))
REJECTED = sorted(f"{kind}/{p.name}" for kind in ("invalid", "unsupported") for p in (EXAMPLES13 / kind).glob("*.json"))
# Section 44: steps and work W of every valid example
TABLE = {
    "ccp-2pi-identity-pass.json": (14, 96), "emitted/c3x-c3x-equiv-pass.json": (35, 427),
    "emitted/c3z-other-target-equiv-pass.json": (35, 431), "emitted/grover5-diffusion-equiv-pass.json": (78, 1349),
}  # fmt: skip
# Section 44: the files that must be rejected, with the index of the step where the replay stops
REJECTS = {
    "invalid/pp-not-constant.json": ("invalid:rewrite_step", 3), "invalid/pp-cz-vs-identity.json": ("invalid:rewrite_step", 2),
    "invalid/pp-t-vs-identity.json": ("invalid:rewrite_step", 1), "invalid/pp-not-a-leaf.json": ("invalid:rewrite_step", 0),
    "invalid/pp-two-hubs-joined.json": ("invalid:rewrite_step", 5), "invalid/pp-unsorted.json": ("invalid:malformed", None),
    "invalid/pp-not-lowest-terms.json": ("invalid:malformed", None), "invalid/pp-phase-out-of-range.json": ("invalid:malformed", None),
    "invalid/pp-missing-feature.json": ("invalid:malformed", None), "invalid/pp-feature-without-step.json": ("invalid:malformed", None),
    "invalid/number-and-unknown-rule.json": ("invalid:malformed", None),
    "unsupported/pp-in-version-1.2.json": ("unsupported:rewrite_rule", None),
    "unsupported/pp-feature-in-version-1.2.json": ("unsupported:feature", None),
    "unsupported/unknown-rule.json": ("unsupported:rewrite_rule", None),
}  # fmt: skip
CCP = "ccp-2pi-identity-pass.json"
PP_STEP = 3  # the index of the pp step of the hand-written example
W_BEFORE_PP = 29  # the work before it: 26 for the translation, 3 for the unfuse steps


def status(cert, **kw) -> str:
    result = qucert.check(cert, **kw)
    return f"{result.status}:{result.reason}" if result.reason else result.status


def documented(name: str) -> str:
    words = load13(name)["context"]["description"].split()
    return f"{words[-2]}:{words[-1]}"


def with_steps(cert: dict, steps, **kw) -> dict:
    c = copy.deepcopy(cert)
    c["evidence"]["steps"] = steps
    return v13(c, **kw)


def ccp() -> dict:
    return load13(CCP)


def ccp_with_pp(entries) -> dict:
    """The hand-written example with another argument for its pp step."""
    c = ccp()
    steps = copy.deepcopy(c["evidence"]["steps"])
    steps[PP_STEP] = ["pp", entries]
    return with_steps(c, steps)


# -- the examples (section 44) ---------------------------------------------------------------------


def test_example_set_is_complete():
    assert set(HAND) | set(EMITTED) == set(TABLE)
    assert set(REJECTED) == set(REJECTS)


@pytest.mark.parametrize("name", sorted(TABLE))
def test_valid_examples(name):
    result = qucert.check(EXAMPLES13 / name)
    assert result.status == "valid", result.message
    assert (result.report["steps"], result.report["work"]) == TABLE[name]
    assert result.report["evidence"] == "zx-rewrite" and result.report["qucert_version"] == "1.3"
    assert "zx-pp" in result.report["requires"] and "zx-rewrite" in result.report["requires"]
    assert status(EXAMPLES13 / name, limits=Limits(work_budget=TABLE[name][1])) == "valid"
    assert status(EXAMPLES13 / name, limits=Limits(work_budget=TABLE[name][1] - 1)) == "unsupported:resource_limit"


@pytest.mark.parametrize("name", REJECTED)
def test_rejected_examples(name):
    expect, failed = REJECTS[name]
    assert status(EXAMPLES13 / name) == documented(name) == expect
    assert qucert.check(EXAMPLES13 / name).report.get("failed_step") == failed


def test_number_rule_is_decided_when_the_file_is_read():
    """16.1, 41 and 46: a JSON number that is not an integer below 2^53 in magnitude makes the file
    malformed when it is read, before the version, an unknown member, an unknown feature or an unknown
    rule is looked at, and the report has no work.  (The example invalid/number-and-unknown-rule.json is
    one such file; these are the others that the comparison with qassert's reference checker met.)"""
    result = qucert.check(EXAMPLES13 / "invalid/number-and-unknown-rule.json")
    assert (result.status, result.reason) == ("invalid", "malformed")
    assert "work" not in result.report and "failed_step" not in result.report

    def set_big(c):
        c["evidence"]["steps"][PP_STEP][1][-1][0] = 2**53

    def set_real(c):
        c["evidence"]["steps"][PP_STEP][1][0][1] = 1.0

    def in_context(c):
        c.setdefault("context", {})["n"] = [-(2**53)]

    others = {
        "alone": (lambda c: None, "invalid:rewrite_step"),
        "another major version": (lambda c: c.update(qucert_version="2.0", requires=["zx-rewrite"]), "unsupported:version"),
        "unknown member": (lambda c: c.update(zz=1), "unsupported:unknown_member"),
        "unknown feature": (lambda c: c["requires"].append("zz-later"), "unsupported:feature"),
        "zx-pp in a 1.2 file": (lambda c: c.update(qucert_version="1.2"), "unsupported:feature"),
        "unknown rule": (lambda c: c["evidence"]["steps"].append(["supp", 1]), "unsupported:rewrite_rule"),
        "unknown member of evidence": (lambda c: c["evidence"].update(more=1), "unsupported:unknown_member"),
    }  # fmt: skip
    for name, (other, without) in others.items():
        for number in (set_big, set_real, in_context):
            c = ccp()
            other(c)
            number(c)
            for given in (c, json.dumps(c).encode("utf-8")):  # the value in memory, and the bytes of the file
                result = qucert.check(given)
                assert (result.status, result.reason) == ("invalid", "malformed"), (name, number.__name__)
                assert "work" not in result.report and "failed_step" not in result.report
        c = ccp()  # the other fault with the largest JSON number instead: answered as before
        other(c)
        c["evidence"]["steps"][PP_STEP][1][-1][0] = 2**53 - 1
        assert status(seal(c)) == without, name
    # an Integer string of the wrong form is not a matter of reading: it is met where its member is validated
    c = ccp()
    c["evidence"]["steps"][PP_STEP][1][-1][0] = str(2**53)
    c["evidence"]["steps"].append(["supp", 1])
    assert status(seal(c)) == "unsupported:rewrite_rule"


def test_hand_written_example_in_detail():
    """The table of section 44: W = 26 after the translation, the pp step charged 38 with T = 18."""
    cert = ccp()
    steps = cert["evidence"]["steps"]
    assert steps[PP_STEP] == ["pp", [[9, 0, 0], [12, 0, 0], [14, 0, 0], [16, 0, 0], [18, 0, 0], [20, 0, 0], [22, 0, 0]]]
    d = diagram_of(cert["circuits"])
    assert len(d.phase) == 11
    for step in steps[:PP_STEP]:
        zx.apply_step(d, tuple(step[:2]) + (tuple(step[2]), step[3]), lambda w: None)
    entries = [tuple(e) for e in steps[PP_STEP][1]]
    assert condition_a(d, entries) and polynomial_kept(d, entries)
    assert terms(d, entries) == terms_closed(d, entries) == 18
    charged = []
    zx.apply_step(d, ("pp", tuple(entries)), charged.append)
    assert charged == [38]
    # cut the derivation after the pp step: not the identity diagram, so not_proven, with W = 29 + 38
    c = with_steps(cert, steps[: PP_STEP + 1])
    result = qucert.check(c)
    assert (result.status, result.reason, result.report["work"]) == ("invalid", "not_proven", W_BEFORE_PP + 38)


@pytest.mark.parametrize("name", EMITTED)
def test_emitted_examples_carry_their_source(name):
    cert = load13(name)
    sources = {cname: (EXAMPLES13 / "emitted" / "sources" / c["source"]["name"]).read_bytes()
               for cname, c in cert["circuits"].items()}  # fmt: skip
    result = qucert.check(cert, sources=sources)
    assert result.ok and all(c["source_text_checked"] and c["source_compared"] for c in result.report["circuits"].values())
    assert cert["requires"] == ["source-text", "zx-pp", "zx-rewrite"]
    pps = [s for s in cert["evidence"]["steps"] if s[0] == "pp"]
    assert pps
    # every pp step of the emitted files: its entries set new phases; zeroing one more leaf breaks it
    steps = cert["evidence"]["steps"]
    i = steps.index(pps[0])
    bad = copy.deepcopy(steps)
    bad[i][1][0][1:] = [1, 2] if bad[i][1][0][1:] != [1, 2] else [3, 2]
    assert status(with_steps(cert, bad)) == "invalid:rewrite_step"
    assert qucert.check(with_steps(cert, bad)).report["failed_step"] == i


def test_older_checker_answers():
    """44: a 1.2 checker answers unsupported for every file of the directory; here, the same files read
    with another minor version.  As 1.2 files: zx-pp is no feature (step 3 of 16.1), and without it a
    pp step is an unknown rule; as 1.1 files every feature of part III and IV is unknown; 1.0 has no
    `requires`; a minor version above 3 is processed by the rules of 1.3."""
    for name in sorted(TABLE):
        cert = load13(name)
        for version, expect in (("1.2", "unsupported:feature"), ("1.1", "unsupported:feature"),
                                ("1.0", "unsupported:unknown_member"), ("1.4", "valid"), ("1.30", "valid"),
                                ("2.3", "unsupported:version")):  # fmt: skip
            c = copy.deepcopy(cert)
            c["qucert_version"] = version
            assert status(seal(c)) == expect, (name, version)
        c = copy.deepcopy(cert)
        c["qucert_version"] = "1.2"
        c["requires"].remove("zx-pp")
        assert status(seal(c)) == "unsupported:rewrite_rule", name


# -- the version and feature matrix (39.1) -----------------------------------------------------------


def no_pp_cert():
    """h t h = rx(pi/4), a derivation without pp."""
    return equiv(circ(1, g("h", 0), g("t", 0), g("h", 0)), circ(1, g("rx", 0, a=[[1, 2]])), "pass",
                 {"type": "zx-rewrite", "steps": [["id", 2]]})  # fmt: skip


@pytest.mark.parametrize(
    "version,pp,requires,expect",
    [
        # 1.3 files
        ("1.3", True, ["zx-pp", "zx-rewrite"], "valid"),
        ("1.3", True, ["zx-rewrite"], "invalid:malformed"),
        ("1.3", True, ["zx-pp"], "invalid:malformed"),
        ("1.3", True, ["zx-rewrite", "zx-pp"], "invalid:malformed"),  # not in byte order
        ("1.3", False, ["zx-rewrite"], "valid"),
        ("1.3", False, ["zx-pp", "zx-rewrite"], "invalid:malformed"),
        ("1.3", False, [], "invalid:malformed"),
        ("1.3", True, ["zx-pp", "zx-pq", "zx-rewrite"], "unsupported:feature"),
        ("1.4", True, ["zx-pp", "zx-rewrite"], "valid"),
        # 1.2 files: zx-pp is not a name of that version, pp not one of its rules
        ("1.2", True, ["zx-pp", "zx-rewrite"], "unsupported:feature"),
        ("1.2", True, ["zx-rewrite"], "unsupported:rewrite_rule"),
        ("1.2", True, [], "invalid:malformed"),
        ("1.2", False, ["zx-rewrite"], "valid"),
        ("1.2", False, ["zx-pp", "zx-rewrite"], "unsupported:feature"),
        # 1.1 and 1.0 files
        ("1.1", True, ["zx-pp", "zx-rewrite"], "unsupported:feature"),
        ("1.1", True, ["zx-pp"], "unsupported:feature"),
        ("1.1", True, [], "unsupported:evidence_type"),
        ("1.1", False, [], "unsupported:evidence_type"),
        ("1.0", True, ["zx-pp", "zx-rewrite"], "unsupported:unknown_member"),
    ],
)
def test_version_feature_matrix(version, pp, requires, expect):
    cert = ccp() if pp else v13(no_pp_cert())
    cert["qucert_version"] = version
    cert["requires"] = requires
    assert status(seal(cert)) == expect


def test_feature_detection_is_on_the_json_shape():
    """39.1 and 41: zx-pp exactly when some step is a non-empty array whose first element is the string
    "pp", whatever else the step is; such a step with malformed arguments in a file that lists zx-pp
    is malformed in point 2 of the check, not in (d)."""
    base = no_pp_cert()
    for steps, listed, expect in (
        ([["id", 2], ["pp"]], True, "invalid:malformed"),  # one element
        ([["id", 2], ["pp", 5]], True, "invalid:malformed"),
        ([["id", 2], ["pp", [], []]], True, "invalid:malformed"),
        ([["id", 2], ["pp", [[2, 2, 1]]]], True, "invalid:malformed"),
        ([["id", 2], ["pp", []]], True, "valid"),  # the empty step does nothing
        ([["pp", []], ["id", 2]], True, "valid"),
        ([["id", 2], ["pp", []]], False, "invalid:malformed"),  # without the feature: by (d)
        ([["id", 2], ["PP", []]], False, "unsupported:rewrite_rule"),  # not the string pp
        ([["id", 2], [["pp"], []]], False, "invalid:malformed"),  # first element not a string
        ([["id", 2], []], False, "invalid:malformed"),
    ):
        c = copy.deepcopy(base)
        c["evidence"]["steps"] = steps
        req = ["zx-pp", "zx-rewrite"] if listed else ["zx-rewrite"]
        assert status(v13(c, requires=req)) == expect, steps
    # a step array that is not a list, or evidence of another type: no zx-pp
    c = copy.deepcopy(base)
    c["evidence"]["steps"] = {"0": ["pp", []]}
    assert status(v13(c, requires=["zx-rewrite"])) == "invalid:malformed"
    assert status(v13(copy.deepcopy(c), requires=["zx-pp", "zx-rewrite"])) == "invalid:malformed"
    other = equiv(circ(1, g("t", 0), g("t", 0)), circ(1, g("s", 0)), "pass", {"type": "phase-polynomial", "steps": [["pp", []]]},
                  phase=False)  # fmt: skip
    assert status(v13(copy.deepcopy(other), requires=["zx-pp"])) == "invalid:malformed"
    assert status(v13(copy.deepcopy(other), requires=[])) == "unsupported:unknown_member"


def test_pp_in_a_minor_two_file_after_the_forms():
    """33 point 2 in a 1.2 file: malformed step forms come before unknown rules, unknown rules (pp among
    them) before the arguments of the other steps."""
    base = no_pp_cert()
    for steps, expect in (
        ([["pp", []], ["id", "x"]], "unsupported:rewrite_rule"),
        ([["pp", "anything"], []], "invalid:malformed"),
        ([["pp", [[9, 0, 0]]], ["id", 2]], "unsupported:rewrite_rule"),
    ):
        c = copy.deepcopy(base)
        c["evidence"]["steps"] = steps
        assert status(v12(c)) == expect, steps


def test_earlier_versions_are_unchanged():
    for path in sorted(EXAMPLES12.rglob("*.json")):
        expect = documented12(path)
        assert status(path) == expect, path.name
    for name in ("hth-rx-pass.json", "emitted/toffoli-clifford-t-equiv-pass.json"):  # a 1.2 file as 1.3
        c = load12(name)
        c["qucert_version"] = "1.3"
        assert status(seal(c)) == "valid"


def documented12(path) -> str:
    if "invalid" in path.parts or "unsupported" in path.parts:
        words = __import__("json").loads(path.read_text())["context"]["description"].split()
        return f"{words[-2]}:{words[-1]}"
    return "valid"


# -- the form of a step (40.1, 41 point 2) -----------------------------------------------------------


@pytest.mark.parametrize(
    "entries",
    [
        5, "[]", {"0": [9, 0, 0]}, None,
        [[9, 0]], [[9, 0, 0, 0]], [9, 0, 0], [[]], [(9, 0, 0), 5],
        [[9, 2, 1]], [[9, 4, 2]], [[9, 2, 0]], [[9, 0, 1]], [[9, 0, 29]],  # not in lowest terms, not below 2 pi
        [[9, 1, 30]], [[9, 0, 30]], [[9, 1, -1]], [[9, -1, 0]], [[9, 2**31, 30]],  # out of range
        [[9, 4, 1]], [[9, 2**30, 29]], [[9, 2**30 + 1, 29]],  # m >= 2^(k+1)
        [[2**53, 0, 0]], [[-1, 0, 0]],
        [[True, 0, 0]], [[9, True, 0]], [[9, 1, False]], [[9, "1", 0]], [["9", 0, 0]], [[9, 1, "0"]],
        [[9, 0, 0], [9, 1, 0]], [[12, 0, 0], [9, 0, 0]],  # not strictly ascending
        [[9, 0, 0], [14, 0, 0], [12, 0, 0]],
    ],
)
def test_malformed_entries(entries):
    result = qucert.check(ccp_with_pp(entries))
    assert (result.status, result.reason) == ("invalid", "malformed"), entries
    # decided before the replay (an integer of 2^53 or more is refused already by the parser, section 11)
    assert "failed_step" not in result.report and result.report.get("work", 0) == 0


@pytest.mark.parametrize(
    "entries,failed",
    [
        ([[9, 1, 29]], PP_STEP),  # a phase pi / 2^29 is well formed, and does not keep the polynomial
        ([[9, 2**30 - 1, 29]], PP_STEP),
        ([[9, 1, 0]], PP_STEP),
        ([[9, 1, 0], [12, 1, 0]], PP_STEP),
        ([[9, 3, 1]], PP_STEP + 1),  # its present phase: delta = 0; then ["copy", 9] fails on 3 pi/2
        ([], PP_STEP + 1),  # the step does nothing; the same copy fails
    ],
)
def test_well_formed_entries(entries, failed):
    result = qucert.check(ccp_with_pp(entries))
    assert (result.status, result.reason, result.report["failed_step"]) == ("invalid", "rewrite_step", failed)


def test_the_empty_step():
    """40.1: no entries, nothing changes, work 1."""
    cert = ccp()
    steps = copy.deepcopy(cert["evidence"]["steps"])
    for at in (0, PP_STEP, len(steps)):
        s = steps[:at] + [["pp", []]] + steps[at:]
        result = qucert.check(with_steps(cert, s))
        assert result.ok and result.report["work"] == TABLE[CCP][1] + 1, at
    d = zx.Diagram(1)
    d.add_edge(0, 1, 0)
    charged = []
    zx.apply_step(d, ("pp", ()), charged.append)
    assert charged == [1] and d.is_identity()


# -- the order of the tests and the work reported (40.4, 41) -----------------------------------------


def test_order_of_tests_and_reported_work():
    """(A); the limit on T, nothing charged; the work; (B), with its charge; the effect."""
    full = [[9, 0, 0], [12, 0, 0], [14, 0, 0], [16, 0, 0], [18, 0, 0], [20, 0, 0], [22, 0, 0]]
    broken = [e if e[0] != 18 else [18, 1, 1] for e in full]  # (B) fails: c_{6} = 7/2 (T = 17)

    def run(entries, **limits):
        r = qucert.check(ccp_with_pp(entries), limits=Limits(**limits) if limits else None)
        return f"{r.status}:{r.reason}", r.report.get("work"), r.report.get("failed_step")

    # (A) fails: nothing charged for the step, whatever the terms and the budget
    not_a = full + [[23, 0, 0]]  # 23 is no vertex
    assert run(not_a) == ("invalid:rewrite_step", W_BEFORE_PP, PP_STEP)
    assert run(not_a, max_zx_pp_terms=0) == ("invalid:rewrite_step", W_BEFORE_PP, PP_STEP)
    assert run(not_a, work_budget=W_BEFORE_PP) == ("invalid:rewrite_step", W_BEFORE_PP, PP_STEP)
    # T over the limit: resource_limit before the work, reported without the step
    assert run(full, max_zx_pp_terms=17) == ("unsupported:resource_limit", W_BEFORE_PP, PP_STEP)
    assert run(full, max_zx_pp_terms=18)[0] == "valid:None"
    assert run(broken, max_zx_pp_terms=16) == ("unsupported:resource_limit", W_BEFORE_PP, PP_STEP)  # (B) never reached
    assert run(broken, max_zx_pp_terms=17) == ("invalid:rewrite_step", W_BEFORE_PP + 37, PP_STEP)
    # the work over the budget: resource_limit with the charge, also when (B) would fail
    assert run(full, work_budget=W_BEFORE_PP + 37) == ("unsupported:resource_limit", W_BEFORE_PP + 38, PP_STEP)
    assert run(full, work_budget=W_BEFORE_PP + 38)[0] == "unsupported:resource_limit"  # a later step goes over
    assert run(broken, work_budget=W_BEFORE_PP + 36) == ("unsupported:resource_limit", W_BEFORE_PP + 37, PP_STEP)
    assert run(broken, work_budget=W_BEFORE_PP + 37) == ("invalid:rewrite_step", W_BEFORE_PP + 37, PP_STEP)
    # each kind of failure of (A) is the same result, with nothing charged
    for entries in (
        [[6, 0, 0]],  # a wire spider of degree 5: not a leaf
        [[0, 0, 0]],  # a boundary vertex
        [[8, 0, 0]],  # a hub, degree 3
        [[2**40, 0, 0]],
        [[9, 0, 0], [16, 0, 0], [17, 0, 0]],  # 17 is the hub of leaf 18, of degree 2, and not a leaf
    ):
        assert run(entries) == ("invalid:rewrite_step", W_BEFORE_PP, PP_STEP), entries


def test_condition_a_cases():
    """(A) on hand-made diagrams: each clause, with the leaf's and hub's role."""

    def gadget(d, P, hub_phase=zx.ZERO, leaf_phase=(F(0), F(1, 4))):
        h = d.new(hub_phase)
        leaf = d.new(leaf_phase)
        d.add_edge(h, leaf, 1)
        for v in P:
            d.add_edge(h, v, 1)
        return h, leaf

    def outcome(d, entries):
        try:
            zx.apply_step(copy.deepcopy(d), ("pp", tuple(entries)), lambda w: None)
            return "ok"
        except zx.StepFailure:
            return "fail"

    d = zx.Diagram(1)
    a = d.new()
    d.add_edge(0, a, 0)
    d.add_edge(a, 1, 0)
    b = d.new()
    d.add_edge(a, b, 1)
    h1, l1 = gadget(d, [a, b])
    h2, l2 = gadget(d, [a, b])
    h3, l3 = gadget(d, [a], hub_phase=zx.PI)
    h4, l4 = gadget(d, [0 + a])  # joined to h1 below
    d.add_edge(h4, h1, 1)
    h5 = d.new()  # a hub with a boundary neighbour: rewire output 1
    d.remove_edge(a, 1)
    d.add_edge(h5, 1, 0)
    d.add_edge(h5, a, 1)
    l5 = d.new((F(0), F(1, 4)))
    d.add_edge(h5, l5, 1)
    second = d.new((F(0), F(3, 4)))  # a second leaf on h2
    d.add_edge(h2, second, 1)
    assert outcome(d, [(l2, 0, 0)]) == "fail"  # P2 = {a, b, second}: the polynomial is not kept
    assert outcome(d, [(l2, 1, 2)]) == "ok"
    assert outcome(d, [(l2, 1, 2), (second, 3, 2)]) == "fail"  # one hub, two entries
    assert outcome(d, [(l3, 0, 0)]) == "fail"  # hub phase pi
    assert outcome(d, [(l1, 1, 2), (l4, 1, 2)]) == "fail"  # hubs joined
    assert outcome(d, [(l1, 1, 2)]) == "ok" and outcome(d, [(l4, 1, 2)]) == "ok"
    assert outcome(d, [(l5, 1, 2)]) == "fail"  # a boundary neighbour of the hub
    assert outcome(d, [(a, 1, 2)]) == "fail" and outcome(d, [(h1, 0, 0)]) == "fail" and outcome(d, [(0, 0, 0)]) == "fail"
    assert outcome(d, [(10**6, 0, 0)]) == "fail"
    # the pair of 40.5: either as the leaf when the other has phase 0, never both
    p = zx.Diagram(0)
    u, v = p.new((F(0), F(1, 2))), p.new(zx.ZERO)
    p.add_edge(u, v, 1)
    assert outcome(p, [(u, 3, 1)]) == "ok"  # P empty: any phase
    assert outcome(p, [(v, 1, 3)]) == "fail"  # its hub u has phase pi/2
    p.phase[u] = zx.ZERO
    assert outcome(p, [(v, 1, 3)]) == "ok" and outcome(p, [(u, 1, 3)]) == "ok"
    assert outcome(p, [(u, 1, 1), (v, 3, 1)]) == "fail"  # the two hubs are joined: (A) excludes the zero


# -- soundness on random diagrams (40.5) -------------------------------------------------------------

LEAF_PHASES = [F(m, 4) for m in range(8)] + [F(1, 8), F(13, 8), F(3, 16), F(1, 2**29)]


def random_gadget_diagram(rng):
    """Spiders with random edges and boundary edges, and phase gadgets on random sets of them (hubs of
    phase 0 mostly, some of phase pi or joined to each other or to the boundary; leaves with dyadic
    phases, some with a radian part; a second leaf on some hub; a gadget on nothing)."""
    n = rng.choice([0, 1, 1, 2])
    d = zx.Diagram(n)
    vs = [d.new((F(rng.choice([0, 0, 0, 1, -3])), F(rng.randrange(8), 4))) for _ in range(rng.randint(1, 4))]
    for i in range(len(vs)):
        for j in range(i + 1, len(vs)):
            if rng.random() < 0.4:
                d.add_edge(vs[i], vs[j], 1)
    leaves, hubs = [], []
    for _ in range(rng.randint(1, 5)):
        h = d.new(zx.ZERO if rng.random() < 0.85 else zx.PI)
        leaf = d.new((F(rng.choice([0, 0, 0, 1])) / 8, rng.choice(LEAF_PHASES)))
        d.add_edge(h, leaf, 1)
        P = rng.sample(vs, rng.randint(0, len(vs)))
        if hubs and rng.random() < 0.25:  # the same set as another gadget
            P = sorted(w for w in d.adj[rng.choice(hubs)] if w in vs)
        for v in P:
            d.add_edge(h, v, 1)
        if rng.random() < 0.1 and hubs:
            d.add_edge(h, rng.choice(hubs), 1)
        if rng.random() < 0.1:
            extra = d.new((F(0), rng.choice(LEAF_PHASES)))
            d.add_edge(h, extra, 1)
            leaves.append(extra)
        leaves.append(leaf)
        hubs.append(h)
    boundary = list(range(2 * n))
    rng.shuffle(boundary)
    for b in boundary:
        if not d.adj[b]:
            target = rng.choice(vs + hubs if rng.random() < 0.15 else vs)
            d.add_edge(b, target, rng.randint(0, 1))
    return d, leaves, vs, hubs


def random_entries(rng, d, leaves, vs, hubs):
    pool = leaves + (vs + hubs + list(range(2 * d.n)) + [d.next + 5] if rng.random() < 0.2 else [])
    chosen = sorted(set(rng.sample(pool, rng.randint(0, min(len(pool), 4)))))
    entries = []
    for g_ in chosen:
        if rng.random() < 0.5 and g_ in d.phase:
            target = (d.phase[g_][1] + rng.choice([F(0), F(1), F(1, 2), F(3, 2), F(1, 4), F(-1, 4)])) % 2
        else:
            target = rng.choice(LEAF_PHASES)
        entries.append(tuple(as_entry(g_, target)))
    return entries


def test_pp_soundness_random():
    """For every random step: qucert accepts exactly when (A) holds and the phase polynomial is kept (by
    brute force); then the tensor before equals the tensor after (factor 1), only the named leaves
    changed and only in the part in pi, and the work is 1 + sum deg(h_i) + T with T counted by
    enumeration.  When (A) holds and the polynomial is not kept, the step has been charged."""
    rng = random.Random(1303)
    stats = {"accepted": 0, "polynomial": 0, "condition_a": 0, "nontrivial": 0}
    for _ in range(3000):
        d, leaves, vs, hubs = random_gadget_diagram(rng)
        for _ in range(4):
            entries = random_entries(rng, d, leaves, vs, hubs)
            holds_a = condition_a(d, entries)
            kept = holds_a and polynomial_kept(d, entries)
            before = copy.deepcopy(d)
            charged = []
            try:
                zx.apply_step(d, ("pp", tuple(entries)), charged.append)
                accepted = True
            except zx.StepFailure:
                accepted = False
            assert accepted == kept, (entries, before.adj, before.phase)
            if not holds_a:
                stats["condition_a"] += 1
                assert charged == []
                continue
            work = 1 + sum(len(before.adj[next(iter(before.adj[g_]))]) for g_, _, _ in entries) + terms(before, entries)
            assert charged == [work] and terms_closed(before, entries) == terms(before, entries)
            if not accepted:
                stats["polynomial"] += 1
                d = before
                continue
            stats["accepted"] += 1
            named = {g_ for g_, _, _ in entries}
            assert d.adj == before.adj and d.next == before.next and d.edges == before.edges
            for v in before.phase:
                if v in named:
                    m, k = next((m, k) for g_, m, k in entries if g_ == v)
                    assert d.phase[v] == (before.phase[v][0], F(m, 2**k))
                else:
                    assert d.phase[v] == before.phase[v]
            if any(d.phase[v] != before.phase[v] for v in named):
                stats["nontrivial"] += 1
                A, B = evaluate(before.n, before.adj, before.phase), evaluate(d.n, d.adj, d.phase)
                assert all(abs(x - y) < 1e-9 for ra, rb in zip(A, B) for x, y in zip(ra, rb)), entries
    assert min(stats.values()) > 100, stats


def test_criterion_is_exact_on_small_nests():
    """The exactness of 40.5: on gadgets on every non-empty subset of up to three spiders, every choice
    of differences that are multiples of pi/4 is accepted exactly when the polynomial is kept."""
    rng = random.Random(7)
    for m in (1, 2, 3):
        d = zx.Diagram(0)
        spiders = [d.new() for _ in range(m)]
        gadgets = []
        for mask in range(1, 1 << m):
            h = d.new()
            leaf = d.new((F(0), F(rng.randrange(8), 4)))
            d.add_edge(h, leaf, 1)
            for i in range(m):
                if mask >> i & 1:
                    d.add_edge(h, spiders[i], 1)
            gadgets.append(leaf)
        trials = 8 ** len(gadgets) if m < 3 else 3000
        for t in range(trials):
            if m < 3:
                new = [F((t >> (3 * i)) & 7, 4) for i in range(len(gadgets))]
            else:
                new = [F(rng.randrange(8), 4) for _ in gadgets]
            entries = [tuple(as_entry(leaf, p)) for leaf, p in zip(gadgets, new)]
            kept = polynomial_kept(d, entries)
            try:
                zx.apply_step(copy.deepcopy(d), ("pp", tuple(entries)), lambda w: None)
                assert kept, entries
            except zx.StepFailure:
                assert not kept, entries


def restated_b(d, entries) -> bool:
    """(B) of 40.2 as written: every c_M, formed by enumeration with Fractions, is an even integer."""
    c = {}
    for g_, m, k in entries:
        (h,) = d.adj[g_]
        P = sorted(set(d.adj[h]) - {g_})
        delta = (d.phase[g_][1] - F(m, 2**k)) % 2
        if delta:
            e = delta.denominator.bit_length() - 1
            for size in range(1, e + 2):
                for M in combinations(P, size):
                    c[M] = c.get(M, F(0)) + delta * (-2) ** (size - 1)
    return all(v.denominator == 1 and v.numerator % 2 == 0 for v in c.values())


def test_criterion_on_larger_sets():
    """Gadgets on random subsets of up to 8 spiders with differences of denominator up to 2^5, many of
    them chosen to cancel: qucert accepts exactly when (B) restated with Fractions holds, which is
    exactly when the polynomial is kept (brute force over 2^8 assignments)."""
    rng = random.Random(11)
    counts = [0, 0]
    for _ in range(600):
        d = zx.Diagram(0)
        spiders = [d.new() for _ in range(rng.randint(1, 8))]
        leaves = []
        sets = []
        for _ in range(rng.randint(1, 7)):
            P = rng.choice(sets) if sets and rng.random() < 0.3 else rng.sample(spiders, rng.randint(0, len(spiders)))
            sets.append(P)
            h = d.new()
            leaf = d.new((F(0), F(rng.randrange(64), 32)))
            d.add_edge(h, leaf, 1)
            for v in P:
                d.add_edge(h, v, 1)
            leaves.append(leaf)
        if rng.random() < 0.5:  # a nest: one gadget on every non-empty subset of some spiders, phases that cancel
            sub = rng.sample(spiders, rng.randint(1, min(4, len(spiders))))
            k = len(sub) - 1
            for mask in range(1, 1 << len(sub)):
                P = [sub[i] for i in range(len(sub)) if mask >> i & 1]
                h = d.new()
                sign = 1 if len(P) % 2 else -1
                leaf = d.new((F(0), F(sign, 2**k) % 2))
                d.add_edge(h, leaf, 1)
                for v in P:
                    d.add_edge(h, v, 1)
                leaves.append(leaf)
        chosen = sorted(rng.sample(leaves, rng.randint(1, len(leaves))))
        entries = []
        for leaf in chosen:
            new = F(0) if rng.random() < 0.6 else (d.phase[leaf][1] + rng.choice([F(1), F(1, 2), F(1, 4), F(3, 8)])) % 2
            entries.append(tuple(as_entry(leaf, new)))
        expect = restated_b(d, entries)
        assert expect == polynomial_kept(d, entries)
        try:
            zx.apply_step(copy.deepcopy(d), ("pp", tuple(entries)), lambda w: None)
            got = True
        except zx.StepFailure:
            got = False
        assert got == expect, entries
        counts[got] += 1
    assert min(counts) > 50, counts


def test_radian_part_and_settled_points():
    """41, points of detail: d_i as held, e_i from delta (7/4 to 3/4 is delta 1, e 0, terms of one
    spider); the radian part never changes."""
    d = zx.Diagram(0)
    a, b = d.new(), d.new()
    h = d.new()
    leaf = d.new((F(3, 10), F(7, 4)))
    for v in (leaf, a, b):
        d.add_edge(h, v, 1)
    h2 = d.new()
    leaf2 = d.new((F(0), F(1)))
    for v in (leaf2, a, b):
        d.add_edge(h2, v, 1)
    charged = []
    zx.apply_step(d, ("pp", ((leaf, 3, 2), (leaf2, 0, 0))), charged.append)  # delta 1 and 1 on {a, b}: c = 2
    assert charged == [1 + 3 + 3 + 2 + 2] and d.phase[leaf] == (F(3, 10), F(3, 4)) and d.phase[leaf2] == zx.ZERO
    with pytest.raises(zx.StepFailure):  # delta 1 on one gadget: c_{a} = 1
        zx.apply_step(d, ("pp", ((leaf, 7, 2),)), lambda w: None)


# -- the limit on T and hostile steps (40.4, 42) -----------------------------------------------------


def test_pp_terms_closed_form():
    rng = random.Random(42)
    for _ in range(2000):
        sizes = [(rng.randint(0, 60), rng.randint(0, 29)) for _ in range(rng.randint(0, 4))]
        exact = sum(comb(w, s) for w, e in sizes for s in range(1, min(w, e + 1) + 1))
        limit = rng.choice([2**22, exact, exact - 1, 10**30])
        got = zx.pp_terms(sizes, limit)
        if exact <= limit:
            assert got == exact
        else:
            assert limit < got <= exact
    # the spider nest on m wires: 3^m - 2^m - 1 (42)
    for m in range(2, 7):
        sizes = [(bin(mask).count("1"), m - 2) for mask in range(1, 1 << m)]
        assert zx.pp_terms(sizes, 2**22) == 3**m - 2**m - 1


def star(w, k_entries, phase=F(1, 4)):
    """`k_entries` gadgets with leaf phase `phase`, each hub joined to the same w spiders."""
    return nest(w, [(k_entries, w, phase)])


def nest(width, groups):
    """Gadgets on prefixes of `width` common spiders: for each (count, w, phase), `count` gadgets with
    the leaf phase `phase` whose hubs are joined to the first w spiders.  Returns the diagram and the
    leaves."""
    d = zx.Diagram(0)
    common = [d.new() for _ in range(width)]
    leaves = []
    for count, w, phase in groups:
        for _ in range(count):
            h = d.new()
            leaf = d.new((F(0), phase))
            d.add_edge(h, leaf, 1)
            for v in common[:w]:
                d.add_edge(h, v, 1)
            leaves.append(leaf)
    return d, leaves


W_NEAR = 146
PER = W_NEAR + comb(W_NEAR, 2) + comb(W_NEAR, 3)  # the terms of a gadget with delta 1/4 (e = 2) on 146 spiders


def test_t_limit_at_the_boundary():
    """T = 2^22 is allowed and T = 2^22 + 1 is not, with the default limit: 8 gadgets with e = 2 on the
    same 146 spiders, and gadgets with delta 1 (e = 0) on 146 or fewer of them for the rest."""
    rest = 2**22 - 8 * PER
    q, r = divmod(rest, W_NEAR)
    for extra, refused in ((1, True), (0, False)):
        d, leaves = nest(W_NEAR, [(8, W_NEAR, F(1, 4)), (q, W_NEAR, F(1)), (1, r + extra, F(1))])
        entries = tuple((x, 0, 0) for x in leaves)
        degrees = sum(len(d.adj[next(iter(d.adj[x]))]) for x in leaves)
        charged = []
        if refused:
            with pytest.raises(Unsupported) as info:
                zx.apply_step(d, ("pp", entries), charged.append)
            assert info.value.code == "resource_limit" and charged == []
            # raising the limit is an option (42): then the step is charged and decided
            with pytest.raises(zx.StepFailure):
                zx.apply_step(d, ("pp", entries), charged.append, max_terms=2**22 + 1)
            assert charged == [1 + degrees + 2**22 + 1]
        else:
            with pytest.raises(zx.StepFailure):  # c_{v} = 8/4 + q + 1 is odd for the first r spiders
                zx.apply_step(d, ("pp", entries), charged.append)
            assert charged == [1 + degrees + 2**22]
    assert (q + 3) % 2 == 1


def test_near_limit_step_is_accepted():
    """8 gadgets with the phase pi/4 on the same 146 spiders cancel (c_M = 2 (-2)^(|M| - 1)): a step of
    T = 8 * 518771, 0.99 of the limit, is accepted, and the leaves get the phase 0."""
    d, leaves = star(W_NEAR, 8)
    charged = []
    start = time.perf_counter()
    zx.apply_step(d, ("pp", tuple((x, 0, 0) for x in leaves)), charged.append)
    elapsed = time.perf_counter() - start
    assert 8 * PER < 2**22 and charged == [1 + 8 * (W_NEAR + 1) + 8 * PER]
    assert all(d.phase[x] == zx.ZERO for x in leaves)
    assert elapsed < 60


def test_huge_hub_degrees_and_denominators_are_refused_before_allocation():
    """42: a hub with many neighbours and a difference with e = 29 has binomial(w, 30) sets; the step is
    refused on T, computed without forming a set, quickly and without allocating, and nothing is
    charged."""
    for w, phase, k in ((200_000, F(1, 2**29), 29), (100, F(3, 2**29), 29), (5000, F(1, 4), 2)):
        d, leaves = star(w, 1, phase)
        tracemalloc.start()
        start = time.perf_counter()
        charged = []
        with pytest.raises(Unsupported) as info:
            zx.apply_step(d, ("pp", ((leaves[0], 0, 0),)), charged.append)
        elapsed = time.perf_counter() - start
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        assert info.value.code == "resource_limit" and charged == []
        assert elapsed < 0.5 and peak < 2**20, (w, elapsed, peak)
    # many entries, each small, together over the limit: refused as soon as the sum is over
    d, leaves = star(20, 3200)  # T = 20 + 190 + 1140 per entry
    with pytest.raises(Unsupported):
        zx.apply_step(d, ("pp", tuple((x, 0, 0) for x in leaves)), lambda w: None)
    # a delta of 0 has no terms, whatever the degree: charged the degree only
    d, leaves = star(200_000, 1, F(1, 4))
    charged = []
    zx.apply_step(d, ("pp", ((leaves[0], 1, 2),)), charged.append)
    assert charged == [1 + 200_001]
    # a large w with e = 0 is fine below the limit: one set per spider
    d, leaves = star(200_000, 1, F(1))
    with pytest.raises(zx.StepFailure):
        zx.apply_step(d, ("pp", ((leaves[0], 0, 0),)), charged.append)


def test_hostile_certificates():
    """Through the whole checker: a pp step with 200000 entries that name no vertex is refused by (A),
    with nothing charged for it."""
    cert = ccp()
    steps = copy.deepcopy(cert["evidence"]["steps"])
    many = [[v, 0, 0] for v in range(30, 30 + 200_000)]
    steps[PP_STEP] = ["pp", many]
    start = time.perf_counter()
    result = qucert.check(with_steps(cert, steps))
    assert (result.status, result.reason, result.report["work"]) == ("invalid", "rewrite_step", W_BEFORE_PP)
    assert time.perf_counter() - start < 10
    assert Limits().max_zx_pp_terms == 2**22


# -- end to end: the tests' own search (zxpp.py) ------------------------------------------------------

SEARCH = {
    "c3x": (4, [g("x", 3, c=[[0, 1], [1, 1], [2, 1]])]),
    "c3z": (4, [g("z", 3, c=[[0, 1], [1, 1], [2, 1]])]),
    "c3y": (4, [g("y", 3, c=[[0, 1], [1, 1], [2, 1]])]),
    "c4x": (5, [g("x", 4, c=[[0, 1], [1, 1], [2, 1], [3, 1]])]),
    "ccswap": (4, [g("swap", 2, 3, c=[[0, 1], [1, 1]])]),
    "c3x-open": (4, [g("x", 3, c=[[0, 0], [1, 1], [2, 0]])]),
}


@pytest.mark.parametrize("name", sorted(SEARCH))
def test_search_finds_pp_proofs(name):
    n, gates = SEARCH[name]
    a = circ(n, *gates)
    d = diagram_of({"a": a, "b": a})
    steps = prove(d)
    assert d.is_identity()
    pps = [i for i, s in enumerate(steps) if s[0] == "pp"]
    assert pps
    cert = zx13_cert(a, a, steps)
    result = qucert.check(cert)
    assert result.ok, result.message
    assert cert["requires"] == ["zx-pp", "zx-rewrite"]
    i = pps[0]
    entries = steps[i][1]
    # mutants: each must be rejected
    mutants = {}
    m = copy.deepcopy(steps)
    m[i][1][0] = [entries[0][0], 1, 2]  # one leaf keeps pi/4 instead of 0
    mutants["phase"] = (m, "invalid:rewrite_step")
    m = copy.deepcopy(steps)
    del m[i][1][-1]  # one gadget left out
    mutants["fewer"] = (m, "invalid:rewrite_step")
    m = copy.deepcopy(steps)
    m[i][1] = m[i][1][::-1]
    mutants["order"] = (m, "invalid:malformed")
    m = copy.deepcopy(steps)
    del m[i]
    mutants["no-pp"] = (m, "invalid:rewrite_step")
    for label, (s, expect) in mutants.items():
        c = copy.deepcopy(cert)
        c["evidence"]["steps"] = s
        got = status(v13(c))
        if label == "fewer":  # the polynomial of the others may still be kept; then a later step fails
            assert got in ("invalid:rewrite_step", "invalid:not_proven"), (label, got)
        else:
            assert got == expect, (label, got)
    c = copy.deepcopy(cert)
    c["qucert_version"] = "1.2"
    assert status(seal(c)) == "unsupported:feature"
    c["requires"] = ["zx-rewrite"]
    assert status(seal(c)) == "unsupported:rewrite_rule"
    c = copy.deepcopy(cert)
    c["requires"] = ["zx-rewrite"]
    assert status(seal(c)) == "invalid:malformed"
    # a false claim with the same steps: a gate more on b
    b = circ(n, *gates, g("t", 0))
    false = zx13_cert(a, b, steps)
    assert qucert.check(false).status == "invalid"


def test_search_on_false_claims_never_proves():
    """The same search on claims that are false (one gate differs) never reaches the identity diagram,
    and any derivation it leaves is rejected."""
    rng = random.Random(5)
    for _ in range(12):
        name = rng.choice(sorted(SEARCH))
        n, gates = SEARCH[name]
        a = circ(n, *gates)
        b = circ(n, *gates, g(rng.choice(["t", "s", "z", "x"]), rng.randrange(n)))
        d = diagram_of({"a": a, "b": b})
        steps = prove(d)
        assert not d.is_identity()
        assert qucert.check(zx13_cert(a, b, steps)).status == "invalid"
