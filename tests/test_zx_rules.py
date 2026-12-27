"""Section 32: every rule, on random small diagrams, evaluated as tensors (section 30.3, by the test's own
evaluator in zxeval.py) before and after the step: [D] = c [D'] with the factor c that the specification
states.  The conditions are restated here independently, and for every candidate step qucert must
accept it exactly when the restated condition holds.  The work of each step is checked against
section 32, and properties (G1) to (G3) after it."""

import cmath
import copy
import math
import random
from fractions import Fraction

import pytest

from qucert import zx
from zxeval import evaluate, ratio

F = Fraction
PHASES = [(F(0), F(d, 4)) for d in range(8)] + [(F(3, 8), F(0)), (F(-5, 16), F(1, 2)), (F(1, 4), F(1)), (F(7, 32), F(3, 2))]


def phase_value(p) -> float:
    return float(p[0]) + math.pi * float(p[1])


def random_phase(rng, clifford_bias=0.6):
    if rng.random() < clifford_bias:
        return (F(0), F(rng.choice([0, 1, 1, 2, 2, 3, 0, 0]), 2))
    return rng.choice(PHASES)


def random_diagram(rng, n=None, spiders=None) -> zx.Diagram:
    """A diagram that satisfies (G1) to (G3): spiders with random Hadamard edges between them,
    phase gadgets on random sets of spiders, and every boundary vertex with exactly one edge."""
    n = rng.choice([0, 1, 1, 2, 2]) if n is None else n
    count = rng.randint(1, 5) if spiders is None else spiders
    d = zx.Diagram(n)
    vs = [d.new(random_phase(rng)) for _ in range(count)]
    density = rng.choice([0.2, 0.4, 0.6])
    for i in range(count):
        for j in range(i + 1, count):
            if rng.random() < density:
                d.add_edge(vs[i], vs[j], 1)
    gadget_sets, hubs = [], []
    for _ in range(rng.choice([0, 0, 1, 2, 3])):  # phase gadgets, some on the same set as another
        h = d.new(rng.choice([zx.ZERO, zx.ZERO, zx.PI, random_phase(rng)]))
        g = d.new(random_phase(rng, 0.4))
        d.add_edge(h, g, 1)
        if gadget_sets and rng.random() < 0.4:
            targets = rng.choice(gadget_sets)
        else:
            targets = rng.sample(vs, rng.randint(0, min(3, count)))
        gadget_sets.append(targets)
        for v in targets:
            d.add_edge(h, v, 1)
        hubs.append(h)
    boundary = list(range(2 * n))
    rng.shuffle(boundary)
    while boundary:
        b = boundary.pop()
        if boundary and rng.random() < 0.1:
            d.add_edge(b, boundary.pop(), rng.randint(0, 1))
        else:
            d.add_edge(b, rng.choice(vs + hubs if rng.random() < 0.3 else vs), rng.randint(0, 1))
    return d


def check_graph_like(d: zx.Diagram) -> None:
    """(G1) by construction of the dict; (G2) and (G3); the neighbour dicts are symmetric."""
    for v, nbrs in d.adj.items():
        for w, kind in nbrs.items():
            assert d.adj[w][v] == kind and w != v
            if v in d.phase and w in d.phase:
                assert kind == 1
    for b in range(2 * d.n):
        assert len(d.adj[b]) == 1
    assert set(d.phase) == {v for v in d.adj if v >= 2 * d.n}


# -- the conditions and factors restated from section 32 -----------------------------------------


def spider(d, v):
    return v in d.phase


def N(d, v):
    return set(d.adj[v])


def interior(d, v):
    return spider(d, v) and all(spider(d, w) for w in d.adj[v])


def leaf(d, g):
    return spider(d, g) and len(d.adj[g]) == 1 and spider(d, next(iter(d.adj[g])))


def hub(d, g):
    return next(iter(d.adj[g]))


def is_(p, *values):
    return p[0] == 0 and p[1] in [F(v) for v in values]


def expectation(d, step):
    """(condition holds, factor c, work) from the text of section 32, on the diagram before the step."""
    name, args = step[0], step[1:]
    s2 = math.sqrt(2)
    if name == "id":
        (v,) = args
        if not (spider(d, v) and d.phase[v] == zx.ZERO and len(d.adj[v]) == 2):
            return False, None, None
        a, b = sorted(d.adj[v])
        if spider(d, a) and spider(d, b):
            p = len((N(d, a) & N(d, b)) - {v})
            e = 1 if b in d.adj[a] else 0
            return True, 2 ** (-p - e / 2), 1 + len(d.adj[a]) + len(d.adj[b])
        return True, 1, 1
    if name == "lc":
        (u,) = args
        if not (spider(d, u) and interior(d, u) and is_(d.phase[u], F(1, 2), F(3, 2))):
            return False, None, None
        k = len(d.adj[u])
        nb = sorted(d.adj[u])
        m = sum(1 for i in range(k) for j in range(i + 1, k) if nb[j] in d.adj[nb[i]])
        e = 1 if d.phase[u][1] == F(1, 2) else -1
        return True, cmath.exp(1j * e * math.pi / 4) * 2 ** ((k - 1) * (k - 2) / 4 - m), 1 + k + k * (k - 1) // 2
    if name == "pivot":
        u, v = args
        if not (spider(d, u) and spider(d, v) and v in d.adj[u] and interior(d, u) and interior(d, v)
                and is_(d.phase[u], 0, 1) and is_(d.phase[v], 0, 1)):  # fmt: skip
            return False, None, None
        A, B, C = N(d, u) - N(d, v) - {v}, N(d, v) - N(d, u) - {u}, N(d, u) & N(d, v)
        pairs = [(x, y) for X, Y in ((A, B), (A, C), (B, C)) for x in X for y in Y]
        m = sum(1 for x, y in pairs if y in d.adj[x])
        z = -1 if d.phase[u] == zx.PI and d.phase[v] == zx.PI else 1
        a, b, c = len(A), len(B), len(C)
        work = 1 + len(d.adj[u]) + len(d.adj[v]) + a * b + a * c + b * c
        return True, z * s2 ** (a * b + a * c + b * c - a - b - 2 * c + 1 - 2 * m), work
    if name == "unfuse":
        v, moved, f = args
        if not (spider(d, v) and all(s in d.adj[v] for s in moved)):
            return False, None, None
        return True, 1, 1 + len(moved)
    if name == "gf":
        g1, g2 = args
        if not (leaf(d, g1) and leaf(d, g2) and g1 != g2):
            return False, None, None
        h1, h2 = hub(d, g1), hub(d, g2)
        if not (h1 != h2 and interior(d, h1) and interior(d, h2) and d.phase[h1] == zx.ZERO
                and d.phase[h2] == zx.ZERO and N(d, h1) - {g1} == N(d, h2) - {g2}):  # fmt: skip
            return False, None, None
        k = len(d.adj[h1]) - 1
        return True, s2 ** (1 - k), 1 + len(d.adj[h1]) + len(d.adj[h2])
    if name == "neg":
        (g,) = args
        if not (leaf(d, g) and d.phase[hub(d, g)] == zx.PI):
            return False, None, None
        return True, cmath.exp(1j * phase_value(d.phase[g])), 1
    if name == "copy":
        (g,) = args
        if not (leaf(d, g) and is_(d.phase[g], 0, 1) and interior(d, hub(d, g))):
            return False, None, None
        h = hub(d, g)
        k = len(d.adj[h]) - 1
        a = 1 if d.phase[g] == zx.PI else 0
        return True, s2 ** (1 - k) * cmath.exp(1j * a * phase_value(d.phase[h])), 1 + len(d.adj[h])
    raise KeyError(name)


def candidates(d, rng):
    """Steps of every rule on the vertices of d, most of them violating some condition."""
    vertices = sorted(d.adj) + [d.next, d.next + 5]
    for v in vertices:
        for name in ("id", "lc", "neg", "copy"):
            yield (name, v)
    for u in vertices:
        for v in vertices:
            yield ("pivot", u, v)
            yield ("gf", u, v)
    for v in vertices:
        nbrs = sorted(d.adj.get(v, ()))
        for _ in range(3):
            moved = sorted(rng.sample(nbrs, rng.randint(0, len(nbrs)))) if nbrs else []
            if rng.random() < 0.15:
                moved = sorted(set(moved) | {rng.choice(vertices)})
            yield ("unfuse", v, tuple(moved), rng.randint(0, 1))


def run_one(d, step):
    """Apply a step with qucert; returns (applied, diagram after, work charged)."""
    after = copy.deepcopy(d)
    charged = []
    try:
        zx.apply_step(after, step, charged.append)
    except zx.StepFailure:
        assert not charged  # nothing is charged for a step whose condition fails
        return False, None, None
    assert len(charged) == 1
    return True, after, charged[0]


SEEDS = range(60)


@pytest.mark.parametrize("seed", SEEDS)
def test_rules_on_random_diagrams(seed):
    rng = random.Random(seed)
    applied = {}
    for _ in range(4):
        d = random_diagram(rng)
        check_graph_like(d)
        before = evaluate(d.n, d.adj, d.phase)
        nonzero = any(abs(v) > 1e-9 for row in before for v in row)  # a random diagram may be 0
        for step in candidates(d, rng):
            holds, factor, work = expectation(d, step)
            ok, after, charged = run_one(d, step)
            assert ok == holds, (step, ok, holds)
            if not ok:
                continue
            applied[step[0]] = applied.get(step[0], 0) + 1
            assert charged == work, step
            check_graph_like(after)
            if not nonzero:
                continue
            c = ratio(before, evaluate(after.n, after.adj, after.phase))
            assert c is not None and abs(c - factor) < 1e-7 * max(1, abs(factor)), (step, c, factor)
            assert abs(c) > 1e-9  # never zero (32.8)
    assert applied  # every seed applies something


def test_every_rule_is_exercised():
    """Over the seeds above every rule is applied many times, each in many shapes."""
    rng = random.Random(1234)
    counts = {}
    for _ in range(300):
        d = random_diagram(rng)
        for step in candidates(d, rng):
            if expectation(d, step)[0]:
                counts[step[0]] = counts.get(step[0], 0) + 1
    assert set(counts) == set(zx.RULES) and min(counts.values()) >= 20, counts


def test_degenerate_instances():
    """32.8: lc on a spider without neighbours, pivot on two spiders alone, gf and copy on gadgets whose
    hub has no other neighbour, the two-leaf pair that is its own pair of gadgets; and the factors."""
    cases = []
    d = zx.Diagram(0)
    d.new((F(0), F(1, 2)))
    cases.append((d, ("lc", 0)))
    for p in (zx.ZERO, zx.PI):
        for q in (zx.ZERO, zx.PI):
            d = zx.Diagram(0)
            u, v = d.new(p), d.new(q)
            d.add_edge(u, v, 1)
            cases.append((d, ("pivot", u, v)))
    d = zx.Diagram(0)
    h1, g1, h2, g2 = d.new(), d.new((F(1, 3), F(0))), d.new(), d.new((F(0), F(1, 4)))
    d.add_edge(h1, g1, 1)
    d.add_edge(h2, g2, 1)
    cases.append((d, ("gf", g1, g2)))
    d = zx.Diagram(0)
    g, h = d.new(zx.PI), d.new((F(0), F(3, 4)))
    d.add_edge(g, h, 1)
    cases.append((d, ("copy", g)))
    d = zx.Diagram(0)  # two leaves that are each other's hub, both of phase 0
    a, b = d.new(), d.new()
    d.add_edge(a, b, 1)
    cases.append((d, ("gf", a, b)))
    cases.append((copy.deepcopy(d), ("copy", a)))
    for d, step in cases:
        holds, factor, work = expectation(d, step)
        ok, after, charged = run_one(d, step)
        assert holds and ok and charged == work, step
        c = ratio(evaluate(d.n, d.adj, d.phase), evaluate(after.n, after.adj, after.phase))
        assert c is not None and abs(c - factor) < 1e-9 and abs(c) > 0.5, (step, c, factor)


def test_an_isolated_pi_spider_is_never_removed():
    """32.8: a spider without neighbours and with phase pi has the value 0; no rule's condition holds
    for it, so a diagram that has one can never become the identity diagram."""
    rng = random.Random(7)
    for _ in range(30):
        d = random_diagram(rng, n=1, spiders=2)
        z = d.new(zx.PI)
        for step in candidates(d, rng):
            if z in step[1:] or (step[0] == "unfuse" and z in step[2]):
                assert not run_one(d, step)[0] or step[0] == "unfuse", step
        assert abs(sum(abs(v) for row in evaluate(d.n, d.adj, d.phase) for v in row)) < 1e-9


def test_exact_phase_tests():
    """30.2: the tests are on the pair; (0.25, 7/4) is not 0, pi, pi/2 or 3 pi/2, and d is reduced
    modulo 2 after every operation while r is never reduced."""
    assert zx.phase_add((F(0), F(3, 2)), (F(0), F(1, 2))) == zx.ZERO
    assert zx.phase_add((F(1, 4), F(7, 4)), (F(-1, 4), F(1, 4))) == zx.ZERO
    assert zx.phase_neg((F(1, 3), F(0))) == (F(-1, 3), F(0))
    assert zx.phase_neg((F(0), F(1, 2))) == (F(0), F(3, 2))
    assert zx.phase_of((F(0), F(-1, 2))) == (F(0), F(3, 2)) and zx.phase_of((F(0), F(4))) == zx.ZERO
    d = zx.Diagram(0)
    for p in ((F(1, 4), F(7, 4)), (F(1, 1000), F(0)), (F(0), F(1, 4))):
        v = d.new(p)
        w = d.new(zx.ZERO)
        d.add_edge(v, w, 1)
        for step in (("lc", v), ("copy", v), ("id", v), ("pivot", v, w), ("neg", w)):
            assert not run_one(d, step)[0], (p, step)


# -- 34: the size of the diagram a step would leave ------------------------------------------------


def count_edges(d) -> int:
    return sum(len(nbrs) for nbrs in d.adj.values()) // 2


@pytest.mark.parametrize("seed", range(30))
def test_size_of_the_diagram_after_a_step(seed):
    """The number of edges qucert keeps is the number the diagram has; a step that adds edges is refused
    exactly when the diagram after it would have more than the limit, and `unfuse` when it would have more
    spiders; a refused step has been charged and has changed nothing."""
    rng = random.Random(3400 + seed)
    refused = 0
    for _ in range(6):
        d = random_diagram(rng)
        d.edges = count_edges(d)  # (the generator adds edges through add_edge: already equal)
        for step in candidates(d, rng):
            applied, after, work = run_one(d, step)
            if not applied:
                continue
            assert after.edges == count_edges(after), step
            grows = after.edges > d.edges
            # (a diagram is within the limit before a step; so the smallest limit to try is its own size)
            for limit, fits in ((max(after.edges, d.edges), True), (max(after.edges - 1, d.edges), not grows)):
                trial, charged = copy.deepcopy(d), []
                try:
                    zx.apply_step(trial, step, charged.append, max_edges=limit)
                    assert fits, (step, limit)
                    assert trial.adj == after.adj and trial.phase == after.phase
                except zx.Unsupported as stop:
                    assert not fits and stop.code == "resource_limit", (step, limit)
                    assert trial.adj == d.adj and trial.phase == d.phase and trial.next == d.next
                    assert charged == [work]  # 34: the work is charged before the size is tested
                    refused += 1
            if step[0] == "unfuse":
                trial = copy.deepcopy(d)
                zx.apply_step(trial, step, lambda w: None, max_spiders=len(d.phase) + 2)
                assert len(trial.phase) == len(d.phase) + 2
                trial = copy.deepcopy(d)
                with pytest.raises(zx.Unsupported):
                    zx.apply_step(trial, step, lambda w: None, max_spiders=len(d.phase) + 1)
                assert trial.adj == d.adj and trial.phase == d.phase and trial.next == d.next
            else:
                assert len(after.phase) <= len(d.phase)  # only `unfuse` makes vertices
    assert refused > 0
