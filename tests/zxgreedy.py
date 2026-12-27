"""A small greedy rewriter for the tests: it finds derivations (section 32) for "a, then the inverse of b",
so that the tests can build certificates of their own.  It is a heuristic and fails for many true
claims; a derivation it finds is replayed by qucert from the JSON file like any other."""

from fractions import Fraction

from qucert import zx

HALF = {Fraction(1, 2), Fraction(3, 2)}


def zero_pi(p):
    return p[0] == 0 and p[1] in (0, 1)


def clifford(p):
    return p[0] == 0 and (2 * p[1]).denominator == 1


def interior(d, v):
    return all(w in d.phase for w in d.adj[v])


def is_leaf(d, v):
    return v in d.phase and len(d.adj[v]) == 1 and next(iter(d.adj[v])) in d.phase


def in_gadget(d, v):
    """v is a leaf, or the hub of a leaf."""
    return is_leaf(d, v) or any(is_leaf(d, w) for w in d.adj[v])


def _find(d):
    spiders = sorted(d.phase)
    for v in spiders:
        if d.phase[v] == zx.ZERO and len(d.adj[v]) == 2:
            return [("id", v)]
    for v in spiders:
        if d.phase[v][0] == 0 and d.phase[v][1] in HALF and interior(d, v):
            return [("lc", v)]
    for u in spiders:
        if zero_pi(d.phase[u]) and interior(d, u) and not in_gadget(d, u):
            for v in sorted(d.adj[u]):
                if zero_pi(d.phase[v]) and interior(d, v) and not in_gadget(d, v):
                    return [("pivot", u, v)]
    leaves = [g for g in spiders if is_leaf(d, g)]
    for g in leaves:
        h = next(iter(d.adj[g]))
        if d.phase[h] == zx.PI:
            return [("neg", g)]
    for g in leaves:
        h = next(iter(d.adj[g]))
        if zero_pi(d.phase[g]) and interior(d, h):
            return [("copy", g)]
    by_set = {}
    for g in leaves:
        h = next(iter(d.adj[g]))
        if d.phase[h] == zx.ZERO and interior(d, h) and not is_leaf(d, h):
            key = frozenset(set(d.adj[h]) - {g})
            if key in by_set and by_set[key] != h:
                return [("gf", next(x for x in leaves if next(iter(d.adj[x])) == by_set[key]), g)]
            by_set[key] = h
    # gadgetize a non-Clifford interior spider next to an interior spider with phase 0 or pi
    for u in spiders:
        if not clifford(d.phase[u]) and interior(d, u) and not in_gadget(d, u):
            for v in sorted(d.adj[u]):
                if zero_pi(d.phase[v]) and interior(d, v) and not in_gadget(d, v):
                    return [("unfuse", u, (), 1), ("pivot", u, v)]
    # move a spider with boundary edges inside, then pivot it with an interior neighbour
    for v in spiders:
        if zero_pi(d.phase[v]) and not interior(d, v) and not in_gadget(d, v):
            outside = tuple(sorted(w for w in d.adj[v] if w not in d.phase))
            for u in sorted(d.adj[v]):
                if u in d.phase and zero_pi(d.phase[u]) and interior(d, u) and not in_gadget(d, u):
                    return [("unfuse", v, outside, 0), ("pivot", u, v)]
    return None


def simplify(d, max_steps=400):
    """Rewrite d in place; returns the steps as JSON-ready lists."""
    steps = []
    while len(steps) < max_steps:
        found = _find(d)
        if found is None:
            break
        for step in found:
            zx.apply_step(d, step, lambda work: None)
            steps.append([step[0], *(list(a) if isinstance(a, tuple) else a for a in step[1:])])
    return steps


def diagram_of(cert_circuits, a="a", b="b"):
    """D(C) for the circuits of a certificate, through qucert's parser and translation."""
    from qucert.gates import parse_circuit

    ca = parse_circuit(cert_circuits[a], a, 2**20, True)
    cb = parse_circuit(cert_circuits[b], b, 2**20, True)
    ops = [zx.gate_ops(g) for g in ca.gates]
    for g in reversed(cb.gates):
        ops.extend(zx.inverse_ops(zx.gate_ops(g)))
    return zx.translate(ops, ca.num_qubits, lambda work: None, 2**22)[0]
