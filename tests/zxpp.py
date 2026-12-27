"""Test oracles and a small search for the rule `pp` (spec section 40), written from the text and
sharing nothing with qucert but the diagram's data:

- `condition_a`: condition (A) of 40.2, restated;
- `polynomial_kept`: whether the phase polynomial of the named gadgets is the same function of the
  bits of their spiders modulo 2 pi before and after the step, by brute force over every assignment
  (the meaning of the rule, not its criterion (B));
- `terms`: T of 40.4 by enumerating the sets;
- `prove`: the greedy rewriter of zxgreedy.py, and where it stops, a pp step that sets the phases of a
  group of gadgets (and of unfused spider phases) to 0 when that keeps the polynomial.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb

from qucert import zx
from zxgreedy import simplify


def leaf_hub(d, g):
    """The hub of g if g is a leaf (a spider of degree 1 whose neighbour is a spider), else None."""
    if g not in d.phase or len(d.adj[g]) != 1:
        return None
    (h,) = d.adj[g]
    return h if h in d.phase else None


def condition_a(d, entries) -> bool:
    hubs = []
    for g, _, _ in entries:
        h = leaf_hub(d, g)
        if h is None or d.phase[h] != zx.ZERO or not all(w in d.phase for w in d.adj[h]):
            return False
        hubs.append(h)
    if len(set(hubs)) != len(hubs):
        return False
    return not any(hubs[j] in d.adj[hubs[i]] for i in range(len(hubs)) for j in range(len(hubs)) if i != j)


def gadget_sets(d, entries):
    """[(P_i, d_i, d'_i)] for entries that satisfy (A)."""
    out = []
    for g, m, k in entries:
        (h,) = d.adj[g]
        out.append((frozenset(d.adj[h]) - {g}, d.phase[g][1], Fraction(m, 2**k)))
    return out


def polynomial_kept(d, entries) -> bool:
    """sum_i (d_i - d'_i) * parity_i(s) is an even integer for every assignment s of bits to the spiders."""
    sets = gadget_sets(d, entries)
    spiders = sorted(set().union(*[P for P, _, _ in sets])) if sets else []
    for bits in product((0, 1), repeat=len(spiders)):
        s = dict(zip(spiders, bits))
        F = sum(((old - new) * (sum(s[v] for v in P) % 2) for P, old, new in sets), Fraction(0))
        if F.denominator != 1 or F.numerator % 2:
            return False
    return True


def terms(d, entries) -> int:
    """T of 40.4 by enumeration: the pairs (entry, set M inside P_i, 1 <= |M| <= e_i + 1), delta_i != 0."""
    total = 0
    for P, old, new in gadget_sets(d, entries):
        delta = (old - new) % 2
        if delta:
            e = delta.denominator.bit_length() - 1
            total += sum(1 for s in range(1, e + 2) for _ in combinations(sorted(P), s))
    return total


def terms_closed(d, entries) -> int:
    total = 0
    for P, old, new in gadget_sets(d, entries):
        delta = (old - new) % 2
        if delta:
            e = delta.denominator.bit_length() - 1
            total += sum(comb(len(P), s) for s in range(1, min(len(P), e + 1) + 1))
    return total


def as_entry(g, phase_d):
    """[g, m, k] for the part phase_d (0 <= d < 2) of a new phase, in lowest terms."""
    k = phase_d.denominator.bit_length() - 1
    return [g, phase_d.numerator, k]


def _admissible_group(d):
    """Leaves that (A) admits together, greedily: hub of phase 0, interior, not joined to another chosen
    hub, and not itself a leaf of another chosen hub; only leaves with a phase that is not 0."""
    chosen, hubs = [], set()
    for g in sorted(d.phase):
        h = leaf_hub(d, g)
        if h is None or d.phase[g][1] == 0 or d.phase[h] != zx.ZERO or not all(w in d.phase for w in d.adj[h]):
            continue
        if h in hubs or any(w in hubs for w in d.adj[h]) or g in hubs:
            continue
        chosen.append(g)
        hubs.add(h)
    return chosen, hubs


def pp_round(d, apply):
    """One round: unfuse the non-Clifford phases of spiders outside gadgets, then try to set the phases
    of all admissible leaves to 0 (in the part in pi) with one pp step.  Returns the steps, or None."""
    steps = []
    for v in sorted(d.phase):
        p = d.phase[v]
        if p[1] == 0 or (2 * p[1]).denominator == 1 or leaf_hub(d, v) is not None:
            continue
        if any(leaf_hub(d, w) == v for w in d.adj[v]):
            continue  # v is a hub
        steps.append(("unfuse", v, (), 1))
        apply(steps[-1])
    chosen, _ = _admissible_group(d)
    entries = [(g, 0, 0) for g in chosen]
    if not entries or not condition_a(d, entries) or not polynomial_kept(d, entries):
        return steps or None, False
    steps.append(("pp", tuple(entries)))
    apply(steps[-1])
    return steps, True


def prove(d, rounds=8):
    """Rewrite d in place with the seven rules and pp; the steps as JSON-ready lists."""
    out = []

    def apply(step):
        zx.apply_step(d, step, lambda work: None)
        out.append(to_json(step))

    out.extend(simplify(d))
    for _ in range(rounds):
        if d.is_identity():
            break
        _, applied = pp_round(d, apply)
        out.extend(simplify(d))
        if not applied:
            break
    return out


def to_json(step):
    if step[0] == "pp":
        return ["pp", [list(e) for e in step[1]]]
    return [step[0], *(list(a) if isinstance(a, tuple) else a for a in step[1:])]
