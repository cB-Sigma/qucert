"""Evidence `zx-rewrite` (spec part III, sections 29 to 34, and part IV, sections 39 to 42): a
derivation in the ZX calculus.

The checker builds the diagram of "circuit `a`, then the inverse of circuit `b`" itself (section 31),
replays the steps of the certificate one by one, testing each rule's condition before applying its
effect (section 32), and accepts when what is left is `n` bare wires (30.4).  Phases are pairs
(r, d) of rationals standing for r + pi*d (30.2); every test is a test on the pair, so nothing is
approximate.  No factor is computed: the evidence proves equality up to a global phase only.  A file
of minor version 3 or higher has an eighth rule, `pp` (section 40), which gives the leaves of phase
gadgets new phases when the phase polynomial stays the same function of the bits of the spiders; its
condition is decided on integers alone.

A diagram is kept as a dict of neighbour dicts (vertex -> {neighbour: edge type}) and a dict of the
phases of the spiders; a vertex number is a spider exactly when it has a phase.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations

from .claims import Context
from .claims11 import EquivalenceClaim
from .errors import Invalid, Unsupported, malformed
from .gates import Gate, check_members
from .num import small_int

F0, F1 = Fraction(0), Fraction(1)
ZERO = (F0, F0)  # the phase 0
PI = (F0, F1)  # the phase pi
HALF_PI, THREE_HALF_PI = (F0, Fraction(1, 2)), (F0, Fraction(3, 2))
MAX_PHASE_WIRES = 6  # 31.2
VERTEX_BOUND = 2**53  # 33: a vertex number is a small integer below 2^53
MAX_SPIDERS = 2**22  # 34: spiders of a diagram at any time
MAX_EDGES = 2**22  # 34: edges of a diagram
RULES = {  # 33: rule -> the forms of its arguments
    "id": ("v",),
    "lc": ("v",),
    "pivot": ("v", "v"),
    "unfuse": ("v", "list", "bit"),
    "gf": ("v", "v"),
    "neg": ("v",),
    "copy": ("v",),
}
RULES_13 = {**RULES, "pp": ("entries",)}  # 41: the eighth rule, in a file of minor version 3 or higher
PP_MAX_K = 29  # 40.1: 0 <= k <= 29
MAX_PP_TERMS = 2**22  # 42: the terms T of one pp step


# -- 30.2 phases and angle values ----------------------------------------------------------


def phase_of(value: tuple) -> tuple:
    """An angle value (r, d), not reduced, as a phase: (r, d mod 2)."""
    return value[0], value[1] % 2


def phase_add(p: tuple, q: tuple) -> tuple:
    return p[0] + q[0], (p[1] + q[1]) % 2


def phase_neg(p: tuple) -> tuple:
    return -p[0], (-p[1]) % 2


def _scale(value: tuple, factor: Fraction) -> tuple:
    """An angle value times a rational, componentwise and exactly (30.2)."""
    return value[0] * factor, value[1] * factor


def _pi(d) -> tuple:
    return F0, Fraction(d)


# -- 30.1 diagrams -----------------------------------------------------------------------------


class Diagram:
    """A diagram on n wires: vertices 0 .. 2n-1 are the boundary, every other vertex is a Z spider."""

    __slots__ = ("n", "adj", "phase", "next", "edges")

    def __init__(self, n: int):
        self.n = n
        self.adj: dict = {v: {} for v in range(2 * n)}
        self.phase: dict = {}
        self.next = 2 * n
        self.edges = 0  # the number of edges of the diagram (34)

    def new(self, phase: tuple = ZERO) -> int:
        v = self.next
        self.next += 1
        self.adj[v] = {}
        self.phase[v] = phase
        return v

    def add_edge(self, a: int, b: int, kind: int) -> None:
        self.adj[a][b] = kind
        self.adj[b][a] = kind
        self.edges += 1

    def remove_edge(self, a: int, b: int) -> None:
        del self.adj[a][b]
        del self.adj[b][a]
        self.edges -= 1

    def toggle(self, a: int, b: int) -> None:
        """TOGGLE(a, b) for two different spiders."""
        if b in self.adj[a]:
            self.remove_edge(a, b)
        else:
            self.add_edge(a, b, 1)

    def remove(self, v: int) -> None:
        """Remove a spider and all its edges."""
        gone = self.adj.pop(v)
        for w in gone:
            del self.adj[w][v]
        self.edges -= len(gone)
        del self.phase[v]

    def fuse(self, a: int, b: int) -> None:
        """FUSE(a, b) of 32.1: merge spider b into spider a."""
        adj, phase = self.adj, self.phase
        phase[a] = phase_add(phase[a], phase[b])
        if b in adj[a]:
            self.remove_edge(a, b)
            phase[a] = phase_add(phase[a], PI)
        for w, kind in list(adj[b].items()):
            self.remove_edge(b, w)
            if w in phase:
                self.toggle(a, w)
            else:
                self.add_edge(a, w, kind)
        self.remove(b)

    def is_identity(self) -> bool:
        """30.4: no spider, and a plain edge between the input q and the output n + q for every q."""
        n = self.n
        return not self.phase and all(self.adj[q] == {n + q: 0} for q in range(n))


# -- 31 the translation ------------------------------------------------------------------------


def controls_of(gate: Gate) -> list:
    """[(qubit, value), ...] in ascending order of the qubit."""
    out, mask = [], gate.cmask
    while mask:
        low = mask & -mask
        q = low.bit_length() - 1
        out.append((q, (gate.cval >> q) & 1))
        mask ^= low
    return out


def largest_phase_product(name: str, controls: int) -> int:
    """31.3: the number of wires of the largest phase product a gate with that many controls leads to
    (0 when it leads to none)."""
    if controls == 0:
        return 0
    if name == "gphase":
        return controls
    if name in ("swap", "iswap"):
        return controls + 2
    if name == "z" and controls == 1:
        return 0  # CZ
    return controls + 1


_ALPHA = {"z": 1, "s": Fraction(1, 2), "sdg": Fraction(-1, 2), "t": Fraction(1, 4), "tdg": Fraction(-1, 4)}
_PAIRS = {"s": "sdg", "sdg": "s", "t": "tdg", "tdg": "t", "sx": "sxdg", "sxdg": "sx"}


def gate_ops(gate: Gate) -> tuple:
    """A gate of a circuit as (name, targets, controls, angle values)."""
    return gate.name, gate.targets, tuple(controls_of(gate)), tuple(gate.pair(i) for i in range(len(gate.angles)))


def inverse_ops(op: tuple) -> list:
    """20.4: the gates that invert a gate, in order, under the same controls; an angle value (r, d)
    is negated as (-r, -d) (33, point 4)."""
    name, targets, controls, angles = op
    neg = tuple((-r, -d) for r, d in angles)
    if name in ("x", "y", "z", "h", "swap"):
        return [op]
    if name in _PAIRS:
        return [(_PAIRS[name], targets, controls, ())]
    if name == "iswap":
        return [op, ("z", targets[:1], controls, ()), ("z", targets[1:], controls, ())]
    if name == "r":  # r(-t, f)
        return [(name, targets, controls, (neg[0], angles[1]))]
    if name == "u":  # u(-t, -l, -f)
        return [(name, targets, controls, (neg[0], neg[2], neg[1]))]
    return [(name, targets, controls, neg)]  # p, rz, rx, ry, rzz, gphase


class Translation:
    """Section 31: the state (the diagram, end[q], had[q]) and the primitives.  Every primitive is
    charged as section 34 says, before it is carried out; a new vertex is refused when the diagram
    already has the largest number of spiders section 34 allows (the translation removes none, so
    that is the number it has made), and the number of edges is tested after every primitive."""

    def __init__(self, n: int, charge, max_spiders: int = MAX_SPIDERS, max_edges: int = MAX_EDGES):
        self.d = Diagram(n)
        self.end = list(range(n))
        self.had = [0] * n
        self.charge = charge
        self.made = 0
        self.max_spiders = max_spiders
        self.max_edges = max_edges

    def _new(self, phase: tuple = ZERO) -> int:
        self.made += 1
        if self.made > self.max_spiders:
            raise Unsupported("resource_limit", f"the diagram has more than {self.max_spiders} spiders")
        return self.d.new(phase)

    def _size(self) -> None:
        if self.d.edges > self.max_edges:
            raise Unsupported("resource_limit", f"the diagram has more than {self.max_edges} edges")

    def spider(self, q: int) -> int:
        """SPIDER(q)."""
        e, had = self.end[q], self.had[q]
        if had == 0 and e in self.d.phase:
            return e
        v = self._new()
        self.d.add_edge(e, v, had)
        self.end[q] = v
        self.had[q] = 0
        return v

    # primitives
    def H(self, q: int) -> None:
        self.charge(1)
        self.had[q] ^= 1

    def Z(self, alpha: tuple, q: int) -> None:
        self.charge(1)
        v = self.spider(q)
        self.d.phase[v] = phase_add(self.d.phase[v], phase_of(alpha))
        self._size()

    def CZ(self, p: int, q: int) -> None:
        self.charge(1)
        u = self.spider(p)
        v = self.spider(q)
        self.d.toggle(u, v)
        self._size()

    def SWAP(self, p: int, q: int) -> None:
        self.charge(1)
        self.end[p], self.end[q] = self.end[q], self.end[p]
        self.had[p], self.had[q] = self.had[q], self.had[p]

    def GADGET(self, beta: tuple, wires: list) -> None:
        if len(wires) == 1:
            self.Z(beta, wires[0])
            return
        self.charge(len(wires) + 2)
        ws = [self.spider(q) for q in sorted(wires)]
        h = self._new()
        g = self._new(phase_of(beta))
        self.d.add_edge(h, g, 1)
        for w in ws:
            self.d.add_edge(h, w, 1)
        self._size()

    def CX(self, c: int, t: int) -> None:
        self.H(t)
        self.CZ(c, t)
        self.H(t)

    def PHASE(self, alpha: tuple, wires) -> None:
        """31.2, the phase product: e^(i alpha) on the basis states where every wire of Q is 1."""
        Q = sorted(set(wires))
        m = len(Q)
        if m > MAX_PHASE_WIRES:
            raise Invalid("gate_set", f"a phase product of {m} wires (at most {MAX_PHASE_WIRES}, 31.2)")
        plus = _scale(alpha, Fraction(1, 1 << (m - 1)))
        minus = _scale(plus, Fraction(-1))
        for j in range(1, 1 << m):
            T = [Q[i] for i in range(m) if (j >> i) & 1]
            self.GADGET(plus if len(T) & 1 else minus, T)

    # 31.3 gates
    def gate(self, op: tuple) -> None:
        name, targets, controls, angles = op
        zeros = [c for c, value in controls if value == 0]
        for c in zeros:  # step 1: an x on every control with value 0
            self.H(c)
            self.Z(PI, c)
            self.H(c)
        self.row(name, targets, tuple(c for c, _ in controls), angles)
        for c in zeros:  # step 3
            self.H(c)
            self.Z(PI, c)
            self.H(c)

    def row(self, name: str, targets: tuple, K: tuple, angles: tuple) -> None:
        """The row of the table of 31.3 for a gate with the controls K (all of value 1)."""
        t = targets[0] if targets else None
        if name in _ALPHA or name == "p":
            alpha = _pi(_ALPHA[name]) if name in _ALPHA else angles[0]
            if not K:
                self.Z(alpha, t)
            elif name == "z" and len(K) == 1:
                self.CZ(K[0], t)
            else:
                self.PHASE(alpha, K + (t,))
        elif name == "rz":
            theta = angles[0]
            if not K:
                self.Z(theta, t)
            else:
                self.PHASE(theta, K + (t,))
                self.PHASE(_scale(theta, Fraction(-1, 2)), K)
        elif name == "rzz":
            theta, (q0, q1) = angles[0], targets
            if not K:
                self.GADGET(theta, [q0, q1])
            else:
                self.CX(q0, q1)
                self.PHASE(theta, K + (q1,))
                self.CX(q0, q1)
                self.PHASE(_scale(theta, Fraction(-1, 2)), K)
        elif name == "gphase":
            if K:
                self.PHASE(angles[0], K)
        elif name == "h":
            if not K:
                self.H(t)
            else:
                self.row("ry", targets, (), (_pi(Fraction(-1, 4)),))
                self.row("z", targets, K, ())
                self.row("ry", targets, (), (_pi(Fraction(1, 4)),))
        elif name in ("x", "sx", "sxdg"):
            self.H(t)
            self.row({"x": "z", "sx": "s", "sxdg": "sdg"}[name], targets, K, ())
            self.H(t)
        elif name == "rx":
            self.H(t)
            self.row("rz", targets, K, angles)
            self.H(t)
        elif name == "y":
            self.Z(_pi(Fraction(-1, 2)), t)
            self.row("x", targets, K, ())
            self.Z(_pi(Fraction(1, 2)), t)
        elif name == "ry":
            self.Z(_pi(Fraction(-1, 2)), t)
            self.row("rx", targets, K, angles)
            self.Z(_pi(Fraction(1, 2)), t)
        elif name == "r":
            theta, phi = angles
            self.Z(_scale(phi, Fraction(-1)), t)
            self.row("rx", targets, K, (theta,))
            self.Z(phi, t)
        elif name == "u":
            theta, phi, lam = angles
            self.row("p", targets, K, (lam,))
            self.row("ry", targets, K, (theta,))
            self.row("p", targets, K, (phi,))
        elif name == "swap":
            q0, q1 = targets
            if not K:
                self.SWAP(q0, q1)
            else:
                self.CX(q1, q0)
                self.row("x", (q1,), K + (q0,), ())
                self.CX(q1, q0)
        elif name == "iswap":
            q0, q1 = targets
            self.row("swap", targets, K, ())
            self.row("s", (q0,), K, ())
            self.row("s", (q1,), K, ())
            self.row("z", (q1,), tuple(sorted(K + (q0,))), ())
        else:  # the vocabulary of section 4 is closed; parse_circuit admits nothing else
            raise ArithmeticError(f"no translation for gate {name}")

    def finish(self) -> Diagram:
        """Complete the diagram: an edge from end[q] to the output n + q, of type had[q]."""
        d, n = self.d, self.d.n
        for q in range(n):
            d.add_edge(self.end[q], n + q, self.had[q])
        self._size()
        return d


def translate(ops, n: int, charge, max_spiders: int = MAX_SPIDERS, max_edges: int = MAX_EDGES) -> tuple[Diagram, int]:
    """D(C) of section 31 for a list of gates (name, targets, controls, angle values) on n wires.
    Returns the diagram and the number of vertices the translation made."""
    tr = Translation(n, charge, max_spiders, max_edges)
    for op in ops:
        tr.gate(op)
    return tr.finish(), tr.made


# -- 32 the rules ------------------------------------------------------------------------------


class StepFailure(Exception):
    """A step whose condition does not hold (becomes invalid, rewrite_step, with the step's index)."""


def _need(condition: bool, message: str) -> None:
    if not condition:
        raise StepFailure(message)


def _spider(d: Diagram, v: int) -> None:
    _need(v in d.adj, f"{v} is not a vertex of the diagram")
    _need(v in d.phase, f"{v} is a boundary vertex, not a spider")


def _interior(d: Diagram, v: int) -> bool:
    phase = d.phase
    return all(w in phase for w in d.adj[v])


def _hub(d: Diagram, g: int) -> int:
    """The hub of a leaf g (32: a spider of degree 1 whose neighbour is a spider)."""
    _spider(d, g)
    _need(len(d.adj[g]) == 1, f"{g} is not a leaf: its degree is {len(d.adj[g])}")
    (h,) = d.adj[g]
    _need(h in d.phase, f"{g} is not a leaf: its neighbour {h} is a boundary vertex")
    return h


def _zero_or_pi(p: tuple) -> bool:
    return p == ZERO or p == PI


def _joined(adj: dict, X: list, Y) -> int:
    """The number of pairs (x, y), x in X and y in the set Y, that are joined by an edge.  For each x
    the shorter of its neighbours and Y is gone through: at most 2E lookups, and at most |X| |Y|."""
    total = 0
    for x in X:
        nbrs = adj[x]
        if len(nbrs) <= len(Y):
            total += sum(1 for y in nbrs if y in Y)
        else:
            total += sum(1 for y in Y if y in nbrs)
    return total


def _room(d: Diagram, after: int, max_edges: int) -> None:
    """34: a step that would leave the diagram with more than `max_edges` edges is not applied."""
    if after > max_edges:
        raise Unsupported("resource_limit", f"the step would leave the diagram with more than {max_edges} edges")


def apply_step(d: Diagram, step: tuple, charge, max_spiders: int = MAX_SPIDERS, max_edges: int = MAX_EDGES,
               max_terms: int = MAX_PP_TERMS) -> None:
    """Test the condition of one step on `d`, charge its work, test the size of the diagram the step
    would produce (34), apply its effect (32, 33 point 6).  Raises StepFailure if the condition does
    not hold.  Only `lc`, `pivot` and `unfuse` can add to the number of edges, and only `unfuse` to
    the number of spiders; the number of edges after an `lc` or a `pivot` is computed, without changing
    anything, only when it could be above the limit."""
    name, args = step[0], step[1:]
    adj, phase = d.adj, d.phase
    if name == "id":  # 32.1
        (v,) = args
        _spider(d, v)
        _need(phase[v] == ZERO, f"the phase of {v} is not 0")
        _need(len(adj[v]) == 2, f"the degree of {v} is {len(adj[v])}, not 2")
        (a, s), (b, t) = sorted(adj[v].items())
        if a in phase and b in phase:
            charge(1 + len(adj[a]) + len(adj[b]))
            d.remove(v)
            d.fuse(a, b)  # a has the smaller number
        else:
            charge(1)
            d.remove(v)
            d.add_edge(a, b, s ^ t)  # one boundary: s XOR 1 (the spider's edge is Hadamard); two: s XOR t
    elif name == "lc":  # 32.2
        (u,) = args
        _spider(d, u)
        _need(_interior(d, u), f"{u} is not interior")
        pu = phase[u]
        _need(pu == HALF_PI or pu == THREE_HALF_PI, f"the phase of {u} is not pi/2 or 3 pi/2")
        nbrs = sorted(adj[u])
        k = len(nbrs)
        charge(1 + k + k * (k - 1) // 2)
        most = d.edges - k + k * (k - 1) // 2  # E' = E - k + k(k-1)/2 - 2m
        if most > max_edges:
            _room(d, most - _joined(adj, nbrs, set(nbrs)), max_edges)  # every joined pair is met twice
        for i in range(k):
            for j in range(i + 1, k):
                d.toggle(nbrs[i], nbrs[j])
        minus = phase_neg(pu)
        for a in nbrs:
            phase[a] = phase_add(phase[a], minus)
        d.remove(u)
    elif name == "pivot":  # 32.3
        u, v = args
        _spider(d, u)
        _spider(d, v)
        _need(v in adj[u], f"{u} and {v} are not joined by an edge")
        _need(_interior(d, u) and _interior(d, v), f"{u} and {v} are not both interior")
        pu, pv = phase[u], phase[v]
        _need(_zero_or_pi(pu) and _zero_or_pi(pv), f"the phases of {u} and {v} are not both 0 or pi")
        nu, nv = set(adj[u]), set(adj[v])
        A = sorted(nu - nv - {v})
        B = sorted(nv - nu - {u})
        C = sorted(nu & nv)
        pairs = len(A) * len(B) + len(A) * len(C) + len(B) * len(C)
        charge(1 + len(nu) + len(nv) + pairs)
        most = d.edges - len(nu) - len(nv) + 1 + pairs  # E' = E - deg(u) - deg(v) + 1 + pairs - 2m
        if most > max_edges:
            m = _joined(adj, A, set(B)) + _joined(adj, A, set(C)) + _joined(adj, B, set(C))
            _room(d, most - 2 * m, max_edges)
        for X, Y in ((A, B), (A, C), (B, C)):
            for x in X:
                for y in Y:
                    d.toggle(x, y)
        both = phase_add(phase_add(pu, pv), PI)
        for x in A:
            phase[x] = phase_add(phase[x], pv)
        for x in B:
            phase[x] = phase_add(phase[x], pu)
        for x in C:
            phase[x] = phase_add(phase[x], both)
        d.remove(u)
        d.remove(v)
    elif name == "unfuse":  # 32.4
        v, moved, f = args
        _spider(d, v)
        for s in moved:
            _need(s in adj[v], f"{s} is not a neighbour of {v}")
        charge(1 + len(moved))
        if len(phase) + 2 > max_spiders:
            raise Unsupported("resource_limit", f"the step would leave the diagram with more than {max_spiders} "
                                                "spiders")  # fmt: skip
        _room(d, d.edges + 2, max_edges)
        x = d.new(ZERO)
        w = d.new(ZERO)
        if f == 1:
            phase[w] = phase[v]
            phase[v] = ZERO
        for s in moved:
            kind = adj[v][s]
            d.remove_edge(v, s)
            d.add_edge(w, s, kind)
        d.add_edge(v, x, 1)
        d.add_edge(x, w, 1)
    elif name == "gf":  # 32.5
        g1, g2 = args
        h1 = _hub(d, g1)
        h2 = _hub(d, g2)
        _need(g1 != g2, "the two leaves are the same vertex")
        _need(h1 != h2, f"the leaves {g1} and {g2} have the same hub")
        _need(_interior(d, h1) and _interior(d, h2), f"the hubs {h1} and {h2} are not both interior")
        _need(phase[h1] == ZERO and phase[h2] == ZERO, f"the phases of the hubs {h1} and {h2} are not both 0")
        _need(set(adj[h1]) - {g1} == set(adj[h2]) - {g2}, f"the hubs {h1} and {h2} have different neighbours")
        charge(1 + len(adj[h1]) + len(adj[h2]))
        phase[g1] = phase_add(phase[g1], phase[g2])
        d.remove(g2)
        d.remove(h2)
    elif name == "neg":  # 32.6
        (g,) = args
        h = _hub(d, g)
        _need(phase[h] == PI, f"the phase of the hub {h} is not pi")
        charge(1)
        phase[h] = ZERO
        phase[g] = phase_neg(phase[g])
    elif name == "copy":  # 32.7
        (g,) = args
        h = _hub(d, g)
        _need(_zero_or_pi(phase[g]), f"the phase of the leaf {g} is not 0 or pi")
        _need(_interior(d, h), f"the hub {h} is not interior")
        charge(1 + len(adj[h]))
        pg = phase[g]
        for w in adj[h]:
            if w != g:
                phase[w] = phase_add(phase[w], pg)
        d.remove(g)
        d.remove(h)
    elif name == "pp":  # 40
        _pp(d, args[0], charge, max_terms)
    else:  # parse_steps admits only the rules of RULES (RULES_13)
        raise ArithmeticError(f"no rule {name}")


# -- 40 the rule pp ----------------------------------------------------------------------------


def _pp_gadgets(d: Diagram, entries: tuple) -> list:
    """Condition (A) of 40.2.  Returns the hubs, in the order of the entries.  The test takes time
    proportional to the number of entries plus the degrees of their hubs: the leaves and hubs first,
    then one pass over the neighbours of every hub (interior, and joined to no other hub)."""
    adj, phase = d.adj, d.phase
    hubs = []
    for g, _, _ in entries:
        h = _hub(d, g)
        _need(phase[h] == ZERO, f"the phase of the hub {h} of {g} is not 0")
        hubs.append(h)
    seen = set()
    for (g, _, _), h in zip(entries, hubs):
        _need(h not in seen, f"two entries name leaves of the hub {h}")
        seen.add(h)
    for (g, _, _), h in zip(entries, hubs):
        for w in adj[h]:
            if w not in phase:
                raise StepFailure(f"the hub {h} of {g} is not interior: {w} is a boundary vertex")
            if w in seen:
                raise StepFailure(f"the hubs {h} and {w} of two entries are joined by an edge")
    return hubs


def _exponent(delta: Fraction) -> int:
    """e of 40.2: delta = a / 2^e in lowest terms, a odd.  Every d of a phase is dyadic (30.2)."""
    den = delta.denominator
    if den & (den - 1):
        raise ArithmeticError("a phase that is not dyadic")
    return den.bit_length() - 1


def pp_terms(sizes, limit: int) -> int:
    """T of 40.4 from the pairs (w_i, e_i) of the entries with delta_i != 0, in closed form with exact
    binomials and without forming a set: sum_i sum_{s = 1 .. min(w_i, e_i + 1)} binomial(w_i, s).  The
    sum stops as soon as it exceeds `limit` (it then returns that partial sum, which is above it): at
    most 30 multiplications and divisions per entry."""
    total = 0
    for w, e in sizes:
        binom = 1
        for s in range(1, min(w, e + 1) + 1):
            binom = binom * (w - s + 1) // s  # binomial(w, s), exactly
            total += binom
            if total > limit:
                return total
    return total


def _pp(d: Diagram, entries: tuple, charge, max_terms: int) -> None:
    """A step ["pp", entries] in the order of 40.4: (A); the differences, e_i and T, and the limit on T;
    the work; (B); the effect."""
    adj, phase = d.adj, d.phase
    # 1. Condition (A).
    hubs = _pp_gadgets(d, entries)
    # 2. delta_i, e_i and T, before any set is formed.
    active = []  # (entry index, delta, e, w)
    for i, (g, m, k) in enumerate(entries):
        delta = (phase[g][1] - Fraction(m, 1 << k)) % 2
        if delta:
            w = len(adj[hubs[i]]) - 1
            active.append((i, delta, _exponent(delta), w))
    T = pp_terms(((w, e) for _, _, e, w in active), max_terms)
    if T > max_terms:
        raise Unsupported("resource_limit", f"the step has more than {max_terms} terms (40.4)")
    # 3. The work, on the diagram before the step.
    charge(1 + sum(len(adj[h]) for h in hubs) + T)
    # 4. Condition (B).
    if active:
        _pp_polynomial(d, entries, hubs, active)
    # 5. The effect: the radian part stays, the part in pi is the new one.
    for g, m, k in entries:
        phase[g] = (phase[g][0], Fraction(m, 1 << k))


def _pp_polynomial(d: Diagram, entries: tuple, hubs: list, active: list) -> None:
    """Condition (B) of 40.2: every c_M is an even integer.

    With E the largest e_i, every term delta_i (-2)^(|M| - 1) is an integer multiple of 2^-E, and all
    terms of one c_M have the same sign, so c_M is an even integer exactly when the sum of the
    integers a_i 2^(E - e_i) 2^(|M| - 1) over its terms is divisible by 2^(E + 1).  The sets are taken
    by their smallest spider: for each spider v, the sets whose smallest element is v are formed from
    the entries whose P_i contains v, tested, and dropped, so at most the sums of one spider's sets are
    held at a time.  Exactly the T pairs (entry, set) of 40.4 are formed."""
    adj = d.adj
    E = max(e for _, _, e, _ in active)
    modulus = 1 << (E + 1)
    by_spider: dict = {}  # spider v -> [(the spiders of P_i after v, size bound, scaled a_i)]
    for i, delta, e, w in active:
        if w == 0:
            continue
        g, h = entries[i][0], hubs[i]
        P = sorted(v for v in adj[h] if v != g)
        top = min(w, e + 1)  # the largest |M| formed for this entry
        scaled = delta.numerator << (E - e)
        for p, v in enumerate(P):
            rest = P[p + 1 :] if top > 1 else ()  # a slice only when sets of two or more are formed
            by_spider.setdefault(v, []).append((rest, top, scaled))
    for v in sorted(by_spider):
        sums: dict = {}
        for rest, top, scaled in by_spider.pop(v):
            sums[()] = sums.get((), 0) + scaled
            for size in range(1, min(top - 1, len(rest)) + 1):
                term = scaled << size
                for others in combinations(rest, size):
                    sums[others] = sums.get(others, 0) + term
        for others, total in sums.items():
            if total % modulus:
                c = Fraction(total, 1 << E)
                raise StepFailure(f"the coefficient c_M of the set M = {[v, *others]} is {c}, not an even integer")


# -- 33 the evidence ---------------------------------------------------------------------------


def _vertex(value, what: str) -> int:
    return small_int(value, 0, VERTEX_BOUND - 1, what)


def _entries(value, what: str) -> tuple:
    """40.1 and 41: the argument of a pp step, a list of entries [g, m, k] in strictly ascending order
    of g, each new phase pi m / 2^k in lowest terms and below 2 pi."""
    if not isinstance(value, list):
        raise malformed(f"{what}: the argument must be a list of entries [g, m, k]")
    entries = []
    for j, entry in enumerate(value):
        where = f"{what} entry {j}"
        if not isinstance(entry, list) or len(entry) != 3:
            raise malformed(f"{where} must be a list of three integers [g, m, k]")
        g = _vertex(entry[0], f"{where} g")
        k = small_int(entry[2], 0, PP_MAX_K, f"{where} k")
        m = small_int(entry[1], 0, (2 << k) - 1, f"{where} m")
        if k > 0 and m % 2 == 0:
            raise malformed(f"{where}: the phase pi * {m} / 2^{k} is not in lowest terms")
        entries.append((g, m, k))
    if any(x[0] >= y[0] for x, y in zip(entries, entries[1:])):
        raise malformed(f"{what}: the entries must be in strictly ascending order of the leaf")
    return tuple(entries)


def parse_steps(raw, max_steps: int, rules: dict = RULES) -> list:
    """33, point 2: the form of the derivation, decided for all steps before any is applied.  Each
    condition of the list is decided for every step before the next condition is looked at.  `rules` is
    RULES for a file of minor version 2 and RULES_13 for minor version 3 or higher (41)."""
    if not isinstance(raw, list):
        raise malformed("evidence.steps must be a list")
    if len(raw) > max_steps:
        raise Unsupported("resource_limit", f"more than {max_steps} steps")
    for i, step in enumerate(raw):
        if not isinstance(step, list) or not step or not isinstance(step[0], str):
            raise malformed(f"evidence.steps[{i}] must be a non-empty list whose first element is a string")
    for i, step in enumerate(raw):
        if step[0] not in rules:
            raise Unsupported("rewrite_rule", f"evidence.steps[{i}]: unknown rule {step[0][:40]!r}")
    steps = []
    for i, step in enumerate(raw):
        what = f"evidence.steps[{i}] ({step[0]})"
        forms = rules[step[0]]
        if len(step) != 1 + len(forms):
            raise malformed(f"{what} takes {len(forms)} argument(s)")
        args = []
        for form, value in zip(forms, step[1:]):
            if form == "v":
                args.append(_vertex(value, f"{what} vertex"))
            elif form == "bit":
                args.append(small_int(value, 0, 1, f"{what} f"))
            elif form == "entries":
                args.append(_entries(value, what))
            else:
                if not isinstance(value, list):
                    raise malformed(f"{what}: the second argument must be a list of vertex numbers")
                vertices = [_vertex(s, f"{what} list entry") for s in value]
                if any(x >= y for x, y in zip(vertices, vertices[1:])):
                    raise malformed(f"{what}: the list must be strictly ascending")
                args.append(tuple(vertices))
        steps.append((step[0], *args))
    return steps


def check_evidence_members(evidence) -> None:
    """33: `steps` and `type`; another member is unsupported (unknown_member)."""
    check_members(evidence, "evidence", ("type",), ("steps",))


def verify_equivalence(ec: EquivalenceClaim, evidence, ctx: Context, report: dict, v13: bool = False) -> bool:
    """Section 33, points 1 to 7 (the members of `evidence` are already checked); with `v13` (a file of
    minor version 3 or higher) with the changes of section 41: the rule `pp`."""
    # 1. The claim.
    if not ec.is_pass or ec.measured or ec.with_phase:
        raise malformed("zx-rewrite proves only an equivalence pass, compare 'unitary', up to a global phase")
    # 2. The form of the derivation.
    if "steps" not in evidence:
        raise malformed("evidence: missing member 'steps'")
    steps = parse_steps(evidence["steps"], ctx.limits.max_zx_steps, RULES_13 if v13 else RULES)
    report["steps"] = len(steps)
    # 3. The tolerance.
    if ec.tau < 0:
        return False
    # 4. The circuit: a, then the inverse of b.  The gate set (31.3) is decided for the whole list
    # before the translation starts.
    a, b, n = ec.a, ec.b, ec.a.num_qubits
    ops = [gate_ops(gate) for gate in a.gates]
    for gate in reversed(b.gates):
        ops.extend(inverse_ops(gate_ops(gate)))
    for name, _, controls, _ in ops:
        if largest_phase_product(name, len(controls)) > MAX_PHASE_WIRES:
            raise Invalid("gate_set", f"gate {name!r} with {len(controls)} control(s) needs a phase product "
                                      f"of more than {MAX_PHASE_WIRES} wires (31.3)")  # fmt: skip
    # 5. The diagram (34: W = 2n + the work of the translation + the work of the steps).
    ctx.charge(2 * n)
    max_spiders, max_edges = ctx.limits.max_zx_spiders, ctx.limits.max_zx_edges
    diagram, made = translate(ops, n, ctx.charge, max_spiders, max_edges)
    report["translation_vertices"] = made
    # 6. The replay.
    for i, step in enumerate(steps):
        try:
            apply_step(diagram, step, ctx.charge, max_spiders, max_edges, ctx.limits.max_zx_pp_terms)
        except StepFailure as failure:
            report["failed_step"] = i
            raise Invalid("rewrite_step", f"step {i} {list(step)!r}: {failure}") from None
        except Unsupported:
            report["failed_step"] = i
            raise
    # 7. The end.
    report["final_spiders"] = len(diagram.phase)
    return diagram.is_identity()
