"""Test oracles for evidence zx-rewrite, in pure Python with floating-point complex numbers (tests only;
nothing here is used by qucert, and nothing of qucert is used here but the diagram's data):

- `evaluate`: the map [D] of a diagram, from the sum of section 30.3, by variable elimination;
- `unitary`: the matrix of a gate list, from the table and the control rule of section 4.
"""

import cmath
import math
from fractions import Fraction

SQ = 1 / math.sqrt(2)


def angle(phase) -> float:
    r, d = phase
    return float(r) + math.pi * float(d)


# -- 30.3 ------------------------------------------------------------------------------------------


def _product_sum(factors, var):
    """Multiply the factors and sum out `var` (None: sum out nothing).  A factor is (scope, table): the
    table is a list of 2^len(scope) numbers, bit i of the index being the bit of scope[i]."""
    scope = sorted({v for s, _ in factors for v in s} - ({var} if var is not None else set()))
    pos = {v: i for i, v in enumerate(scope)}
    out = []
    for idx in range(1 << len(scope)):
        total = 0
        for xb in ((0, 1) if var is not None else (None,)):
            prod = 1
            for s, table in factors:
                j = 0
                for i, v in enumerate(s):
                    bit = xb if v == var else (idx >> pos[v]) & 1
                    j |= bit << i
                prod *= table[j]
                if prod == 0:
                    break
            total += prod
        out.append(total)
    return tuple(scope), out


def evaluate(n, adj, phase):
    """[D](y, x) of section 30.3 as a list of rows (row y, column x), for a diagram given by its
    neighbour dicts (vertex -> {neighbour: 0 plain / 1 Hadamard}) and the phases of its spiders."""
    factors = []
    for v, p in phase.items():
        factors.append(((v,), [1, cmath.exp(1j * angle(p))]))
    seen = set()
    for u, nbrs in adj.items():
        for v, kind in nbrs.items():
            if (v, u) in seen:
                continue
            seen.add((u, v))
            a, b = sorted((u, v))
            factors.append(((a, b), [SQ, SQ, SQ, -SQ] if kind else [1, 0, 0, 1]))
    remaining = set(phase)
    while remaining:
        # eliminate the spider whose factors span the fewest other variables
        best = min(remaining, key=lambda v: (len({w for s, _ in factors if v in s for w in s}), v))
        touching = [f for f in factors if best in f[0]]
        factors = [f for f in factors if best not in f[0]]
        if touching:
            factors.append(_product_sum(touching, best))
        else:  # cannot happen: every spider has its phase factor
            raise AssertionError
        remaining.discard(best)
    boundary = list(range(2 * n))
    factors.append((tuple(boundary), [1] * (1 << (2 * n))))
    scope, table = _product_sum(factors, None)
    assert list(scope) == boundary
    # bit q of the index: input q (x_q) for q < n, output q - n (y_q) for q >= n
    size = 1 << n
    return [[table[x | (y << n)] for x in range(size)] for y in range(size)]


def ratio(A, B, tol=1e-7):
    """The c with A = c B, or None if there is none.  Relative to the largest entries of A and B (a
    factor can be a large power of 1/sqrt(2)); 0j when both are zero."""
    flat_a = [v for row in A for v in row]
    flat_b = [v for row in B for v in row]
    big_a = max(abs(v) for v in flat_a)
    big_b = max(abs(v) for v in flat_b)
    if big_b == 0 or big_a == 0:
        return 0j if big_a == big_b else None
    k = max(range(len(flat_b)), key=lambda i: abs(flat_b[i]))
    c = flat_a[k] / flat_b[k]
    if all(abs(a - c * b) <= tol * big_a for a, b in zip(flat_a, flat_b)):
        return c
    return None


# -- section 4 -------------------------------------------------------------------------------------


def angle_value(a) -> float:
    """An angle of a gate: [m, k] or [m, k, f] is pi m / 2^k, {"rad": [num, den]} is num / den."""
    if isinstance(a, dict):
        num, den = a["rad"]
        return float(Fraction(int(num), int(den)))
    return math.pi * int(a[0]) / 2 ** a[1]


def matrix(name, angles):
    i, e = 1j, cmath.exp
    th = angles[0] if angles else 0.0
    c, s = math.cos(th / 2), math.sin(th / 2)
    if name == "x":
        return [[0, 1], [1, 0]]
    if name == "y":
        return [[0, -i], [i, 0]]
    if name == "z":
        return [[1, 0], [0, -1]]
    if name == "h":
        return [[SQ, SQ], [SQ, -SQ]]
    if name in ("s", "sdg", "t", "tdg"):
        return [[1, 0], [0, {"s": i, "sdg": -i, "t": e(i * math.pi / 4), "tdg": e(-i * math.pi / 4)}[name]]]
    if name == "sx":
        return [[(1 + i) / 2, (1 - i) / 2], [(1 - i) / 2, (1 + i) / 2]]
    if name == "sxdg":
        return [[(1 - i) / 2, (1 + i) / 2], [(1 + i) / 2, (1 - i) / 2]]
    if name == "swap":
        return [[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]]
    if name == "iswap":
        return [[1, 0, 0, 0], [0, 0, i, 0], [0, i, 0, 0], [0, 0, 0, 1]]
    if name == "p":
        return [[1, 0], [0, e(i * th)]]
    if name == "gphase":
        return [[e(i * th)]]
    if name == "rz":
        return [[e(-i * th / 2), 0], [0, e(i * th / 2)]]
    if name == "rx":
        return [[c, -i * s], [-i * s, c]]
    if name == "ry":
        return [[c, -s], [s, c]]
    if name == "rzz":
        m, p = e(-i * th / 2), e(i * th / 2)
        return [[m, 0, 0, 0], [0, p, 0, 0], [0, 0, p, 0], [0, 0, 0, m]]
    if name == "r":
        phi = angles[1]
        return [[c, -i * e(-i * phi) * s], [-i * e(i * phi) * s, c]]
    if name == "u":
        phi, lam = angles[1], angles[2]
        return [[c, -e(i * lam) * s], [e(i * phi) * s, e(i * (phi + lam)) * c]]
    raise KeyError(name)


def gate_unitary(gate: dict, n: int):
    """The 2^n x 2^n matrix of one gate of a gate list (section 4 conventions and controls)."""
    M = matrix(gate["g"], [angle_value(a) for a in gate.get("a", [])])
    targets, controls = gate["q"], gate.get("c", [])
    size = 1 << n
    U = [[0j] * size for _ in range(size)]
    for x in range(size):
        if any(((x >> q) & 1) != v for q, v in controls):
            U[x][x] = 1
            continue
        col = sum(((x >> q) & 1) << j for j, q in enumerate(targets))
        base = x
        for q in targets:
            base &= ~(1 << q)
        for row in range(len(M)):
            y = base | sum(((row >> j) & 1) << q for j, q in enumerate(targets))
            U[y][x] += M[row][col]
    return U


def matmul(A, B):
    size = len(A)
    cols = list(zip(*B))
    return [[sum(a * b for a, b in zip(A[r], cols[c])) for c in range(size)] for r in range(size)]


def unitary(n: int, gates: list):
    size = 1 << n
    U = [[1 if r == c else 0 for c in range(size)] for r in range(size)]
    for gate in gates:
        U = matmul(gate_unitary(gate, n), U)
    return U


def dagger(A):
    return [[v.conjugate() if isinstance(v, complex) else v for v in col] for col in zip(*A)]
