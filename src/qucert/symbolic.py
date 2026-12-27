"""Evidence `symbolic` (spec section 19): an equivalence proven as an identity in the angles.

Half of every angle in radians is an integer combination of symbols (19.1).  The unitaries are then
Laurent polynomials in z_j = e^(i phi_j) of bounded degree (19.2), and an identity between them holds
for all values once it holds on a grid of roots of unity, where it is decided exactly (19.3).
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import lcm, prod

from .claims import Context
from .claims11 import EquivalenceClaim
from .errors import Invalid, Unsupported, malformed
from .gates import HALF, VOCABULARY, Circuit, Gate, check_members, simulate
from .num import rational, small_int
from .ring import vmul

MAX_COEFFICIENT = 2**20


def _span(gate: Gate, i: int, c: int) -> tuple[int, int]:
    """19.2: the interval [lo, hi] of exponents of z_j for coefficient c of phi_j in angle i of a gate."""
    if gate.name == "r" and i == 1:  # the phi of r
        return -2 * abs(c), 2 * abs(c)
    if VOCABULARY[gate.name][1][i] == HALF:
        return -abs(c), abs(c)
    return min(0, 2 * c), max(0, 2 * c)  # full


def _at(circuit: Circuit, coefficients: list, point: tuple, grids: list) -> Circuit:
    """19.3: the circuit with every angle {"rad": r} replaced by pi * sum_j 4 c_j t_j / N_j."""
    gates, rows = [], iter(coefficients)
    for gate in circuit.gates:
        if gate.rads:
            angles = list(gate.angles)
            for i, r in enumerate(gate.rads):
                if r is not None:
                    value = sum(Fraction(4 * c * t, N) for c, t, N in zip(next(rows), point, grids))
                    angles[i] = (value.numerator, value.denominator.bit_length() - 1)
            gate = Gate(gate.name, gate.targets, gate.cmask, gate.cval, tuple(angles), gate.floats)
        gates.append(gate)
    return Circuit(circuit.num_qubits, tuple(gates), circuit.sha256, None)


def verify_equivalence(ec: EquivalenceClaim, evidence, ctx: Context, report: dict) -> bool:
    check_members(evidence, "evidence", ("type", "symbols", "coefficients"))
    if not ec.is_pass:
        raise malformed("symbolic evidence proves a pass only")
    a, b, n, limits = ec.a, ec.b, ec.a.num_qubits, ctx.limits
    symbols = evidence["symbols"]
    if not isinstance(symbols, list) or not symbols:
        raise malformed("evidence.symbols must be a non-empty list")
    if len(symbols) > limits.max_symbols:
        raise Unsupported("resource_limit", "too many symbols")
    values = [rational(w, "evidence.symbols entry") for w in symbols]
    s = len(values)
    # The angles in radians: those of a in gate order (within a gate, in the order of `a`), then b's.
    rads = [(side, gate, i) for side, circuit in enumerate((a, b)) for gate in circuit.gates
            for i, r in enumerate(gate.rads) if r is not None]  # fmt: skip
    rows = evidence["coefficients"]
    if not isinstance(rows, list) or len(rows) != len(rads):
        raise malformed("evidence.coefficients must have one list per angle in radians")
    for row in rows:
        if not isinstance(row, list) or len(row) != s:
            raise malformed("evidence.coefficients: every list has one coefficient per symbol")
        for c in row:
            small_int(c, -MAX_COEFFICIENT, MAX_COEFFICIENT, "evidence.coefficients entry")

    # 19.1: r = 2 (c_1 w_1 + ... + c_s w_s), over the common denominator of the symbols.
    common = lcm(*(w.denominator for w in values))
    scaled = [w.numerator * (common // w.denominator) for w in values]
    for (_, gate, i), row in zip(rads, rows):
        r = gate.rads[i]
        if r.numerator * common != 2 * sum(c * w for c, w in zip(row, scaled)) * r.denominator:
            raise Invalid("symbol_relation", "an angle is not twice the stated combination of the symbols")

    # 19.2: exponent intervals per symbol and circuit; K_j grid points, N_j the power of two >= K_j.
    spans = [[[0, 0] for _ in range(s)] for _ in range(2)]
    for (side, gate, i), row in zip(rads, rows):
        for j, c in enumerate(row):
            lo, hi = _span(gate, i, c)
            spans[side][j][0] += lo
            spans[side][j][1] += hi
    counts = []
    for (lo_a, hi_a), (lo_b, hi_b) in zip(*spans):
        if ec.with_phase and not ec.measured:
            counts.append(max(hi_a, hi_b) - min(lo_a, lo_b) + 1)
        else:
            counts.append((hi_a - lo_a) + (hi_b - lo_b) + 1)
    grids = [1 << (K - 1).bit_length() for K in counts]
    points = prod(counts)
    N = max(ctx.N, *grids)  # N*
    d = N // 2
    report.update(grid_points=points, grid_ring_order=N)
    # Section 23: n <= 7, at most 4096 grid points, 4^n d <= 2^22 and 4^n d^2 <= 2^26 with d = N*/2.
    if (n > limits.max_symbolic_qubits or points > limits.max_grid_points
            or (d << 2 * n) > limits.max_coefficients or (d * d << 2 * n) > limits.max_ring_work):  # fmt: skip
        raise Unsupported("resource_limit", "symbolic evidence exceeds the limits")
    if ec.tau < 0:
        return False

    size, unit = 1 << n, [1] + [0] * (d - 1)
    in_a = sum(1 for side, _, _ in rads if side == 0)
    rows_a, rows_b = rows[:in_a], rows[in_a:]

    def column(circuit: Circuit, x: int) -> tuple[int, list]:
        """One exact simulation at ring order N*, charged S*(c) = (g + 1) 2^n (N*/2) 4 (section 23)."""
        ctx.charge((len(circuit.gates) + 1) * (d << n) * 4)
        return simulate(circuit, N, {x: unit})

    def proportional(pivot, e_a, u, e_b, v) -> bool:
        """v 2^-e_b * pivot_a == pivot_b * u 2^-e_a, for amplitudes u of U_a and v of U_b (None is zero).
        The pivot is a non-zero entry of U_a with the entry of U_b at the same place."""
        (p_ea, p_a), (p_eb, p_b) = pivot
        if v is None or u is None or p_b is None:
            return (v is None) and (u is None or p_b is None)
        left, right = vmul(v, p_a), vmul(p_b, u)  # exponents e_b + p_ea and p_eb + e_a
        shift = (e_b + p_ea) - (p_eb + e_a)
        if shift >= 0:
            return left == [c << shift for c in right]
        return [c << -shift for c in left] == right

    for point in product(*(range(K) for K in counts)):
        at_a, at_b = _at(a, rows_a, point, grids), _at(b, rows_b, point, grids)
        pivots: dict = {}  # row y (measured) or 0 (unitary) -> the pivot entries
        for x in range(size):
            e_a, col_a = column(at_a, x)
            e_b, col_b = column(at_b, x)
            if ec.with_phase and not ec.measured:  # U_b = U_a: equal canonical states
                if e_a != e_b or col_a != col_b:
                    return False
                continue
            for y in range(size):
                key = y if ec.measured else 0
                if key not in pivots:
                    if col_a[y] is None:  # before the pivot U_a is zero there, so U_b must be too
                        if col_b[y] is not None:
                            return False
                        continue
                    pivots[key] = ((e_a, col_a[y]), (e_b, col_b[y]))
                if not proportional(pivots[key], e_a, col_a[y], e_b, col_b[y]):
                    return False
    return True
