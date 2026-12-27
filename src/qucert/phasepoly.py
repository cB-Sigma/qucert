"""Evidence `phase-polynomial` (spec section 21): circuits of x, cx, swap and diagonal gates.

Such a circuit maps |x> to e^(i Phi(x)) |A x + b>.  The canonical form is, per wire, an affine function
(mask, bit) of the input bits, and Phi(x) = gamma + sum_p theta_p * (p . x mod 2).  Angles are pairs
(r, d) of rationals standing for r + pi*d (16.3); all arithmetic on them is exact.
"""

from __future__ import annotations

from fractions import Fraction
from heapq import merge
from itertools import combinations, groupby, repeat
from math import comb

from .claims import Context
from .claims11 import EquivalenceClaim
from .errors import Invalid, Unsupported, malformed
from .fixed import trig
from .gates import Circuit, Gate, check_members
from .num import integer

ZERO = (Fraction(0), Fraction(0))
MAX_FUNCTIONS = 6  # 21.1: a product of more than 6 functions is outside the gate set
_ALPHA = {"z": Fraction(1), "s": Fraction(1, 2), "sdg": Fraction(-1, 2), "t": Fraction(1, 4), "tdg": Fraction(-1, 4)}


def _scaled(angle: tuple, factor: Fraction) -> tuple:
    return angle[0] * factor, angle[1] * factor


def _plus(a: tuple, b: tuple) -> tuple:
    return a[0] + b[0], a[1] + b[1]


class Form:
    """The canonical form of 21.1."""

    def __init__(self, circuit: Circuit, ctx: Context):
        n = circuit.num_qubits
        self.masks = [1 << q for q in range(n)]
        self.bits = [0] * n
        self.gamma = ZERO
        self.theta: dict = {}
        self._ctx, self._words = ctx, n // 64 + 1  # L(n) of section 23
        for gate in circuit.gates:
            self._gate(gate)

    def _term(self, beta: tuple, mask: int, bit: int) -> None:
        """21.1, adding beta * F for the affine function F = (mask, bit)."""
        if bit:
            self.gamma = _plus(self.gamma, beta)
            beta = _scaled(beta, Fraction(-1))  # F = 1 - mask.x
        if mask:
            total = _plus(self.theta.get(mask, ZERO), beta)
            if total == ZERO:
                self.theta.pop(mask, None)
            else:
                self.theta[mask] = total

    def _product(self, alpha: tuple, functions: list) -> None:
        """21.1, adding alpha * F_1 ... F_m: over the non-empty subsets S,
        (-1)^(|S|+1) alpha / 2^(m-1) * F_S with F_S the sum mod 2 of the F_i in S."""
        m = len(functions)
        self._ctx.charge(((1 << m) - 1 if m else 1) * self._words)  # terms(c) of section 23
        if m == 0:
            self.gamma = _plus(self.gamma, alpha)
            return
        share = _scaled(alpha, Fraction(1, 1 << (m - 1)))
        minus = _scaled(share, Fraction(-1))
        for subset in range(1, 1 << m):
            mask = bit = 0
            for i, (f_mask, f_bit) in enumerate(functions):
                if (subset >> i) & 1:
                    mask ^= f_mask
                    bit ^= f_bit
            self._term(share if subset.bit_count() & 1 else minus, mask, bit)

    def _gate(self, gate: Gate) -> None:
        name, targets, masks, bits = gate.name, gate.targets, self.masks, self.bits
        controls = [(c, (gate.cval >> c) & 1) for c in range(gate.cmask.bit_length()) if (gate.cmask >> c) & 1]
        outside = Invalid("gate_set", f"gate {name!r} (with {len(controls)} control(s)) is outside section 21.1")
        if name in ("x", "swap"):
            self._ctx.charge(self._words)
            if name == "x" and not controls:
                bits[targets[0]] ^= 1
            elif name == "x" and len(controls) == 1:  # m_t += m_c, b_t += b_c + 1 - v
                (c, value), t = controls[0], targets[0]
                masks[t] ^= masks[c]
                bits[t] ^= bits[c] ^ 1 ^ value
            elif name == "swap" and not controls:
                t0, t1 = targets
                masks[t0], masks[t1] = masks[t1], masks[t0]
                bits[t0], bits[t1] = bits[t1], bits[t0]
            else:
                raise outside
            return
        # L_i: the function of control i, plus 1 for a control value 0.
        L = [(masks[c], bits[c] ^ 1 ^ value) for c, value in controls]
        if name == "gphase":
            products = [(gate.pair(0), L)]
        elif name in _ALPHA or name == "p":
            alpha = (Fraction(0), _ALPHA[name]) if name in _ALPHA else gate.pair(0)
            products = [(alpha, L + [(masks[targets[0]], bits[targets[0]])])]
        elif name in ("rz", "rzz"):  # -th/2 * L_1 ... L_j and th * L_1 ... L_j * B
            B = (masks[targets[0]], bits[targets[0]])
            if name == "rzz":
                B = (B[0] ^ masks[targets[1]], B[1] ^ bits[targets[1]])
            theta = gate.pair(0)
            products = [(_scaled(theta, Fraction(-1, 2)), L), (theta, L + [B])]
        else:
            raise outside
        if max(len(functions) for _, functions in products) > MAX_FUNCTIONS:
            raise outside
        for alpha, functions in products:
            self._product(alpha, functions)


def _monomial_count(residue: list) -> int:
    """Section 23: sum over residue p of sum_{i=1..min(w_p, k_p+1)} binomial(w_p, i)."""
    return sum(comb(len(support), i) for support, k, _ in residue for i in range(1, min(len(support), k + 1) + 1))


def _residue(delta: dict) -> list:
    """21.3, step 2: the p with d_p not an even integer, as (support, k_p, d_p mod 2 = m_p / 2^(k_p))."""
    residue = []
    for mask, (_, d) in delta.items():
        d = d % 2
        if d:
            support = [q for q in range(mask.bit_length()) if (mask >> q) & 1]
            residue.append((support, d.denominator.bit_length() - 1, d))
    return residue


def _stream(support: list, size: int, d: Fraction):
    """The pairs (M, d) for the subsets M of `support` of one size, in lexicographic order.

    A function and not a generator expression inside the comprehension of _equal_phases: there
    the body would look `d` up when the stream is consumed, after the comprehension has moved on,
    and every stream would carry the d of the last residue element.
    """
    return zip(combinations(support, size), repeat(d))


def _equal_phases(delta: dict, residue: list) -> bool:
    """21.3: Phi_b(x) - Phi_a(x) is constant modulo 2 pi."""
    if any(r != 0 for r, _ in delta.values()):  # 1. every r_p is 0
        return False
    # 2. c_M = sum over residue p with M inside supp p and |M| <= k_p + 1 of d_p (-2)^(|M|-1) is an
    # even integer for every non-empty M.  For each size the subsets of every support come in
    # lexicographic order, so a merge brings equal M together without holding them all.
    for size in range(1, max((k + 1 for _, k, _ in residue), default=0) + 1):
        streams = [_stream(support, size, d) for support, k, d in residue if size <= min(len(support), k + 1)]
        for _, group in groupby(merge(*streams, key=lambda item: item[0]), key=lambda item: item[0]):
            c_M = sum(d for _, d in group) * (-2) ** (size - 1)
            if c_M.denominator != 1 or c_M.numerator % 2:
                return False
    return True


def _cos_compare(angle: tuple, bound: Fraction):
    """21.4, COS(r, d) ? bound: the sign of cos(r + pi d) - bound, or None if no precision decides."""
    r, d = angle
    if r == 0 and (2 * d).denominator == 1:
        exact = Fraction((1, 0, -1, 0)[int(2 * d) % 4])
        return (exact > bound) - (exact < bound)
    for p in (64, 128, 256, 384):  # the cosine is irrational: it is never equal to the bound
        C = trig(r, d, p)[0]
        if Fraction(C - 1, 1 << p) > bound:
            return 1
        if Fraction(C + 1, 1 << p) < bound:
            return -1
    return None


def _undecided() -> Unsupported:
    return Unsupported("undecided", "a cosine is within 2^-380 of its bound")


def verify_equivalence(ec: EquivalenceClaim, evidence, ctx: Context, report: dict) -> bool:
    check_members(evidence, "evidence", ("type",), ("witness",))
    n, tau = ec.a.num_qubits, ec.tau
    witness = None
    if "witness" in evidence:
        if ec.is_pass:
            raise malformed("a witness on a pass claim")
        check_members(evidence["witness"], "evidence.witness", ("x", "y"))
        x = integer(evidence["witness"]["x"], "evidence.witness.x")
        y = integer(evidence["witness"]["y"], "evidence.witness.y")
        if not 0 <= x <= y < 1 << n or (x == y) != ec.with_phase:
            raise malformed("evidence.witness: 0 <= x <= y < 2^n, and x = y exactly when the phase counts")
        witness = (x, y)
    words = n // 64 + 1
    ctx.charge(2 * n * words)  # the 2n of section 23
    form_a, form_b = Form(ec.a, ctx), Form(ec.b, ctx)
    linear = form_a.masks == form_b.masks and form_a.bits == form_b.bits  # 21.2
    tau2 = tau * tau
    # Delta_p = theta_p(b) - theta_p(a) and g = gamma_b - gamma_a.
    delta = dict(form_b.theta)
    for mask, angle in form_a.theta.items():
        total = _plus(delta.get(mask, ZERO), _scaled(angle, Fraction(-1)))
        if total == ZERO:
            delta.pop(mask, None)
        else:
            delta[mask] = total
    g = _plus(form_b.gamma, _scaled(form_a.gamma, Fraction(-1)))

    def D(x: int) -> tuple:  # Phi_b(x) - Phi_a(x), exactly
        total = g
        for mask, angle in delta.items():
            if (mask & x).bit_count() & 1:
                total = _plus(total, angle)
        return total

    if ec.is_pass:
        if not linear:
            return False
        if ec.measured:  # 21.4: tau >= 0 and equal linear parts; 21.3 is not applied, no monomials
            return tau >= 0
        # `monomials` of section 23 counts for every pass claim that compares unitaries with equal
        # linear parts (whatever tau and the r_p), and is charged before the pairs are enumerated.
        residue = _residue(delta)
        ctx.charge(_monomial_count(residue) * words)
        if tau < 0:
            return False
        if not _equal_phases(delta, residue):
            return False
        if not ec.with_phase:
            return True
        sign = _cos_compare(g, 1 - tau2 / 2)  # cos(g) >= 1 - tau^2/2
        if sign is None:
            raise _undecided()
        return sign >= 0
    if witness is None:  # tau < 0, or: different linear parts and tau^2 < 2
        return tau < 0 or (not linear and tau2 < 2)
    if not linear:
        return False
    x, y = witness
    if ec.with_phase:  # x = y: cos(D(x)) < 1 - tau^2/2
        sign = _cos_compare(D(x), 1 - tau2 / 2)
    else:  # x < y: tau^2 < 2 and cos(D(y) - D(x)) < 2 (1 - tau^2/2)^2 - 1
        if tau2 >= 2:
            return False
        sign = _cos_compare(_plus(D(y), _scaled(D(x), Fraction(-1))), 2 * (1 - tau2 / 2) ** 2 - 1)
    if sign is None:
        raise _undecided()
    return sign < 0
