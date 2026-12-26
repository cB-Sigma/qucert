"""Exact arithmetic in Q(zeta_N), N a power of two >= 8 (spec sections 6 and 7).

With d = N/2, zeta^d = -1 and 1, zeta, ..., zeta^(d-1) is a Q-basis.  A *vector*
is a list of d Python ints: the coefficients c_j of sum c_j zeta^j.  `Cyc` adds
a positive integer denominator.  Equality is equality of integer vectors; the
only analytic step is `Cyc.sign`, which uses certified cosine enclosures.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from math import isqrt, lcm

from .errors import Unsupported

SIGN_START_BITS = 128
SIGN_MAX_BITS = 2**17  # section 7 / 11: precision cap, then 'unsupported'


# -- vectors ---------------------------------------------------------------


def vadd(a: list, b: list) -> list:
    return [x + y for x, y in zip(a, b)]


def vmono(a: list, j: int, c: int = 1) -> list:
    """a * c * zeta^j for any integer j (negacyclic shift: zeta^d = -1)."""
    d = len(a)
    j %= 2 * d
    if j >= d:
        j -= d
        c = -c
    if j == 0:
        return [c * x for x in a]
    return [-c * x for x in a[d - j :]] + [c * x for x in a[: d - j]]


def vconj(a: list) -> list:
    """Complex conjugate: conj(zeta^j) = -zeta^(d-j) for 0 < j < d."""
    d = len(a)
    return [a[0]] + [-a[d - j] for j in range(1, d)]


def vmul(a: list, b: list) -> list:
    """Polynomial product modulo zeta^d + 1."""
    d = len(a)
    out = [0] * d
    b_terms = [(j, y) for j, y in enumerate(b) if y]
    for i, x in enumerate(a):
        if x:
            for j, y in b_terms:
                k = i + j
                if k < d:
                    out[k] += x * y
                else:
                    out[k - d] -= x * y
    return out


def vnorm2(a: list) -> list:
    """|a|^2 = a * conj(a), a real element."""
    return vmul(a, vconj(a))


# -- certified cosines (section 7, reference method) -------------------------


@lru_cache(maxsize=2)
def _cos_table(d: int, p: int) -> tuple[list, list]:
    """Integers lo[j] <= 2^p cos(pi j / d) <= hi[j] for j = 0 .. d/2.

    Bisection from cos 0 = 1 and cos(pi/2) = 0 with
    cos((a+b)/2) = (cos a + cos b) / (2 cos((b-a)/2)); the half-width cosines
    come from cos(x/2) = sqrt((1 + cos x)/2).  Every step is rounded outwards.
    All values are in [0, 1], so all quantities below are non-negative.
    """
    one = 1 << p
    half = d // 2
    lo = [0] * (half + 1)
    hi = [0] * (half + 1)
    lo[0] = hi[0] = one  # cos 0; lo[half] = hi[half] = 0 is cos(pi/2)
    h_lo = h_hi = 0  # encloses cos(pi * step / d): cos(pi/2) for step = d/2
    step = half
    while step > 1:
        # Now enclose cos(pi * step / (2 d)) by the half-angle formula.
        h_lo = isqrt((one + h_lo) * one // 2)
        h_hi = min(one, isqrt(((one + h_hi) * one + 1) // 2) + 1)
        s = step // 2
        for j in range(s, half, step):
            num_lo = (lo[j - s] + lo[j + s]) * one
            num_hi = (hi[j - s] + hi[j + s]) * one
            lo[j] = num_lo // (2 * h_hi)
            hi[j] = min(one, -(-num_hi // (2 * h_lo)))
        step = s
    return lo, hi


# -- elements with a denominator ---------------------------------------------


class Cyc:
    """An element of Q(zeta_N): (sum_j c[j] zeta^j) / den, den > 0."""

    __slots__ = ("c", "den")

    def __init__(self, c: list, den: int = 1):
        if den <= 0:
            raise ArithmeticError("non-positive denominator")
        self.c = c
        self.den = den

    @staticmethod
    def const(d: int, value) -> "Cyc":
        q = Fraction(value)
        return Cyc([q.numerator] + [0] * (d - 1), q.denominator)

    def _coerce(self, other) -> "Cyc":
        return other if isinstance(other, Cyc) else Cyc.const(len(self.c), other)

    def __add__(self, other) -> "Cyc":
        other = self._coerce(other)
        den = lcm(self.den, other.den)
        fa, fb = den // self.den, den // other.den
        return Cyc([fa * x + fb * y for x, y in zip(self.c, other.c)], den)

    __radd__ = __add__

    def __neg__(self) -> "Cyc":
        return Cyc([-x for x in self.c], self.den)

    def __sub__(self, other) -> "Cyc":
        return self + (-self._coerce(other))

    def __rsub__(self, other) -> "Cyc":
        return self._coerce(other) + (-self)

    def __mul__(self, other) -> "Cyc":
        other = self._coerce(other)
        return Cyc(vmul(self.c, other.c), self.den * other.den)

    __rmul__ = __mul__

    def conj(self) -> "Cyc":
        return Cyc(vconj(self.c), self.den)

    def is_zero(self) -> bool:
        return not any(self.c)

    def __eq__(self, other) -> bool:
        return (self - other).is_zero()

    __hash__ = None

    def is_real(self) -> bool:
        """Section 6: real iff c_j = -c_(d-j) for 0 < j < d."""
        c, d = self.c, len(self.c)
        return all(c[j] == -c[d - j] for j in range(1, d))

    def sign(self) -> int:
        """Exact sign (-1, 0, 1) of a real element (section 7).

        The value is (c_0 + sum_{0<j<d} c_j cos(2 pi j / N)) / den.  Realness
        pairs j with d-j, so it equals c_0 + 2 sum_{0<j<d/2} c_j cos(pi j / d).
        If some c_j (j > 0) is non-zero the value is non-zero, and interval
        arithmetic at growing precision finds its sign.
        """
        c, d = self.c, len(self.c)
        if not self.is_real():
            raise ArithmeticError("sign of a non-real element")
        terms = [(j, 2 * c[j]) for j in range(1, d // 2) if c[j]]
        if not terms:
            return (c[0] > 0) - (c[0] < 0)
        p = SIGN_START_BITS
        while p <= SIGN_MAX_BITS:
            lo, hi = _cos_table(d, p)
            low = high = c[0] << p
            for j, x in terms:
                if x > 0:
                    low += x * lo[j]
                    high += x * hi[j]
                else:
                    low += x * hi[j]
                    high += x * lo[j]
            if low > 0:
                return 1
            if high < 0:
                return -1
            p *= 2
        raise Unsupported("resource_limit", "sign not decided within the precision cap")


# -- sparse elements (gate entries, encoded ring elements) --------------------
# A sparse element is a dict {j: c_j} with 0 <= j < d and c_j != 0.


def zeta(power: int, n_order: int, coeff: int = 1) -> dict:
    """coeff * zeta_N^power as a sparse element."""
    d = n_order // 2
    power %= n_order
    if power >= d:
        return {power - d: -coeff}
    return {power: coeff}


def sp_add(*items: dict) -> dict:
    out: dict = {}
    for item in items:
        for j, c in item.items():
            out[j] = out.get(j, 0) + c
    return {j: c for j, c in out.items() if c}


def sp_mul(a: dict, b: dict, n_order: int) -> dict:
    return sp_add(*(zeta(i + j, n_order, x * y) for i, x in a.items() for j, y in b.items()))


def sp_neg(a: dict) -> dict:
    return {j: -c for j, c in a.items()}


def sp_dense(a: dict, d: int) -> list:
    out = [0] * d
    for j, c in a.items():
        out[j] = c
    return out
