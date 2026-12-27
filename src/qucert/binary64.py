"""IEEE 754 binary64 arithmetic, emulated with integers and rationals (spec section 22.2).

The specification evaluates the parameter expressions of a source text in binary64 with
round-to-nearest-even.  That is done here without a float: a double is (negative, magnitude) with the
magnitude an exact Fraction, every operation is computed exactly and then rounded by `_round`.  The
result is the same bit pattern on every platform, and the sign of zero is kept (the bit pattern of an
angle is part of the gate list).
"""

from __future__ import annotations

from fractions import Fraction

_MIN_NORMAL_EXP = -1022
_OVERFLOW = Fraction(2) ** 1024


class NotFinite(ArithmeticError):
    """A division by zero or a result that is not finite (outside the profile, 22.2)."""


def _floor_log2(q: Fraction) -> int:
    e = q.numerator.bit_length() - q.denominator.bit_length()
    return e if Fraction(2) ** e <= q else e - 1


def _round(negative: bool, magnitude: Fraction) -> tuple[bool, Fraction]:
    """Round an exact non-negative magnitude to the nearest double, ties to even."""
    if magnitude == 0:
        return negative, magnitude
    quantum = Fraction(2) ** (max(_floor_log2(magnitude), _MIN_NORMAL_EXP) - 52)  # the spacing of doubles there
    scaled = magnitude / quantum
    n = scaled.__floor__()
    rest = scaled - n
    if rest > Fraction(1, 2) or (rest == Fraction(1, 2) and n % 2):
        n += 1
    result = n * quantum
    if result >= _OVERFLOW:
        raise NotFinite("overflow")
    return negative, result


def from_decimal(digits: str, fraction: str, exponent: int) -> tuple[bool, Fraction]:
    """The double nearest to digits.fraction * 10^exponent (correctly rounded, as strtod)."""
    mantissa = int(digits + fraction or "0")  # a number token has at most 64 characters (22.1)
    if mantissa == 0:
        return False, Fraction(0)
    exponent -= len(fraction)
    # 10^400 > 2^1024 and the mantissa is below 10^len: decide the far cases without the power of ten.
    if exponent > 400:
        raise NotFinite("overflow")
    if exponent < -400 - len(digits) - len(fraction):
        return False, Fraction(0)  # below 10^-400 < 2^-1075: rounds to zero
    return _round(False, mantissa * Fraction(10) ** exponent)


def from_bits(pattern: int) -> tuple[bool, Fraction]:
    e, f = (pattern >> 52) & 0x7FF, pattern & (2**52 - 1)
    return bool(pattern >> 63), (f + 2**52) * Fraction(2) ** (e - 1075) if e else Fraction(f, 2**1074)


def to_hex(value: tuple[bool, Fraction]) -> str:
    """The bit pattern as 16 lower-case hex digits (section 3, Float64)."""
    negative, magnitude = value
    e = f = 0
    if magnitude:
        log2 = _floor_log2(magnitude)
        if log2 >= _MIN_NORMAL_EXP:
            e = log2 + 1023
            f = int(magnitude / Fraction(2) ** (log2 - 52)) - 2**52
        else:
            f = int(magnitude * 2**1074)
    return f"{(int(negative) << 63) | (e << 52) | f:016x}"


PI = from_bits(0x400921FB54442D18)  # 22.2: `pi`


def neg(a):
    return not a[0], a[1]


def add(a, b):
    exact = (-a[1] if a[0] else a[1]) + (-b[1] if b[0] else b[1])
    if exact == 0:  # IEEE 754: x + (-x) is +0 in round-to-nearest; (-0) + (-0) is -0
        return a[0] and b[0] and a[1] == 0, Fraction(0)
    return _round(exact < 0, abs(exact))


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    return _round(a[0] != b[0], a[1] * b[1])


def div(a, b):
    if b[1] == 0:
        raise NotFinite("division by zero")
    return _round(a[0] != b[0], a[1] / b[1])
