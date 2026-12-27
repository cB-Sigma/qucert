"""Number encodings (spec section 3), the angle rule (spec section 5) and the
reading of a double as an angle (spec section 16.3).

Everything here is integer / rational arithmetic.  No float is ever created.
"""

from __future__ import annotations

import re
from fractions import Fraction
from math import gcd

from .errors import Invalid, malformed

_BIG = 2**53
_INT_STRING = re.compile(r"-?[1-9][0-9]*")
_HEX16 = re.compile(r"[0-9a-f]{16}")
_HEX64 = re.compile(r"[0-9a-f]{64}")
MAX_INT_STRING = 5000  # section 11

# Section 5: pi truncated to 150 decimals, so PI_LO < pi < PI_HI.
P = int(
    "3141592653589793238462643383279502884197169399375105820974944592307816406286"
    "208998628034825342117067982148086513282306647093844609550582231725359408128"
)
PI_LO = Fraction(P, 10**150)
PI_HI = Fraction(P + 1, 10**150)
_TWO_PI_EXPONENT = 0x401  # biased exponent of the double 401921fb54442d18 (2 pi)


def small_int(value, lo: int, hi: int, what: str) -> int:
    """A 'small integer': a JSON integer (never a string, never a bool) in [lo, hi]."""
    if isinstance(value, bool) or not isinstance(value, int):
        raise malformed(f"{what} must be an integer")
    if not lo <= value <= hi:
        raise malformed(f"{what} out of range")
    return value


def integer(value, what: str) -> int:
    """Section 3 Integer: JSON integer if |v| < 2^53, decimal string otherwise."""
    if isinstance(value, bool):
        raise malformed(f"{what} must be an Integer")
    if isinstance(value, int):
        if abs(value) >= _BIG:
            raise malformed(f"{what}: JSON number out of range")
        return value
    if not isinstance(value, str):
        raise malformed(f"{what} must be an Integer")
    if len(value) > MAX_INT_STRING:
        raise malformed(f"{what}: Integer string longer than {MAX_INT_STRING} characters")
    if not _INT_STRING.fullmatch(value):
        raise malformed(f"{what}: not a decimal Integer string")
    digits = value.lstrip("-")
    result = 0
    for i in range(0, len(digits), 1000):  # chunked: int() refuses very long strings
        chunk = digits[i : i + 1000]
        result = result * 10 ** len(chunk) + int(chunk)
    if result < _BIG:
        raise malformed(f"{what}: Integers below 2^53 must be JSON numbers")
    return -result if value.startswith("-") else result


def rational(value, what: str) -> Fraction:
    """Section 3 Rational: [num, den], den > 0, lowest terms."""
    if not isinstance(value, list) or len(value) != 2:
        raise malformed(f"{what} must be a Rational [num, den]")
    num = integer(value[0], what)
    den = integer(value[1], what)
    if den <= 0 or gcd(abs(num), den) != 1:
        raise malformed(f"{what}: Rational not in lowest terms with den > 0")
    return Fraction(num, den)


def sha256_string(value, what: str) -> str:
    if not isinstance(value, str) or not _HEX64.fullmatch(value):
        raise malformed(f"{what} must be 64 lower-case hex digits")
    return value


def float64(value, what: str) -> tuple[Fraction, int]:
    """Section 3 Float64 -> (exact rational value, biased exponent e)."""
    if not isinstance(value, str) or not _HEX16.fullmatch(value):
        raise malformed(f"{what} must be 16 lower-case hex digits")
    bits = int(value, 16)
    sign = -1 if bits >> 63 else 1
    e = (bits >> 52) & 0x7FF
    frac = bits & (2**52 - 1)
    if e == 2047:
        raise malformed(f"{what}: infinity or NaN")
    if e == 0:
        return Fraction(sign * frac, 2**1074), e
    return sign * (frac + 2**52) * Fraction(2) ** (e - 1075), e


def angle(value, what: str) -> tuple[int, int, tuple[Fraction, int] | None]:
    """Section 4 angle [m, k] or [m, k, f] -> (m, k, float64 or None)."""
    if not isinstance(value, list) or len(value) not in (2, 3):
        raise malformed(f"{what} must be [m, k] or [m, k, f]")
    m = integer(value[0], what)
    if abs(m) >= 2**63:  # "at most 64 bits", read as a signed 64-bit magnitude
        raise malformed(f"{what}: m does not fit 64 bits")
    k = small_int(value[1], 0, 24, f"{what} k")
    if k != 0 and m % 2 == 0:
        raise malformed(f"{what}: not in lowest terms")
    f = float64(value[2], what) if len(value) == 3 else None
    return m, k, f


def _tolerance(e: int, is_gphase: bool) -> Fraction:
    """Section 5, step 3: tol = 8 ulp(|X|) = 8 * 2^(max(e, 1) - 1075); for gphase, 8 ulp(max(|X|, 2 pi))."""
    ulp_exponent = max(e, 1)
    if is_gphase:
        ulp_exponent = max(ulp_exponent, _TWO_PI_EXPONENT)
    return 8 * Fraction(2) ** (ulp_exponent - 1075)


def angle_shift(m: int, k: int, f: tuple[Fraction, int], max_k: int, is_gphase: bool) -> Fraction:
    """Section 5: verify the reading of the double f as pi*m/2^k; return its shift.

    Raises Invalid('angle_rule') when the reading does not satisfy the rule.
    """
    x, e = f
    if k > max_k:  # step 1
        raise Invalid("angle_rule", "k exceeds angle_rule.max_k")
    if x == 0:  # step 2
        if m != 0:
            raise Invalid("angle_rule", "the double 0 read as a non-zero angle")
        return Fraction(0)
    tol = _tolerance(e, is_gphase)  # step 3
    if PI_LO / 2**max_k < 2**20 * tol:
        raise Invalid("angle_rule", "angle too large for the grid")
    grid = Fraction(m, 2**k)
    shift = max(abs(x - PI_LO * grid), abs(x - PI_HI * grid))
    if shift > tol:
        raise Invalid("angle_rule", "the double is not within 8 ulp of pi*m/2^k")
    if m == 0 and not is_gphase:
        raise Invalid("angle_rule", "a non-zero rotation angle read as 0")
    return shift


def encode_integer(v: int):
    """Section 3 Integer as a JSON value: a number below 2^53 in magnitude, else a decimal string."""
    return v if abs(v) < _BIG else str(v)


def read_double(f: str, max_k: int, is_gphase: bool):
    """Section 16.3, 'Reading a double': the JSON angle that the double with bit pattern `f` is read as
    under max_k, or None when the double is outside the format (|X| >= 2^32)."""
    x, e = float64(f, "double")
    if x == 0:  # rule 1, either sign of zero
        return [0, 0, f]
    tol = _tolerance(e, is_gphase)
    if PI_LO / 2**max_k >= 2**20 * tol:  # rule 2
        m, k = (x * 2**max_k / PI_LO + Fraction(1, 2)).__floor__(), max_k
        while k > 0 and m % 2 == 0:
            m, k = m // 2, k - 1
        if m == 0:
            k = 0
        grid = Fraction(m, 2**k)
        shift = max(abs(x - PI_LO * grid), abs(x - PI_HI * grid))
        if shift <= tol and (m != 0 or is_gphase):
            return [encode_integer(m), k, f]
    if abs(x) >= 2**32:  # rule 3
        return None
    return {"rad": [encode_integer(x.numerator), encode_integer(x.denominator)], "f": f}


def approx(q: Fraction, digits: int = 6) -> str:
    """Decimal rendering for reports, without ever printing a huge integer."""
    if q == 0:
        return "0"
    n, den = abs(q.numerator), q.denominator
    e10 = (n.bit_length() - den.bit_length()) * 30103 // 100000
    while True:  # mant = n/den / 10^e10 * 10^(digits-1), rounded to nearest
        scale = digits - 1 - e10
        top, bottom = (n * 10**scale, den) if scale >= 0 else (n, den * 10**-scale)
        mant = (2 * top + bottom) // (2 * bottom)
        if mant >= 10**digits:
            e10 += 1
        elif mant < 10 ** (digits - 1):
            e10 -= 1
        else:
            break
    s = str(mant)
    return f"{'-' if q < 0 else ''}{s[0]}.{s[1:]}e{e10:+d}"
