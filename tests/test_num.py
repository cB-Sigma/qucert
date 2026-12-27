"""Number encodings and the angle rule (sections 3 and 5)."""

import math
import random
import struct
from fractions import Fraction

import pytest

from qucert import num
from qucert.errors import Invalid

from helpers import f64


def machin_pi(digits: int) -> int:
    """floor(pi * 10^digits) by Machin's formula, in integers."""
    scale = 10 ** (digits + 10)

    def arctan_inv(x):
        total, term, n, sign = 0, scale // x, 1, 1
        while term:
            total += sign * (term // n)
            term //= x * x
            n += 2
            sign = -sign
        return total

    return 4 * (4 * arctan_inv(5) - arctan_inv(239)) // 10**10


def test_pi_constant():
    assert len(str(num.P)) == 151
    assert num.P == machin_pi(150)
    assert num.PI_LO < num.PI_HI and float(num.PI_LO) == math.pi


@pytest.mark.parametrize("value,expected", [
    (0, 0), (-5, -5), (2**53 - 1, 2**53 - 1), (str(2**53), 2**53), (str(-(2**53)), -(2**53)),
])  # fmt: skip
def test_integer_accepts(value, expected):
    assert num.integer(value, "v") == expected


def test_integer_longest_string():
    assert num.integer("9" * 5000, "v") == 10**5000 - 1
    assert num.integer("-1" + "0" * 4998, "v") == -(10**4998)
    with pytest.raises(Invalid):  # the sign counts towards the 5000 characters
        num.integer("-1" + "0" * 4999, "v")


@pytest.mark.parametrize("value", [
    True, None, 1.0, "5", str(2**53 - 1), "-" + str(2**53 - 1), "09007199254740992", "+9007199254740992",
    "9007199254740992 ", "９００７１９９２５４７４０９９２", "1" * 5001, "", "-", "0x20000000000000", [1],
])  # fmt: skip
def test_integer_rejects(value):
    with pytest.raises(Invalid):
        num.integer(value, "v")


def test_rational():
    assert num.rational([0, 1], "r") == 0
    assert num.rational([-3, 4], "r") == Fraction(-3, 4)
    assert num.rational([4722366482869645, "4722366482869645213696"], "r") == Fraction(1e-6)
    for bad in ([2, 4], [0, 2], [1, 0], [1, -2], [1], [1, 2, 3], "1/2", [True, 1], [1, 1.0], None):
        with pytest.raises(Invalid):
            num.rational(bad, "r")


def test_float64_matches_ieee():
    rng = random.Random(2)
    samples = [0.0, -0.0, 5e-324, 2.2250738585072014e-308, 2.225073858507201e-308, 1.0, -1.5,
               math.pi / 4, 1.7976931348623157e308]  # fmt: skip
    samples += [struct.unpack(">d", rng.randbytes(8))[0] for _ in range(300)]
    for x in samples:
        if math.isnan(x) or math.isinf(x):
            continue
        value, e = num.float64(f64(x), "f")
        assert value == Fraction(x)
        assert Fraction(2) ** (max(e, 1) - 1075) == Fraction(math.ulp(abs(x)))
    assert f64(math.pi / 4) == "3fe921fb54442d18"


@pytest.mark.parametrize("bad", ["7ff0000000000000", "fff8000000000001", "3FE921FB54442D18", "3fe921fb54442d1",
                                 "3fe921fb54442d180", 0, None, "zzzzzzzzzzzzzzzz"])  # fmt: skip
def test_float64_rejects(bad):
    with pytest.raises(Invalid):
        num.float64(bad, "f")


def test_angle_encoding():
    assert num.angle([1, 2], "a") == (1, 2, None)
    assert num.angle([0, 0], "a") == (0, 0, None)
    assert num.angle([-6, 0], "a")[0] == -6
    assert num.angle([str(2**63 - 1), 0], "a")[0] == 2**63 - 1
    for bad in ([2, 1], [0, 1], [1, 25], [1, -1], [1, "2"], [1], [1, 2, "x"], [str(2**63), 0],
                [str(-(2**63)), 0], [1.0, 2], [1, True], [1, 2, "3fe921fb54442d18", 0], "pi"):
        with pytest.raises(Invalid):
            num.angle(bad, "a")


def shift(m, k, x, max_k=10, gphase=False):
    return num.angle_shift(m, k, num.float64(f64(x), "f"), max_k, gphase)


def test_angle_rule_accepts_ordinary_readings():
    for m, k in [(1, 2), (1, 0), (-3, 1), (2, 0), (7, 3), (1, 10), (-1023, 10), (201, 6)]:
        x = math.pi * m / 2**k
        got = shift(m, k, x)
        assert 0 <= got <= 8 * Fraction(math.ulp(abs(x)))
        assert abs(float(got)) < 1e-12
    assert float(shift(1, 2, math.pi / 4)) == pytest.approx(3.06e-17, rel=0.01)  # spec example


def test_angle_rule_window_is_8_ulp():
    x = math.pi / 4
    for steps in range(-12, 13):
        y = x
        for _ in range(abs(steps)):
            y = math.nextafter(y, math.inf if steps > 0 else -math.inf)
        if abs(steps) <= 7:
            shift(1, 2, y)
        elif abs(steps) >= 9:
            with pytest.raises(Invalid) as info:
                shift(1, 2, y)
            assert info.value.code == "angle_rule"


def test_angle_rule_rejections():
    cases = [
        (1, 11, math.pi / 2**11, 10, False),  # k > max_k
        (1, 0, 0.0, 10, False),  # zero read as non-zero
        (1, 0, -0.0, 10, True),
        (0, 0, 4e-16, 10, False),  # non-zero rotation read as 0
        (0, 0, 1e-14, 10, True),  # too far from 0 even for gphase
        (1, 2, math.pi / 2, 10, False),  # wrong grid point
        (2**22, 0, math.pi * 2**22, 10, False),  # huge angle: tolerance not negligible
    ]
    for m, k, x, max_k, gphase in cases:
        with pytest.raises(Invalid) as info:
            shift(m, k, x, max_k, gphase)
        assert info.value.code == "angle_rule"


def test_angle_rule_zero_and_gphase_residue():
    assert shift(0, 0, 0.0) == 0 and shift(0, 0, -0.0, gphase=True) == 0
    assert shift(0, 0, 4e-16, gphase=True) == Fraction(4e-16)
    assert shift(0, 0, -7e-15, gphase=True) == Fraction(7e-15)  # tol = 2^-47 ~ 7.1e-15
    with pytest.raises(Invalid):
        shift(0, 0, 7.2e-15, gphase=True)
    # a tiny non-zero gphase is judged against ulp(2 pi), a tiny rotation against its own ulp
    with pytest.raises(Invalid):
        shift(1, 24, 1e-9, max_k=24)
    assert shift(1, 20, math.pi / 2**20, max_k=24) >= 0


def test_approx():
    assert num.approx(Fraction(0)) == "0"
    assert num.approx(Fraction(1)) == "1.00000e+0"
    assert num.approx(Fraction(-1, 8)) == "-1.25000e-1"
    assert num.approx(Fraction(123456789)) == "1.23457e+8"
    assert num.approx(Fraction(1, 10**6000)) == "1.00000e-6000"
    assert num.approx(Fraction(10**6000 - 1)) == "1.00000e+6000"
    assert num.approx(Fraction(999994, 10**9)) == "9.99994e-4"
    assert num.approx(Fraction(1e-6)) == "1.00000e-6"
    rng = random.Random(3)
    for _ in range(200):
        q = Fraction(rng.randrange(1, 10**30), rng.randrange(1, 10**30))
        assert float(num.approx(q)) == pytest.approx(float(q), rel=1e-5)
