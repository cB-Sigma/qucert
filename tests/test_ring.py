"""Ring arithmetic and exact signs (sections 6 and 7)."""

import cmath
import math
import random
from fractions import Fraction

import pytest

from qucert import ring
from qucert.errors import Unsupported
from qucert.ring import Cyc, vconj, vmono, vmul, vnorm2


def value(c, den=1) -> complex:
    n_order = 2 * len(c)
    return sum(x * cmath.exp(2j * math.pi * j / n_order) for j, x in enumerate(c)) / den


def rand_vec(rng, d, bound=50):
    return [rng.randrange(-bound, bound + 1) for _ in range(d)]


def rand_cyc(rng, d):
    return Cyc(rand_vec(rng, d), rng.choice([1, 2, 3, 8, 10]))


@pytest.mark.parametrize("d", [4, 8, 16, 64])
def test_ring_axioms(d):
    rng = random.Random(d)
    zero, one = Cyc.const(d, 0), Cyc.const(d, 1)
    for _ in range(40):
        a, b, c = (rand_cyc(rng, d) for _ in range(3))
        assert a + b == b + a and a * b == b * a
        assert (a + b) + c == a + (b + c) and (a * b) * c == a * (b * c)
        assert a * (b + c) == a * b + a * c
        assert a + zero == a and a * one == a and (a * zero).is_zero()
        assert (a - a).is_zero() and a + (-a) == zero
        assert (a * b).conj() == a.conj() * b.conj() and a.conj().conj() == a
        assert a + Fraction(1, 3) == a + Cyc.const(d, Fraction(1, 3))
        assert 2 - a == -(a - 2) and 3 * a == a + a + a
        assert not (a == a + 1)


@pytest.mark.parametrize("d", [4, 8, 32])
def test_operations_match_complex_numbers(d):
    rng = random.Random(100 + d)
    for _ in range(40):
        a, b = rand_vec(rng, d), rand_vec(rng, d)
        assert value(vmul(a, b)) == pytest.approx(value(a) * value(b), rel=1e-9, abs=1e-6)
        assert value(vconj(a)) == pytest.approx(value(a).conjugate(), rel=1e-9, abs=1e-6)
        j = rng.randrange(-5 * d, 5 * d)
        assert value(vmono(a, j, 3)) == pytest.approx(3 * value(a) * cmath.exp(1j * math.pi * j / d), abs=1e-6)
        norm = Cyc(vnorm2(a))
        assert norm.is_real() and value(norm.c).real == pytest.approx(abs(value(a)) ** 2, rel=1e-9)


def test_zeta_relations():
    for n_order in (8, 16, 64):
        d = n_order // 2
        unit = [1] + [0] * (d - 1)
        assert vmono(unit, d) == [-1] + [0] * (d - 1)  # zeta^d = -1
        assert vmono(unit, n_order) == unit
        assert vmono(unit, -1) == vconj(vmono(unit, 1))
        assert ring.zeta(n_order + 3, n_order) == {3: 1} and ring.zeta(d + 1, n_order) == {1: -1}
        assert ring.zeta(-1, n_order) == {d - 1: -1}
        i = ring.sp_dense(ring.zeta(n_order // 4, n_order), d)
        assert vmul(i, i) == [-1] + [0] * (d - 1)
        # 1/sqrt(2) = (zeta^(N/8) - zeta^(3N/8)) / 2
        r = ring.sp_dense(ring.sp_add(ring.zeta(n_order // 8, n_order), ring.zeta(3 * n_order // 8, n_order, -1)), d)
        assert vmul(r, r) == [2] + [0] * (d - 1)
        assert ring.sp_mul({1: 2}, {d - 1: 3}, n_order) == {0: -6}
        assert ring.sp_add({1: 2}, {1: -2}) == {}


@pytest.mark.parametrize("d", [4, 8, 16, 256, 1024])
def test_cosine_enclosures(d):
    for p in (64, 128):
        lo, hi = ring._cos_table(d, p)
        assert len(lo) == d // 2 + 1
        for j in range(d // 2 + 1):
            assert 0 <= lo[j] <= hi[j] <= 1 << p
            assert hi[j] - lo[j] < 1 << (p - 40)
            assert lo[j] / 2**p == pytest.approx(math.cos(math.pi * j / d), abs=1e-12)
        assert lo[0] == hi[0] == 1 << p and lo[-1] == hi[-1] == 0
    # exact algebraic checks: 2 cos^2(x) - 1 = cos(2x), inside the enclosures
    p = 128
    lo, hi = ring._cos_table(d, p)
    for j in range(1, d // 4):
        assert 2 * lo[j] ** 2 - (1 << 2 * p) <= hi[2 * j] << p
        assert 2 * hi[j] ** 2 - (1 << 2 * p) >= lo[2 * j] << p


def real_cyc(rng, d, bound):
    c = [0] * d
    c[0] = rng.randrange(-bound, bound + 1)
    for j in range(1, d // 2):
        c[j] = rng.randrange(-bound, bound + 1)
        c[d - j] = -c[j]
    return Cyc(c, rng.choice([1, 4, 7]))


@pytest.mark.parametrize("d", [4, 8, 16, 128])
def test_sign_matches_floats(d):
    rng = random.Random(200 + d)
    for _ in range(200):
        x = real_cyc(rng, d, 1000)
        approx = value(x.c).real
        if abs(approx) > 1e-6:
            assert x.sign() == (1 if approx > 0 else -1)
        assert (-x).sign() == -x.sign()
    assert Cyc.const(d, 0).sign() == 0 and Cyc.const(d, Fraction(-1, 3)).sign() == -1


def test_sign_rejects_non_real():
    with pytest.raises(ArithmeticError):
        Cyc([0, 1, 0, 0]).sign()
    with pytest.raises(ArithmeticError):
        Cyc([0, 0, 1, 0]).sign()  # i


def sqrt2(d):  # 2 cos(pi/4) = zeta^(N/8) - zeta^(3N/8)
    c = [0] * d
    c[d // 4], c[3 * d // 4] = 1, -1
    return Cyc(c)


@pytest.mark.parametrize("d", [4, 32])
def test_sign_near_zero_needs_more_precision(d):
    """q*sqrt(2) - p for continued-fraction convergents p/q of sqrt(2): the sign
    alternates and the value is about 1/(2.8 q), far below the starting precision."""
    r = sqrt2(d)
    assert (r * r - 2).is_zero()
    p, q = 1, 1
    for step in range(1, 1200):
        p, q = p + 2 * q, p + q
        exact = 2 * q * q - p * p  # sign(q sqrt(2) - p) = sign(2 q^2 - p^2) = +-1
        assert (r * q - p).sign() == exact == (-1 if step % 2 else 1)
    assert q.bit_length() > 1500


def test_sign_precision_cap(monkeypatch):
    monkeypatch.setattr(ring, "SIGN_MAX_BITS", 256)
    p, q = 1, 1
    for _ in range(400):
        p, q = p + 2 * q, p + q
    with pytest.raises(Unsupported) as info:
        (sqrt2(4) * q - p).sign()
    assert info.value.code == "resource_limit"


def test_real_predicate():
    assert Cyc([5, 1, 0, -1]).is_real() and Cyc([5, 0, 0, 0]).is_real()
    assert not Cyc([5, 1, 0, 1]).is_real() and not Cyc([0, 0, 1, 0]).is_real()
