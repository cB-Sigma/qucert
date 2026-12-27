"""Fixed-point simulation with a proven error bound (spec sections 18.1 to 18.3).

A real number v is an integer V standing for V / 2^p; a complex number is a pair of integers.
Everything is integer arithmetic; this is the reference procedure of the specification.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt

from .gates import Circuit, Gate
from .num import PI_HI, PI_LO

HALF = Fraction(1, 2)


@lru_cache(maxsize=4096)
def trig(r: Fraction, d: Fraction, p: int) -> tuple[int, int]:
    """Section 18.2, TRIG(r, d, p): integers (C, S) within 1 of 2^p cos(a), 2^p sin(a), a = r + pi*d.
    The reference method, step by step, in exact integer / rational arithmetic."""
    # 1. a = j pi/2 + rho, rho = r + pi f.
    j = (2 * d + HALF).__floor__() if r == 0 else (2 * r / PI_LO + 2 * d + HALF).__floor__()
    f = d - Fraction(j, 2)
    if abs(r) >= 2**64:  # 18.2 proves the bound for |r| < 2^64; 21.4: the sums of a file stay below 2^60
        raise ArithmeticError("angle too large for TRIG")
    # 2. lo <= rho <= lo + |f| 10^-150.
    lo = r + f * (PI_LO if f >= 0 else PI_HI)
    # 3. x = R / 2^q.
    q = p + 32
    R = (lo * 2**q).__floor__()
    if abs(R) > 1 << q:
        raise ArithmeticError("TRIG: |x| > 1")
    # 4. Taylor sums with T terms, (2T)! >= 2^(q+2), over one denominator each.
    T = 1
    while factorial(2 * T) < 1 << (q + 2):
        T += 1
    R2, fc, fs = R * R, factorial(2 * T - 2), factorial(2 * T - 1)
    c_num = s_num = 0
    power = 1  # R^(2i)
    for i in range(T):
        sign = -1 if i % 2 else 1
        c_num += sign * power * (fc // factorial(2 * i)) << (q * (2 * T - 2 - 2 * i))
        s_num += sign * power * R * (fs // factorial(2 * i + 1)) << (q * (2 * T - 2 - 2 * i))
        power *= R2
    c_den, s_den = fc << (q * (2 * T - 2)), fs << (q * (2 * T - 1))
    # 5. Round to nearest: floor(2^p c + 1/2).
    C0 = ((c_num << (p + 1)) + c_den) // (2 * c_den)
    S0 = ((s_num << (p + 1)) + s_den) // (2 * s_den)
    # 6. The quadrant.
    return ((C0, S0), (-S0, C0), (-C0, -S0), (S0, -C0))[j % 4]


def elementary(gate: Gate) -> list:
    """Section 18.3: the elementary gates of a gate, as (name, angle pair (r, d) or None).
    u = p(lambda), ry(theta), p(phi); r = rz(-phi), rx(theta), rz(phi); every other gate is one."""
    if gate.name == "u":
        return [("p", gate.pair(2)), ("ry", gate.pair(0)), ("p", gate.pair(1))]
    if gate.name == "r":
        r, d = gate.pair(1)
        return [("rz", (-r, -d)), ("rx", gate.pair(0)), ("rz", (r, d))]
    return [(gate.name, gate.pair(0) if gate.angles else None)]


def elementary_count(circuit: Circuit) -> int:
    """G_e of section 18.3: 3 for each u and r, 1 for every other gate."""
    return sum(3 if gate.name in ("u", "r") else 1 for gate in circuit.gates)


def eps(circuit: Circuit, p: int) -> Fraction:
    """Section 18.3: eps(circuit) = G_e (2^ceil((n+1)/2) + 12) / 2^p."""
    return Fraction(elementary_count(circuit) * ((1 << ((circuit.num_qubits + 2) // 2)) + 12), 1 << p)


def _matrix(name: str, angle, p: int) -> list:
    """Fixed-point matrix of an elementary gate (18.1, 18.3): rows of (re, im) integer pairs."""
    one, zero, half = (1 << p, 0), (0, 0), 1 << (p - 1)
    i, minus_one, minus_i = (0, 1 << p), (-(1 << p), 0), (0, -(1 << p))
    H = isqrt(1 << (2 * p - 1))  # 1/sqrt(2)

    def diag(*entries):
        return [[e if r == c else zero for c in range(len(entries))] for r, e in enumerate(entries)]

    if angle is not None:
        r, d = angle
        if name in ("p", "gphase"):  # the angle itself enters
            C, S = trig(r, d, p)
            return diag(one, (C, S)) if name == "p" else [[(C, S)]]
        C, S = trig(r / 2, d / 2, p)  # theta / 2
        if name == "rz":
            return diag((C, -S), (C, S))
        if name == "rzz":
            return diag((C, -S), (C, S), (C, S), (C, -S))
        if name == "rx":
            return [[(C, 0), (0, -S)], [(0, -S), (C, 0)]]
        if name == "ry":
            return [[(C, 0), (-S, 0)], [(S, 0), (C, 0)]]
    table = {
        "x": [[zero, one], [one, zero]],
        "y": [[zero, minus_i], [i, zero]],
        "z": diag(one, minus_one),
        "h": [[(H, 0), (H, 0)], [(H, 0), (-H, 0)]],
        "s": diag(one, i),
        "sdg": diag(one, minus_i),
        "t": diag(one, (H, H)),
        "tdg": diag(one, (H, -H)),
        "sx": [[(half, half), (half, -half)], [(half, -half), (half, half)]],
        "sxdg": [[(half, -half), (half, half)], [(half, half), (half, -half)]],
        "swap": [[one, zero, zero, zero], [zero, zero, one, zero], [zero, one, zero, zero], [zero, zero, zero, one]],
        "iswap": [[one, zero, zero, zero], [zero, zero, i, zero], [zero, i, zero, zero], [zero, zero, zero, one]],
    }  # fmt: skip
    if angle is None and name in table:
        return table[name]
    raise ArithmeticError(f"no fixed-point matrix for {name}")


def _apply(re: list, im: list, gate: Gate, matrix: list, p: int) -> None:
    """18.3: new amplitude = floor(sum_j M_ij v_j / 2^p), real and imaginary part, on every group of
    amplitudes whose controls are satisfied.  A row that is exactly a row of the identity is skipped:
    floor(2^p v / 2^p) = v."""
    one = 1 << p
    rows = []
    for t, row in enumerate(matrix):
        entries = [(s, a, b) for s, (a, b) in enumerate(row) if a or b]
        if entries != [(t, one, 0)]:
            rows.append((t, entries))
    if not rows:
        return
    offsets = [sum(((t >> j) & 1) << q for j, q in enumerate(gate.targets))
               for t in range(1 << len(gate.targets))]  # fmt: skip
    tmask, cmask, cval = offsets[-1], gate.cmask, gate.cval
    for base in range(len(re)):
        if base & tmask or base & cmask != cval:
            continue
        old_re = [re[base | off] for off in offsets]
        old_im = [im[base | off] for off in offsets]
        for t, entries in rows:
            acc_re = acc_im = 0
            for s, a, b in entries:
                x, y = old_re[s], old_im[s]
                acc_re += a * x - b * y
                acc_im += a * y + b * x
            re[base | offsets[t]] = acc_re >> p
            im[base | offsets[t]] = acc_im >> p


def simulate(circuit: Circuit, p: int, start: dict) -> tuple[list, list]:
    """Fixed-point state of `circuit` from `start`, a dict {index: (re, im)} of integers in units of
    2^-p.  It is within eps(circuit, p) of the true state (18.3).  The caller checked the limits."""
    size = 1 << circuit.num_qubits
    re, im = [0] * size, [0] * size
    for x, (a, b) in start.items():
        re[x], im[x] = a, b
    cache: dict = {}
    for gate in circuit.gates:
        for step in elementary(gate):
            if step not in cache:
                cache[step] = _matrix(step[0], step[1], p)
            _apply(re, im, gate, cache[step], p)
    return re, im
