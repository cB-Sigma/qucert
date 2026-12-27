"""Circuits: parsing, the gate vocabulary qucert-gates-1, exact simulation
(spec sections 4 and 6; angles in radians, wide circuits and the source text member of sections 16
and 22 when the file is a 1.1 file)."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from .errors import Unsupported, malformed
from .num import angle, angle_shift, float64, rational, sha256_string, small_int
from .ring import sp_add, sp_mul, sp_neg, vmono, zeta

FULL, HALF = "full", "half"

# Section 4 table: name -> (number of targets, how each angle enters).
VOCABULARY = {
    "x": (1, ()), "y": (1, ()), "z": (1, ()), "h": (1, ()),
    "s": (1, ()), "sdg": (1, ()), "t": (1, ()), "tdg": (1, ()),
    "sx": (1, ()), "sxdg": (1, ()), "swap": (2, ()), "iswap": (2, ()),
    "p": (1, (FULL,)),
    "rz": (1, (HALF,)), "rx": (1, (HALF,)), "ry": (1, (HALF,)), "rzz": (2, (HALF,)),
    "r": (1, (HALF, FULL)),
    "u": (1, (HALF, FULL, FULL)),
    "gphase": (0, (FULL,)),
}  # fmt: skip


@dataclass(frozen=True, slots=True)
class Gate:
    name: str
    targets: tuple  # qubit of matrix index bit j
    cmask: int  # control qubits as a bit mask
    cval: int  # required values of the control bits
    angles: tuple  # ((m, k), ...); (0, 0) stands in for an angle in radians
    floats: tuple  # per angle [m, k, f]: (Fraction value, biased exponent), else None
    rads: tuple = ()  # 1.1: per angle, the Fraction r of {"rad": r} or None; () when there is none

    def pair(self, i: int) -> tuple[Fraction, Fraction]:
        """Section 16.3: angle i as (r, d), the real number r + pi*d."""
        if self.rads and self.rads[i] is not None:
            return self.rads[i], Fraction(0)
        m, k = self.angles[i]
        return Fraction(0), Fraction(m, 2**k)


@dataclass(frozen=True, slots=True)
class Circuit:
    num_qubits: int
    gates: tuple
    sha256: str
    source: dict | None
    has_rad: bool = False  # 1.1: some angle is {"rad": ...}


def check_members(obj, what: str, required: tuple, optional: tuple = ()) -> None:
    """Sections 2 and 12: an undefined member is 'unsupported', a missing one 'malformed'."""
    if not isinstance(obj, dict):
        raise malformed(f"{what} must be an object")
    for key in obj:
        if key not in required and key not in optional:
            raise Unsupported("unknown_member", f"{what}: unknown member {key[:40]!r}")
    for key in required:
        if key not in obj:
            raise malformed(f"{what}: missing member {key!r}")


def _rad_angle(value, what: str) -> Fraction:
    """Section 16.3: {"rad": Rational r, "f": optional Float64 whose value is r exactly}, with |r| < 2^32
    and the denominator of r a power of two, at most 2^1100."""
    check_members(value, what, ("rad",), ("f",))
    r = rational(value["rad"], f"{what}.rad")
    if abs(r) >= 2**32:
        raise malformed(f"{what}: |rad| must be below 2^32")
    if r.denominator & (r.denominator - 1) or r.denominator > 2**1100:
        raise malformed(f"{what}: the denominator of rad must be a power of two, at most 2^1100")
    if "f" in value and float64(value["f"], f"{what}.f")[0] != r:
        raise malformed(f"{what}: f is not the double with value rad")
    return r


def _parse_gate(obj, n: int, what: str, v11: bool = False) -> Gate:
    check_members(obj, what, ("g", "q"), ("c", "a"))
    name = obj["g"]
    if not isinstance(name, str):
        raise malformed(f"{what}: g must be a string")
    if name not in VOCABULARY:
        raise Unsupported("unknown_gate", f"{what}: unknown gate {name[:40]!r}")
    n_targets, kinds = VOCABULARY[name]

    q = obj["q"]
    if not isinstance(q, list) or len(q) != n_targets:
        raise malformed(f"{what}: {name} takes {n_targets} target qubit(s)")
    targets = tuple(small_int(v, 0, n - 1, f"{what} target") for v in q)
    if len(set(targets)) != len(targets):
        raise malformed(f"{what}: repeated target qubit")

    cmask = cval = 0
    if "c" in obj:
        controls = obj["c"]
        if not isinstance(controls, list) or not controls:
            raise malformed(f"{what}: c must be a non-empty list (absent when there is no control)")
        previous = -1
        for item in controls:
            if not isinstance(item, list) or len(item) != 2:
                raise malformed(f"{what}: a control is [qubit, value]")
            qubit = small_int(item[0], 0, n - 1, f"{what} control qubit")
            value = small_int(item[1], 0, 1, f"{what} control value")
            if qubit <= previous or qubit in targets:
                raise malformed(f"{what}: controls must be sorted, distinct and not targets")
            previous = qubit
            cmask |= 1 << qubit
            cval |= value << qubit

    if kinds:
        raw = obj.get("a")
        if not isinstance(raw, list) or len(raw) != len(kinds):
            raise malformed(f"{what}: {name} takes {len(kinds)} angle(s)")
        rads = tuple(_rad_angle(v, f"{what} angle") if v11 and isinstance(v, dict) else None for v in raw)
        parsed = [angle(v, f"{what} angle") if r is None else (0, 0, None) for v, r in zip(raw, rads)]
        if any(r is not None for r in rads):
            return Gate(name, targets, cmask, cval, tuple((m, k) for m, k, _ in parsed),
                        tuple(f for _, _, f in parsed), rads)  # fmt: skip
    else:
        if "a" in obj:
            raise malformed(f"{what}: {name} takes no angle; a must be absent")
        parsed = []
    return Gate(name, targets, cmask, cval,
                tuple((m, k) for m, k, _ in parsed), tuple(f for _, _, f in parsed))  # fmt: skip


MAX_QUBITS, MAX_WIDE_QUBITS = 64, 16384  # sections 4 and 16.4


def parse_circuit(obj, what: str, max_gates: int, v11: bool = False) -> Circuit:
    """Section 4.  `obj` is already known to be an object with a verified hash.  With `v11` (a 1.1
    file): up to 16384 wires (16.4), angles in radians (16.3), a source with a `text` (22)."""
    check_members(obj, what, ("num_qubits", "gates", "sha256"), ("source",))
    n = small_int(obj["num_qubits"], 0, MAX_WIDE_QUBITS if v11 else MAX_QUBITS, f"{what}.num_qubits")
    raw = obj["gates"]
    if not isinstance(raw, list):
        raise malformed(f"{what}.gates must be a list")
    if len(raw) > max_gates:
        raise Unsupported("resource_limit", f"{what}: more than {max_gates} gates")
    source = obj.get("source")
    if "source" in obj:
        check_members(source, f"{what}.source", ("format", "sha256", "size"), ("name", "text") if v11 else ("name",))
        sha256_string(source["sha256"], f"{what}.source.sha256")
        small_int(source["size"], 0, 2**53, f"{what}.source.size")
        for key in ("format", "name", "text"):
            if key in source and not isinstance(source[key], str):
                raise malformed(f"{what}.source.{key} must be a string")
        if "text" in source and source["format"] != "qasm2-flat":  # section 22
            raise malformed(f"{what}.source: a text needs format 'qasm2-flat'")
    gates = tuple(_parse_gate(g, n, f"{what}.gates[{i}]", v11) for i, g in enumerate(raw))
    return Circuit(n, gates, obj["sha256"], source, any(g.rads for g in gates))


def shift_bound(circuit: Circuit, max_k: int) -> tuple[Fraction, int]:
    """Sections 5 and 9: check every angle read from a float; return
    (delta_circuit, number of such angles)."""
    delta, count = Fraction(0), 0
    for gate in circuit.gates:
        for (m, k), f in zip(gate.angles, gate.floats):
            if f is not None:
                delta += angle_shift(m, k, f, max_k, gate.name == "gphase")
                count += 1
    return delta, count


def ring_order(circuits) -> int:
    """Section 6: the smallest N >= 8 making every gate entry a power of zeta_N."""
    log_n = 3
    for circuit in circuits:
        for gate in circuit.gates:
            for (m, k), kind in zip(gate.angles, VOCABULARY[gate.name][1]):
                if m != 0:
                    log_n = max(log_n, k + (1 if kind == FULL else 2))
    return 1 << log_n


# -- matrices -----------------------------------------------------------------


def _exact_div(a: int, b: int) -> int:
    q, r = divmod(a, b)
    if r:
        raise ArithmeticError("angle is not on the grid of the ring order")
    return q


def gate_matrix(name: str, angles: tuple, N: int) -> tuple[int, list]:
    """Section 4 table with the entries of section 6.

    Returns (h, rows): the matrix is 2^-h * rows, each entry a sparse ring
    element {j: c} (see ring.py).  Row/column index bit j is target j.
    """
    def z(power):  # zeta_N^power
        return zeta(power, N)

    def full(i, sign=1):  # e^(+-i theta) = zeta^(+-m N / 2^(k+1))
        m, k = angles[i]
        return z(sign * _exact_div(m * N, 2 ** (k + 1)))

    def half(i):  # a = m N / 2^(k+2): e^(i theta/2), e^(-i theta/2), 2 cos(theta/2), 2 sin(theta/2)
        m, k = angles[i]
        a = _exact_div(m * N, 2 ** (k + 2))
        return z(a), z(-a), sp_add(z(a), z(-a)), sp_add(z(a - N // 4), z(N // 4 - a))

    def mul(*factors):
        out = one
        for factor in factors:
            out = sp_mul(out, factor, N)
        return out

    one, zero, i = z(0), {}, z(N // 4)
    minus_one, minus_i = sp_neg(one), sp_neg(i)

    def diag(*entries):
        return [[e if r == c else zero for c in range(len(entries))] for r, e in enumerate(entries)]

    if name == "x":
        return 0, [[zero, one], [one, zero]]
    if name == "y":
        return 0, [[zero, minus_i], [i, zero]]
    if name == "z":
        return 0, diag(one, minus_one)
    if name == "h":  # 1/sqrt(2) = (zeta^(N/8) - zeta^(3N/8)) / 2
        r = sp_add(z(N // 8), sp_neg(z(3 * N // 8)))
        return 1, [[r, r], [r, sp_neg(r)]]
    if name == "s":
        return 0, diag(one, i)
    if name == "sdg":
        return 0, diag(one, minus_i)
    if name == "t":
        return 0, diag(one, z(N // 8))
    if name == "tdg":
        return 0, diag(one, z(-N // 8))
    if name == "sx":
        p, m = sp_add(one, i), sp_add(one, minus_i)
        return 1, [[p, m], [m, p]]
    if name == "sxdg":
        p, m = sp_add(one, i), sp_add(one, minus_i)
        return 1, [[m, p], [p, m]]
    if name == "swap":  # index 1 = |q0=1, q1=0>, index 2 = |q0=0, q1=1>
        return 0, [[one, zero, zero, zero], [zero, zero, one, zero],
                   [zero, one, zero, zero], [zero, zero, zero, one]]  # fmt: skip
    if name == "iswap":
        return 0, [[one, zero, zero, zero], [zero, zero, i, zero],
                   [zero, i, zero, zero], [zero, zero, zero, one]]  # fmt: skip
    if name == "p":
        return 0, diag(one, full(0))
    if name == "gphase":
        return 0, [[full(0)]]
    if name == "rz":
        e, e_inv, _, _ = half(0)
        return 0, diag(e_inv, e)
    if name == "rzz":
        e, e_inv, _, _ = half(0)
        return 0, diag(e_inv, e, e, e_inv)
    if name == "rx":
        _, _, c, s = half(0)
        return 1, [[c, mul(minus_i, s)], [mul(minus_i, s), c]]
    if name == "ry":
        _, _, c, s = half(0)
        return 1, [[c, sp_neg(s)], [s, c]]
    if name == "r":
        _, _, c, s = half(0)
        return 1, [[c, mul(minus_i, full(1, -1), s)], [mul(minus_i, full(1), s), c]]
    if name == "u":
        _, _, c, s = half(0)
        e_phi, e_lam = full(1), full(2)
        return 1, [[c, sp_neg(mul(e_lam, s))], [mul(e_phi, s), mul(e_phi, e_lam, c)]]
    raise ArithmeticError(f"no matrix for gate {name}")


# -- simulation ---------------------------------------------------------------
# A state is (e, amps): amplitude x is 2^-e * amps[x], amps[x] a vector (list of
# d ints) or None for an exact zero.  After `simulate` the pair is in the unique
# canonical form: e = 0, or some coefficient is odd.


def _reduce(amps: list, e: int) -> int:
    """Divide out common factors of two; return the new exponent."""
    if e == 0:
        return 0
    acc = 0
    for vec in amps:
        if vec is not None:
            for c in vec:
                acc |= c
    if acc == 0:
        return 0
    twos = min(e, (acc & -acc).bit_length() - 1)
    if twos:
        for x, vec in enumerate(amps):
            if vec is not None:
                amps[x] = [c >> twos for c in vec]
    return e - twos


def _apply(amps: list, gate: Gate, h: int, rows: list) -> None:
    """Section 4, controls: M on the targets where every control has its value,
    identity elsewhere (scaled by 2^h, because the whole state shares one exponent)."""
    offsets = [sum(((t >> j) & 1) << q for j, q in enumerate(gate.targets))
               for t in range(1 << len(gate.targets))]  # fmt: skip
    tmask = offsets[-1]
    cmask, cval = gate.cmask, gate.cval
    for base in range(len(amps)):
        if base & tmask:
            continue
        if base & cmask != cval:
            if h:
                for off in offsets:
                    vec = amps[base | off]
                    if vec is not None:
                        amps[base | off] = [c << h for c in vec]
            continue
        old = [amps[base | off] for off in offsets]
        if all(vec is None for vec in old):
            continue
        for t, row in enumerate(rows):
            acc = None
            for s, terms in row:
                vec = old[s]
                if vec is None:
                    continue
                for j, c in terms:
                    part = vmono(vec, j, c)
                    acc = part if acc is None else [a + b for a, b in zip(acc, part)]
            amps[base | offsets[t]] = acc if acc is not None and any(acc) else None


def simulate(circuit: Circuit, N: int, start: dict) -> tuple[int, list]:
    """Exact final state of `circuit` from the (unnormalised) state `start`,
    a dict {basis index: vector}.  The caller has checked the resource limits."""
    amps: list = [None] * (1 << circuit.num_qubits)
    for x, vec in start.items():
        amps[x] = list(vec)
    cache: dict = {}
    e = pending = 0
    for gate in circuit.gates:
        key = (gate.name, gate.angles)
        if key not in cache:
            h, matrix = gate_matrix(gate.name, gate.angles, N)
            cache[key] = h, [[(s, list(entry.items())) for s, entry in enumerate(row) if entry]
                             for row in matrix]  # fmt: skip
        h, rows = cache[key]
        _apply(amps, gate, h, rows)
        e += h
        pending += h
        if pending >= 32:  # keep coefficients small
            e, pending = _reduce(amps, e), 0
    return _reduce(amps, e), amps
