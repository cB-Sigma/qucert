"""Evidence `stabilizer-tableau` (spec section 20): Pauli propagation through Clifford circuits.

A Pauli is (x, z, s): i^s prod_q X_q^(x_q) Z_q^(z_q).  The tableau of a circuit is the 2n Paulis
U X_q U^dagger (rows 0 .. n-1, "d_q") and U Z_q U^dagger (rows n .. 2n-1, "g_q").  It is stored by
columns: X[q] and Z[q] are integers whose bit `row` is x_q resp. z_q of that row, and s is two bit
planes (s = s0 + 2 s1).  A primitive is then a few operations on integers of 2n bits.
"""

from __future__ import annotations

from fractions import Fraction

from .claims import Context
from .claims11 import EquivalenceClaim, StateClaim
from .errors import Invalid, malformed
from .gates import Circuit, Gate, check_members


def _outside(gate: Gate) -> Invalid:
    return Invalid("gate_set", f"gate {gate.name!r} is not in Clifford form (section 20.2)")


def _j(gate: Gate, i: int) -> int:
    """20.2: j(angle) = m * 2^(1-k) mod 4 for [m, k] with k <= 1; anything else is not Clifford form."""
    m, k = gate.angles[i]
    if (gate.rads and gate.rads[i] is not None) or k > 1:
        raise _outside(gate)
    return (m << (1 - k)) % 4


def primitives(gate: Gate) -> list:
    """20.2: the primitives ("h", q), ("s", q), ("cx", c, t) of a gate in Clifford form, in the order
    they are applied.  Raises Invalid('gate_set') for every other gate."""
    name, q = gate.name, gate.targets
    controls = [(c, (gate.cval >> c) & 1) for c in range(gate.cmask.bit_length()) if (gate.cmask >> c) & 1]
    if name == "gphase":
        # 20.2: without controls a global phase is no primitive at all, whatever its angle (also
        # [m, k] with k >= 2 and {"rad": ...}): a tableau does not see it, and no claim that this
        # evidence proves depends on it.  With controls it is a relative phase: outside the gate set.
        if controls:
            raise _outside(gate)
        return []
    js = [_j(gate, i) for i in range(len(gate.angles))]  # every other angle has k <= 1 (16.2)

    def h(t):
        return [("h", t)]

    def s(t, power=1):
        return [("s", t)] * (power % 4)

    def cx(c, t):
        return [("cx", c, t)]

    def rx(t, j):
        return h(t) + s(t, j) + h(t)

    def ry(t, j):
        return s(t, 3) + rx(t, j) + s(t)

    if len(controls) == 1:
        (c, value), flip = controls[0], []
        if name not in ("x", "z", "y"):
            raise _outside(gate)
        if value == 0:  # an x on the control before and after
            flip = h(c) + s(c, 2) + h(c)
        t = q[0]
        body = {"x": cx(c, t), "z": h(t) + cx(c, t) + h(t), "y": s(t, 3) + cx(c, t) + s(t)}[name]
        return flip + body + flip
    if controls:
        raise _outside(gate)
    if name == "h":
        return h(q[0])
    if name in ("s", "sdg", "z"):
        return s(q[0], {"s": 1, "sdg": 3, "z": 2}[name])
    if name == "x":
        return h(q[0]) + s(q[0], 2) + h(q[0])
    if name == "y":
        return s(q[0], 2) + h(q[0]) + s(q[0], 2) + h(q[0])
    if name in ("sx", "sxdg"):
        return h(q[0]) + s(q[0], 1 if name == "sx" else 3) + h(q[0])
    if name in ("swap", "iswap"):
        ops = cx(q[0], q[1]) + cx(q[1], q[0]) + cx(q[0], q[1])
        if name == "iswap":
            ops += s(q[0]) + s(q[1]) + h(q[1]) + cx(q[0], q[1]) + h(q[1])
        return ops
    if name in ("p", "rz"):
        return s(q[0], js[0])
    if name == "rx":
        return rx(q[0], js[0])
    if name == "ry":
        return ry(q[0], js[0])
    if name == "rzz":
        return cx(q[0], q[1]) + s(q[1], js[0]) + cx(q[0], q[1])
    if name == "r":
        return s(q[0], -js[1]) + rx(q[0], js[0]) + s(q[0], js[1])
    if name == "u":
        return s(q[0], js[2]) + ry(q[0], js[0]) + s(q[0], js[1])
    raise _outside(gate)  # t, tdg


_PAIRS = {"s": "sdg", "sdg": "s", "t": "tdg", "tdg": "t", "sx": "sxdg", "sxdg": "sx"}


def inverse(gate: Gate) -> list:
    """20.4: the gates that invert `gate`, in order, under the same controls."""

    def make(name, targets, angles=()):
        return Gate(name, targets, gate.cmask, gate.cval, tuple(angles), (None,) * len(angles))

    name = gate.name
    if name == "gphase" and not gate.cmask:
        return []  # 20.4: nothing, as the gate itself (20.2), whatever its angle
    if gate.rads:
        raise _outside(gate)
    neg = [(-m, k) for m, k in gate.angles]
    if name in ("x", "y", "z", "h", "swap"):
        return [make(name, gate.targets)]
    if name in _PAIRS:
        return [make(_PAIRS[name], gate.targets)]
    if name == "iswap":
        return [make(name, gate.targets), make("z", gate.targets[:1]), make("z", gate.targets[1:])]
    if name == "r":  # r(-t, f)
        return [make(name, gate.targets, (neg[0], gate.angles[1]))]
    if name == "u":  # u(-t, -l, -f)
        return [make(name, gate.targets, (neg[0], neg[2], neg[1]))]
    return [make(name, gate.targets, neg)]  # p, rz, rx, ry, rzz, a controlled gphase


def _on_wires(gate: Gate, wires: list) -> Gate:
    """The gate with wire j renamed to wires[j]."""
    cmask = cval = 0
    for c in range(gate.cmask.bit_length()):
        if (gate.cmask >> c) & 1:
            cmask |= 1 << wires[c]
            cval |= ((gate.cval >> c) & 1) << wires[c]
    return Gate(gate.name, tuple(wires[t] for t in gate.targets), cmask, cval, gate.angles, gate.floats, gate.rads)


class Tableau:
    def __init__(self, n: int):
        self.n = n
        self.X = [1 << q for q in range(n)]  # 20.1: X_q = (e_q, 0, 0)
        self.Z = [1 << (n + q) for q in range(n)]  # Z_q = (0, e_q, 0)
        self.s0 = self.s1 = 0

    def key(self) -> tuple:
        return self.X, self.Z, self.s0, self.s1

    def copy(self) -> "Tableau":
        other = Tableau.__new__(Tableau)
        other.n, other.X, other.Z, other.s0, other.s1 = self.n, list(self.X), list(self.Z), self.s0, self.s1
        return other

    def _add(self, rows: int, value: int = 1) -> None:
        """s += value (mod 4) on the rows of the mask."""
        if value & 1:
            self.s1 ^= self.s0 & rows
            self.s0 ^= rows
        if value & 2:
            self.s1 ^= rows

    def apply(self, ops: list) -> None:
        """20.1, the table of primitives, each applied to all 2n Paulis."""
        X, Z = self.X, self.Z
        for op in ops:
            q = op[1]
            if op[0] == "h":  # s += 2 x_q z_q; exchange x_q and z_q
                self.s1 ^= X[q] & Z[q]
                X[q], Z[q] = Z[q], X[q]
            elif op[0] == "s":  # s += x_q; z_q += x_q
                self._add(X[q])
                Z[q] ^= X[q]
            else:  # CX(c, t): x_t += x_c; z_c += z_t
                t = op[2]
                X[t] ^= X[q]
                Z[q] ^= Z[t]

    def run(self, gates) -> None:
        for gate in gates:
            self.apply(primitives(gate))

    def select(self, q: int, b: int) -> int | None:
        """20.3, SELECT(q, b): measure Z_q and keep outcome b.  Returns the probability as an exponent:
        0 for probability 1, 1 for 1/2, None for 0."""
        n, X, Z = self.n, self.X, self.Z
        stab = X[q] >> n  # the g_p with x_q = 1
        if stab:
            p = (stab & -stab).bit_length() - 1
            row = n + p
            rows = X[q] & ~(1 << row)  # every other Pauli with x_q = 1: replace it by g_p times it
            # (x, z, s)(x', z', s') = (x + x', z + z', s + s' + 2 z.x'), with (x, z, s) = g_p.
            parity = 0
            for c in range(n):
                if (Z[c] >> row) & 1:
                    parity ^= X[c] & rows  # z.x', from x' before it changes
                    Z[c] ^= rows
                if (X[c] >> row) & 1:
                    X[c] ^= rows
            self._add(rows, ((self.s0 >> row) & 1) | (((self.s1 >> row) & 1) << 1))
            self.s1 ^= parity
            # d_p = g_p, then g_p = (0, e_q, 2b).
            keep = ~((1 << p) | (1 << row))
            for c in range(n):
                X[c] = (X[c] & keep) | (((X[c] >> row) & 1) << p)
                Z[c] = (Z[c] & keep) | (((Z[c] >> row) & 1) << p)
            Z[q] |= 1 << row
            self.s0 = (self.s0 & keep) | (((self.s0 >> row) & 1) << p)
            self.s1 = (self.s1 & keep) | (((self.s1 >> row) & 1) << p) | (b << row)
            return 1
        # Z_q or -Z_q is in the group: the product of the g_i over the i with (d_i) x_q = 1, in
        # increasing i, is (0, e_q, s).  Its s is the sum of the s_i plus 2 * (the number of pairs
        # i < i' with z_i and x_i' both 1 on some qubit), by the product rule.
        chosen = X[q] & ((1 << n) - 1)
        total = (self.s0 >> n & chosen).bit_count() + 2 * (self.s1 >> n & chosen).bit_count()
        for c in range(n):
            xs, zs = X[c] >> n & chosen, Z[c] >> n & chosen
            if xs.bit_count() & 1 or (zs.bit_count() & 1) != (c == q):
                raise ArithmeticError("the tableau is not that of a stabilizer state")
            if xs and zs:
                below, shift = zs, 1  # bit i' of `below`: parity of the z_i with i < i'
                while shift < n:
                    below ^= below << shift
                    shift <<= 1
                total += 2 * ((below << 1) & xs).bit_count()
        if total & 1:
            raise ArithmeticError("the tableau is not that of a stabilizer state")
        return 0 if total % 4 == 2 * b else None


def _words(n: int) -> int:
    return 2 * n // 64 + 1  # L(2n)


def _b(gates: int, n: int) -> int:
    """Section 23: B(g, n) = (16 g + 4 n) L(2n)."""
    return (16 * gates + 4 * n) * _words(n)


def _check_form(*circuits: Circuit) -> None:
    for circuit in circuits:
        for gate in circuit.gates:
            primitives(gate)


def _empty(evidence) -> None:
    check_members(evidence, "evidence", ("type",))


# -- 20.5 state ----------------------------------------------------------------


def verify_state(sc: StateClaim, evidence, ctx: Context, report: dict) -> bool:
    _empty(evidence)
    if sc.with_phase:
        raise malformed("stabilizer-tableau: a state claim needs up_to_global_phase true")
    circuit, n, qubits, tau = sc.circuit, sc.n, sc.qubits, sc.tau
    width, k = circuit.num_qubits, sc.k
    _check_form(circuit, *([sc.target] if sc.target is not None else []))
    entries = sc.entries[1] if sc.entries is not None else []
    # Section 23: W = B(g(circuit) + 2 g(target), n_w) + sel * 4 n_w L(2 n_w), charged before the work
    # (Pq of a probabilities target was charged when it was read).
    selects = (width - n) + (k if sc.target is not None else k * len(entries))
    target_gates = len(sc.target.gates) if sc.target is not None else 0
    ctx.charge(_b(len(circuit.gates) + 2 * target_gates, width) + selects * 4 * width * _words(width))

    # 1. The tableau of the circuit, continued with the inverse of the target on the compared qubits.
    tab = Tableau(width)
    tab.run(circuit.gates)
    if sc.target is not None:
        for gate in reversed(sc.target.gates):
            tab.run(_on_wires(g, qubits) for g in inverse(gate))

    def select_all(state: Tableau, pairs) -> int | None:
        halves = 0
        for q, b in pairs:
            step = state.select(q, b)
            if step is None:
                return None  # probability 0: stop
            halves += step
        return halves

    def probability(halves) -> Fraction:
        return Fraction(0) if halves is None else Fraction(1, 1 << halves)

    # 2. W = prod SELECT(q, 0) over the ancilla wires; leak2 = 1 - W.
    w_halves = select_all(tab, [(q, 0) for q in range(n, width)])
    W = probability(w_halves)
    leak_ok = 1 - W <= tau * tau
    if sc.target is not None:
        # 3. G = W * prod_j SELECT(qubits[j], 0): |<t|a>|^2 for k = n, Fs for k < n; T = 1.
        G = W * probability(select_all(tab, [(q, 0) for q in qubits])) if W else W
        if k == n:
            case_pass = W - tau * tau <= G
            case_fail = not case_pass
        else:
            case_pass = W == 1 and 1 - tau * tau <= G
            case_fail = W == 1 and G < 1 - tau
    else:
        # 4. sum_y |p_y - q_y| = sum over the listed y of |p_y - q_y| + (W - sum of the listed p_y).
        common = sc.entries[0]
        total, listed = Fraction(0), Fraction(0)
        for y, numerator in entries:
            p_y = W * probability(select_all(tab.copy(), [(q, (y >> j) & 1) for j, q in enumerate(qubits)])) if W else W
            total += abs(p_y - Fraction(numerator, common))
            listed += p_y
        case_pass = total + (W - listed) <= 2 * tau
        case_fail = not case_pass
    if sc.is_pass:
        return tau >= 0 and leak_ok and case_pass
    return (not leak_ok) or case_fail


# -- 20.6 equivalence ------------------------------------------------------------


def verify_equivalence(ec: EquivalenceClaim, evidence, ctx: Context, report: dict) -> bool:
    _empty(evidence)
    if ec.is_pass and not ec.measured and ec.with_phase:
        raise malformed("stabilizer-tableau cannot prove a pass with the global phase included")
    a, b, n, tau = ec.a, ec.b, ec.a.num_qubits, ec.tau
    _check_form(a, b)
    ctx.charge(_b(2 * len(a.gates), n) + _b(2 * len(b.gates), n))  # section 23
    if ec.measured:
        # Pass: tau >= 0, and in the tableau of "inverse of a, then b" every U Z_q U^dagger is (0, e_q, 0).
        tab = Tableau(n)
        for gate in reversed(a.gates):
            tab.run(inverse(gate))
        tab.run(b.gates)
        diagonal = not (tab.s0 >> n or tab.s1 >> n) and all(
            tab.X[q] >> n == 0 and tab.Z[q] >> n == 1 << q for q in range(n))  # fmt: skip
        return tau >= 0 and diagonal
    tab_a, tab_b = Tableau(n), Tableau(n)
    tab_a.run(a.gates)
    tab_b.run(b.gates)
    equal = tab_a.key() == tab_b.key()
    if ec.is_pass:
        return tau >= 0 and equal
    # Fail: the tableaux differ, tau^2 < 2 and (2 - tau^2)^2 > 2, i.e. tau < sqrt(2 - sqrt(2)).
    tau2 = tau * tau
    return not equal and tau2 < 2 and (2 - tau2) ** 2 > 2
