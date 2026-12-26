"""Claims and their verification (spec sections 8 and 9).

`verify` returns True iff the test for the claimed verdict holds.  All
decisions are equalities of integer vectors or `Cyc.sign` calls.
"""

from __future__ import annotations

from fractions import Fraction
from math import lcm

from .errors import Limits, Unsupported, malformed
from .gates import Circuit, check_members, simulate
from .num import approx, integer, rational, small_int
from .ring import Cyc, sp_add, sp_dense, vadd, vconj, vmono, vmul, vnorm2, zeta

EVIDENCE_MEMBERS = {  # section 8
    "recompute": (),
    "phase": ("power",),
    "row_phases": ("powers",),
    "witness": ("x", "y", "s"),
}


class Context:
    """What verification needs: circuits, ring order, shift bounds, limits."""

    def __init__(self, circuits: dict, N: int, deltas: dict, limits: Limits):
        self.circuits = circuits
        self.N = N
        self.d = N // 2
        self.deltas = deltas
        self.limits = limits
        self.work = 0

    def need(self, n: int, columns_log2: int, what: str) -> None:
        """Section 11 simulation limits on the n wires of a simulated circuit: n <= 14, 2^n d <= 2^22 and
        2^n d^2 <= 2^26 for a state (columns_log2 = 0); n <= 7, 4^n d and 4^n d^2 for a unitary (= n)."""
        bits = n + columns_log2  # n <= 64, so 1 << bits is harmless
        lim = self.limits
        cap = lim.max_unitary_qubits if columns_log2 else lim.max_state_qubits
        if n > cap or (self.d << bits) > lim.max_coefficients or (self.d * self.d << bits) > lim.max_ring_work:
            raise Unsupported("resource_limit", f"{what} exceeds the simulation limits")

    def charge(self, operations: int) -> None:
        """Section 11, total work W: refuse before doing more than the budget.  The charges of a
        complete check add up to W exactly (each S before its simulation, P while reading entries, V after
        reading a target vector)."""
        self.work += operations
        if self.work > self.limits.work_budget:
            raise Unsupported("resource_limit", "work budget exceeded")

    def run(self, circuit: Circuit, start: dict) -> tuple[int, list]:
        """One exact simulation, charged S = (gates + 1) * 2^n * d * 4 before it starts."""
        self.charge((len(circuit.gates) + 1) * (self.d << circuit.num_qubits) * 4)
        return simulate(circuit, self.N, start)

    def unit(self) -> list:
        return [1] + [0] * (self.d - 1)


def _string(value, what: str, allowed: tuple | None = None) -> str:
    if not isinstance(value, str) or (allowed is not None and value not in allowed):
        raise malformed(f"{what} must be " + (f"one of {allowed}" if allowed else "a string"))
    return value


def _boolean(value, what: str) -> bool:
    if value is not True and value is not False:
        raise malformed(f"{what} must be true or false")
    return value


def _circuit(ctx: Context, name, what: str) -> Circuit:
    if not isinstance(name, str) or name not in ctx.circuits:
        raise malformed(f"{what} does not name a circuit of the certificate")
    return ctx.circuits[name]


def _refer_once(ctx: Context, names: list) -> None:
    """Section 2: every circuit is referred to by the claim, each at most once."""
    if len(set(names)) != len(names) or set(names) != set(ctx.circuits):
        raise malformed("the claim must refer to every circuit exactly once")


def _norm2_sum(vectors, d: int) -> list:
    total = [0] * d
    for vec in vectors:
        if vec is not None:
            total = vadd(total, vnorm2(vec))
    return total


def parse_evidence(evidence) -> str:
    if not isinstance(evidence, dict) or not isinstance(evidence.get("type"), str):
        raise malformed("evidence must be an object with a string member 'type'")
    kind = evidence["type"]
    if kind not in EVIDENCE_MEMBERS:
        raise Unsupported("evidence_type", f"unknown evidence type {kind[:40]!r}")
    check_members(evidence, "evidence", ("type",) + EVIDENCE_MEMBERS[kind])
    return kind


def verify(claim, evidence, ctx: Context, report: dict) -> bool:
    if not isinstance(claim, dict) or not isinstance(claim.get("type"), str):
        raise malformed("claim must be an object with a string member 'type'")
    kind = claim["type"]
    if kind == "state":
        return _verify_state(claim, evidence, ctx, report)
    if kind == "equivalence":
        return _verify_equivalence(claim, evidence, ctx, report)
    raise Unsupported("claim_type", f"unknown claim type {kind[:40]!r}")


def _common(claim, report: dict) -> tuple[bool, str, Fraction]:
    """Members shared by all claims: verdict (True = pass), scope, atol."""
    is_pass = _string(claim["verdict"], "claim.verdict", ("pass", "fail")) == "pass"
    scope = _string(claim["scope"], "claim.scope", ("interpreted", "float"))
    atol = rational(claim["atol"], "claim.atol")
    if atol < 0:
        raise malformed("claim.atol must be >= 0")
    report.update(verdict=claim["verdict"], scope=scope, atol=approx(atol))
    return is_pass, scope, atol


def _threshold(is_pass: bool, scope: str, atol: Fraction, delta: Fraction, report: dict) -> Fraction:
    """Section 8: tau = atol (interpreted), atol -+ delta (float; pass / fail)."""
    tau = atol if scope == "interpreted" else (atol - delta if is_pass else atol + delta)
    report.update(delta=approx(delta), tau=approx(tau))
    return tau


# -- 8.1 state ----------------------------------------------------------------


def _ring_element(value, d: int, what: str) -> list | None:
    """Section 6 encoding [[j, c_j], ...] -> vector, or None for zero."""
    if not isinstance(value, list):
        raise malformed(f"{what} must be a list of terms")
    vec, previous = [0] * d, -1
    for term in value:
        if not isinstance(term, list) or len(term) != 2:
            raise malformed(f"{what}: a term is [j, c]")
        j = small_int(term[0], previous + 1, d - 1, f"{what} power")
        c = integer(term[1], f"{what} coefficient")
        if c == 0:
            raise malformed(f"{what}: zero coefficient")
        vec[j], previous = c, j
    return vec if value else None


def _ring_array(value, d: int, length: int, what: str) -> tuple[int, list]:
    check_members(value, what, ("exponent", "elements"))
    e = small_int(value["exponent"], 0, 2**20, f"{what}.exponent")
    elements = value["elements"]
    if not isinstance(elements, list) or len(elements) != length:
        raise malformed(f"{what}.elements must be a list of {length} ring elements")
    amps = [_ring_element(item, d, f"{what}.elements[{x}]") for x, item in enumerate(elements)]
    if e > 0 and not any(c & 1 for vec in amps if vec is not None for c in vec):
        raise malformed(f"{what}: not canonical (exponent > 0 but every coefficient is even)")
    return e, amps


def _probabilities(value, k: int, what: str, ctx: Context) -> tuple[int, dict]:
    """Probabilities target -> (D, {x: q_x * D}) over a common denominator D.

    Hostile entries could make D enormous; the long-integer work is charged to
    the budget (one operation per 64 bits handled).
    """
    if not isinstance(value, list):
        raise malformed(f"{what} must be a list")
    entries, previous, common = [], -1, 1
    for item in value:
        if not isinstance(item, list) or len(item) != 2:
            raise malformed(f"{what}: an entry is [x, Rational]")
        x = small_int(item[0], previous + 1, (1 << k) - 1, f"{what} outcome")
        q = rational(item[1], f"{what} probability")
        if not 0 <= q <= 1:
            raise malformed(f"{what}: probability outside [0, 1]")
        ctx.charge((common.bit_length() + q.denominator.bit_length()) // 64 + 1)
        common = lcm(common, q.denominator)
        entries.append((x, q))
        previous = x
    ctx.charge(len(entries) * (common.bit_length() // 64 + 1))
    numerators = {x: q.numerator * (common // q.denominator) for x, q in entries}
    if sum(numerators.values()) != common:
        raise malformed(f"{what}: probabilities do not sum to 1")
    return common, numerators


def _le_times_sqrt(L: Cyc, T: Cyc, S: Cyc) -> bool:
    """Section 7: decide L * sqrt(T) <= S for real L, S and T > 0."""
    sign_l, sign_s = L.sign(), S.sign()
    if sign_l <= 0:
        return sign_s >= 0 or (L * L * T - S * S).sign() >= 0
    return sign_s > 0 and (L * L * T - S * S).sign() <= 0


def _verify_state(claim, evidence, ctx: Context, report: dict) -> bool:
    check_members(claim, "claim", ("type", "verdict", "scope", "atol", "circuit",
                                   "logical_qubits", "qubits", "up_to_global_phase", "target"))  # fmt: skip
    if parse_evidence(evidence) != "recompute":
        raise malformed("a state claim takes evidence of type 'recompute'")
    is_pass, scope, atol = _common(claim, report)
    circuit = _circuit(ctx, claim["circuit"], "claim.circuit")
    n = small_int(claim["logical_qubits"], 0, circuit.num_qubits, "claim.logical_qubits")
    qubits = claim["qubits"]
    if not isinstance(qubits, list) or not qubits:
        raise malformed("claim.qubits must be a non-empty list")
    qubits = [small_int(q, 0, n - 1, "claim.qubits entry") for q in qubits]
    k = len(qubits)
    if len(set(qubits)) != k:
        raise malformed("claim.qubits: repeated qubit")
    with_phase = not _boolean(claim["up_to_global_phase"], "claim.up_to_global_phase")

    target = claim["target"]
    if not isinstance(target, dict) or not isinstance(target.get("kind"), str):
        raise malformed("claim.target must be an object with a string member 'kind'")
    kind = target["kind"]
    if kind not in ("vector", "circuit", "probabilities"):
        raise Unsupported("target_kind", f"unknown target kind {kind[:40]!r}")
    if with_phase and (kind == "probabilities" or k < n):
        raise malformed("up_to_global_phase must be true for probabilities and for a subset")

    d = ctx.d
    ctx.need(circuit.num_qubits, 0, "state simulation")  # bounds n and k before any 2^k allocation
    names, delta = [claim["circuit"]], ctx.deltas[claim["circuit"]]
    t_exp, t, probs = 0, None, None
    target_ok = True
    if kind == "vector":
        check_members(target, "claim.target", ("kind", "amplitudes"))
        t_exp, t = _ring_array(target["amplitudes"], d, 1 << k, "claim.target.amplitudes")
        if all(vec is None for vec in t):
            raise malformed("claim.target: the zero vector is not a target")
        # Section 11, V: the coefficients of a target vector can be long integers, and the norms and
        # overlaps below multiply d^2 pairs of them per amplitude.  Charged before that work is done.
        largest = max(abs(c) for vec in t if vec is not None for c in vec)
        words = largest.bit_length() // 64 + 1
        ctx.charge((d * d << n) * (words * words - 1))
    elif kind == "circuit":
        check_members(target, "claim.target", ("kind", "circuit", "logical_qubits"))
        t_circuit = _circuit(ctx, target["circuit"], "claim.target.circuit")
        if small_int(target["logical_qubits"], 1, 64, "claim.target.logical_qubits") != k:
            raise malformed("claim.target.logical_qubits must equal the number of compared qubits")
        if t_circuit.num_qubits < k:
            raise malformed("claim.target: the target circuit has fewer wires than compared qubits")
        names.append(target["circuit"])
        delta += 2 * ctx.deltas[target["circuit"]]  # section 9
        _refer_once(ctx, names)
        ctx.need(t_circuit.num_qubits, 0, "target simulation")
        t_exp, full = ctx.run(t_circuit, {0: ctx.unit()})
        t = full[: 1 << k]
        # A target ancilla not in |0>: neither test holds (read strictly: for either verdict).
        target_ok = all(vec is None for vec in full[1 << k :])
    else:
        check_members(target, "claim.target", ("kind", "entries"))
        probs = _probabilities(target["entries"], k, "claim.target.entries", ctx)
    _refer_once(ctx, names)

    tau = _threshold(is_pass, scope, atol, delta, report)
    report["claim"] = (
        f"state ({claim['verdict']}): circuit '{claim['circuit']}' prepares the {kind} target on qubits "
        f"{qubits} of {n} logical qubit(s) within atol"
        + ("" if not with_phase else ", global phase included")
    )
    tau2 = tau * tau

    e, psi = ctx.run(circuit, {0: ctx.unit()})
    logical = 1 << n
    scale = 1 << (2 * e)
    leak2 = Cyc(_norm2_sum(psi[logical:], d), scale)
    W = Cyc(_norm2_sum(psi[:logical], d), scale)
    leak_ok = (leak2 - tau2).sign() <= 0

    def spell(x: int) -> int:  # y: bit j of y is qubit qubits[j] of x
        return sum(((x >> q) & 1) << j for j, q in enumerate(qubits))

    qmask = sum(1 << q for q in qubits)
    if probs is not None:
        # Total variation: sum_y |p_y - q_y| <= 2 tau, p_y = sum_r |a[y, r]|^2.
        # Everything over the denominator scale * common, each sign decided exactly.
        common, numerators = probs
        ctx.charge((d << k) * (common.bit_length() // 64 + 1))
        p = [[0] * d for _ in range(1 << k)]
        for x in range(logical):
            if psi[x] is not None:
                y = spell(x)
                p[y] = vadd(p[y], vnorm2(psi[x]))
        absolute = [0] * d
        for y, p_y in enumerate(p):
            diff = [c * common for c in p_y]
            diff[0] -= numerators.get(y, 0) * scale
            sign = Cyc(diff).sign()
            absolute = [a + sign * c for a, c in zip(absolute, diff)]
        total = Cyc(absolute, scale * common)
        case_pass = (total - 2 * tau).sign() <= 0
        case_fail = not case_pass
    else:
        if not target_ok:
            return False
        T = Cyc(_norm2_sum(t, d), 1 << (2 * t_exp))
        # overlaps[r] = sum_y conj(t_y) a[y, r]; for k = n there is only r = 0.
        overlaps: dict = {}
        for x in range(logical):
            t_y = t[spell(x)]
            if psi[x] is not None and t_y is not None:
                r = x & ~qmask
                term = vmul(vconj(t_y), psi[x])
                overlaps[r] = vadd(overlaps[r], term) if r in overlaps else term
        Fs = Cyc(_norm2_sum(overlaps.values(), d), 1 << (2 * (e + t_exp)))
        if k < n:  # reduced state: 1 - F <= D <= sqrt(1 - F), F = Fs / T, needs W = 1
            w_is_one = (W - 1).is_zero()
            case_pass = w_is_one and ((1 - tau2) * T - Fs).sign() <= 0
            case_fail = w_is_one and (Fs - (1 - tau) * T).sign() < 0
        elif not with_phase:  # (W - tau^2) T <= |<t|a>|^2
            case_pass = ((W - tau2) * T - Fs).sign() <= 0
            case_fail = not case_pass
        else:  # (W + 1 - tau^2) sqrt(T) <= 2 Re <t|a>
            ov = Cyc(overlaps.get(0, [0] * d), 1 << (e + t_exp))
            case_pass = _le_times_sqrt(W + 1 - tau2, T, ov + ov.conj())
            case_fail = not case_pass
    if is_pass:
        return tau >= 0 and leak_ok and case_pass
    return (not leak_ok) or case_fail


# -- 8.2 equivalence ------------------------------------------------------------


def _same(vec_a, vec_b, power: int) -> bool:
    """vec_b == zeta^power * vec_a for amplitudes (None is zero)."""
    if vec_a is None or vec_b is None:
        return vec_a is None and vec_b is None
    return vec_b == vmono(vec_a, power)


def _verify_equivalence(claim, evidence, ctx: Context, report: dict) -> bool:
    check_members(claim, "claim", ("type", "verdict", "scope", "atol", "a", "b",
                                   "compare", "up_to_global_phase"))  # fmt: skip
    ev_kind = parse_evidence(evidence)
    is_pass, scope, atol = _common(claim, report)
    circ_a = _circuit(ctx, claim["a"], "claim.a")
    circ_b = _circuit(ctx, claim["b"], "claim.b")
    _refer_once(ctx, [claim["a"], claim["b"]])
    n = circ_a.num_qubits
    if circ_b.num_qubits != n:
        raise malformed("equivalence: the circuits differ in width")
    compare = _string(claim["compare"], "claim.compare", ("unitary", "measured"))
    with_phase = not _boolean(claim["up_to_global_phase"], "claim.up_to_global_phase")
    if not is_pass and compare == "measured":
        raise malformed("a 'measured' failure has no certificate form in version 1")
    wanted = "witness" if not is_pass else ("phase" if compare == "unitary" else "row_phases")
    if ev_kind != wanted:
        raise malformed(f"this claim takes evidence of type {wanted!r}")

    N, d = ctx.N, ctx.d
    ctx.need(n, n if is_pass else 0, "unitary" if is_pass else "state simulation")
    size = 1 << n
    if ev_kind == "phase":
        powers = [small_int(evidence["power"], 0, N - 1, "evidence.power")] * size
    elif ev_kind == "row_phases":
        powers = evidence["powers"]
        if not isinstance(powers, list) or len(powers) != size:
            raise malformed(f"evidence.powers must list {size} powers")
        powers = [small_int(j, 0, N - 1, "evidence.powers entry") for j in powers]
    else:
        x = small_int(evidence["x"], 0, size - 1, "evidence.x")
        y = small_int(evidence["y"], x, size - 1, "evidence.y")
        s = small_int(evidence["s"], 0, 3 if x != y else 0, "evidence.s")

    tau = _threshold(is_pass, scope, atol, ctx.deltas[claim["a"]] + ctx.deltas[claim["b"]], report)
    report["claim"] = (
        f"equivalence ({claim['verdict']}): circuits '{claim['a']}' and '{claim['b']}' implement the same "
        f"unitary within atol ({compare}" + ("" if not with_phase else ", global phase included") + ")"
    )
    tau2 = tau * tau

    if not is_pass:
        # Witness w = |x>, or (|x> + i^s |y>)/sqrt(2); v = <U_a w | U_b w>.
        start = {x: ctx.unit()}
        if x != y:
            start[y] = sp_dense(zeta(s * N // 4, N), d)
        e_a, psi_a = ctx.run(circ_a, start)
        e_b, psi_b = ctx.run(circ_b, start)
        overlap = [0] * d
        for vec_a, vec_b in zip(psi_a, psi_b):
            if vec_a is not None and vec_b is not None:
                overlap = vadd(overlap, vmul(vconj(vec_a), vec_b))
        v = Cyc(overlap, (1 if x == y else 2) << (e_a + e_b))
        if with_phase:  # ||U_b - U_a|| >= sqrt(2 - 2 Re v) > tau
            return (2 - (v + v.conj()) - tau2).sign() > 0
        # min_t ||U_b - e^(it) U_a|| >= sqrt(2 - 2|v|) > tau
        bound = (1 - tau2 / 2) ** 2
        return tau2 < 2 and (v * v.conj() - bound).sign() < 0

    if tau < 0:
        return False
    # Column by column: U_b |x> = D U_a |x> with D = diag(zeta^powers[y]).
    # Final states are canonical, so equal states have equal exponents.
    for column in range(size):
        e_a, psi_a = ctx.run(circ_a, {column: ctx.unit()})
        e_b, psi_b = ctx.run(circ_b, {column: ctx.unit()})
        if e_a != e_b or not all(_same(psi_a[y], psi_b[y], powers[y]) for y in range(size)):
            return False
    if compare == "unitary" and with_phase:  # |zeta^j - 1| <= tau: 2 - zeta^j - zeta^-j <= tau^2
        j = powers[0]
        gap = Cyc(sp_dense(sp_add({0: 2}, zeta(j, N, -1), zeta(-j, N, -1)), d))
        return (gap - tau2).sign() <= 0
    return True
