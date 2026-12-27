"""The claims of section 8 as the 1.1 evidence types read them (spec sections 16.2 and 17).

The claims, their members, distances and tests are those of section 8.  Section 16.2 makes two rules
stricter for 1.1 evidence: a target circuit has exactly one wire per compared qubit, and there is no
`vector` target.  Verification returns True (the test for the claimed verdict is proven), False
(refuted, or it does not hold) or None (an approximate test decided neither, section 17).
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import lcm

from .claims import Context, _boolean, _circuit, _common, _refer_once, _string, _threshold
from .errors import Unsupported, malformed
from .gates import Circuit, check_members
from .num import integer, rational, small_int


@dataclass(frozen=True)
class StateClaim:
    is_pass: bool
    tau: Fraction
    circuit: Circuit
    n: int  # logical qubits; wires n .. num_qubits - 1 are ancillas
    qubits: list  # the k compared qubits
    with_phase: bool  # up_to_global_phase is false
    target: Circuit | None  # a target circuit of exactly k wires, or
    entries: tuple | None  # probabilities: (D, [(x, numerator of q_x over D), ...])

    @property
    def k(self) -> int:
        return len(self.qubits)


@dataclass(frozen=True)
class EquivalenceClaim:
    is_pass: bool
    tau: Fraction
    a: Circuit
    b: Circuit
    measured: bool  # compare is "measured"
    with_phase: bool


def _probabilities(value, k: int, ctx: Context) -> tuple[int, list]:
    """Section 8.1 with the outcomes as Integers (16.2): x strictly increasing, 0 <= x < 2^k,
    0 <= q_x <= 1, summing to exactly 1.  Returns (D, [(x, q_x D)]).  The long-integer work is charged
    as Pq of section 23: sum_i (floor((bits(D_(i-1)) + bits(b_i)) / 64) + 1) + 2 m L(bits(D))."""
    what = "claim.target.entries"
    if not isinstance(value, list):
        raise malformed(f"{what} must be a list")
    entries, previous, common = [], -1, 1
    for item in value:
        if not isinstance(item, list) or len(item) != 2:
            raise malformed(f"{what}: an entry is [x, Rational]")
        x = integer(item[0], f"{what} outcome")
        q = rational(item[1], f"{what} probability")
        if not previous < x < 1 << k:
            raise malformed(f"{what}: outcomes must be strictly increasing and below 2^k")
        if not 0 <= q <= 1:
            raise malformed(f"{what}: probability outside [0, 1]")
        ctx.charge((common.bit_length() + q.denominator.bit_length()) // 64 + 1)
        common = lcm(common, q.denominator)
        entries.append((x, q))
        previous = x
    ctx.charge(2 * len(entries) * (common.bit_length() // 64 + 1))
    numerators = [(x, q.numerator * (common // q.denominator)) for x, q in entries]
    if sum(num for _, num in numerators) != common:
        raise malformed(f"{what}: probabilities do not sum to 1")
    return common, numerators


def parse_state(claim, ctx: Context, report: dict) -> StateClaim:
    check_members(claim, "claim", ("type", "verdict", "scope", "atol", "circuit",
                                   "logical_qubits", "qubits", "up_to_global_phase", "target"))  # fmt: skip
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
    if kind == "vector":  # 16.2
        raise malformed("a vector target is not available with evidence of version 1.1")
    if with_phase and (kind == "probabilities" or k < n):
        raise malformed("up_to_global_phase must be true for probabilities and for a subset")

    names, delta = [claim["circuit"]], ctx.deltas[claim["circuit"]]
    t_circuit = entries = None
    if kind == "circuit":
        check_members(target, "claim.target", ("kind", "circuit", "logical_qubits"))
        t_circuit = _circuit(ctx, target["circuit"], "claim.target.circuit")
        # 16.2: logical_qubits = k = num_qubits of the target.
        if small_int(target["logical_qubits"], 1, 16384, "claim.target.logical_qubits") != k:
            raise malformed("claim.target.logical_qubits must equal the number of compared qubits")
        if t_circuit.num_qubits != k:
            raise malformed("claim.target: the target circuit must have one wire per compared qubit")
        names.append(target["circuit"])
        delta += 2 * ctx.deltas[target["circuit"]]  # section 9
    else:
        check_members(target, "claim.target", ("kind", "entries"))
    _refer_once(ctx, names)
    if kind == "probabilities":
        entries = _probabilities(target["entries"], k, ctx)
    tau = _threshold(is_pass, scope, atol, delta, report)
    shown = qubits if k <= 16 else f"{qubits[:8]} ... ({k} qubits)"
    report["claim"] = (
        f"state ({claim['verdict']}): circuit '{claim['circuit']}' prepares the {kind} target on qubits "
        f"{shown} of {n} logical qubit(s) within atol" + ("" if not with_phase else ", global phase included")
    )
    return StateClaim(is_pass, tau, circuit, n, qubits, with_phase, t_circuit, entries)


def parse_equivalence(claim, ctx: Context, report: dict) -> EquivalenceClaim:
    check_members(claim, "claim", ("type", "verdict", "scope", "atol", "a", "b",
                                   "compare", "up_to_global_phase"))  # fmt: skip
    is_pass, scope, atol = _common(claim, report)
    circ_a = _circuit(ctx, claim["a"], "claim.a")
    circ_b = _circuit(ctx, claim["b"], "claim.b")
    _refer_once(ctx, [claim["a"], claim["b"]])
    if circ_b.num_qubits != circ_a.num_qubits:
        raise malformed("equivalence: the circuits differ in width")
    compare = _string(claim["compare"], "claim.compare", ("unitary", "measured"))
    with_phase = not _boolean(claim["up_to_global_phase"], "claim.up_to_global_phase")
    if not is_pass and compare == "measured":
        raise malformed("a 'measured' failure has no certificate form in version 1")
    tau = _threshold(is_pass, scope, atol, ctx.deltas[claim["a"]] + ctx.deltas[claim["b"]], report)
    report["claim"] = (
        f"equivalence ({claim['verdict']}): circuits '{claim['a']}' and '{claim['b']}' implement the same "
        f"unitary within atol ({compare}" + ("" if not with_phase else ", global phase included") + ")"
    )
    return EquivalenceClaim(is_pass, tau, circ_a, circ_b, compare == "measured", with_phase)


def le_times_sqrt(L: Fraction, T: Fraction, S: Fraction) -> bool:
    """Section 7 for rationals: decide L * sqrt(T) <= S, T > 0."""
    if L <= 0:
        return S >= 0 or L * L * T >= S * S
    return S > 0 and L * L * T <= S * S
