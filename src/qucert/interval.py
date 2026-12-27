"""Evidence `interval` (spec section 18): decide a claim from a fixed-point simulation only when the
answer is further from the threshold than the proven error bound.

Every quantity is computed from the fixed-point vectors in exact rational arithmetic; the three
outcomes are those of section 17 (True proven, False refuted, None undecided).
"""

from __future__ import annotations

from fractions import Fraction

from .claims import Context
from .claims11 import EquivalenceClaim, StateClaim, le_times_sqrt
from .errors import Unsupported, malformed
from .fixed import elementary_count, eps, simulate
from .gates import Circuit, check_members
from .num import approx, integer, small_int


def _precision(evidence, ctx: Context, report: dict) -> int:
    check_members(evidence, "evidence", ("type", "precision"), ("phase", "witness"))
    p = small_int(evidence["precision"], 64, 2**53, "evidence.precision")
    if p > ctx.limits.max_precision:  # section 23
        raise Unsupported("resource_limit", "evidence.precision exceeds the limit")
    report["precision"] = p
    return p


def _width(ctx: Context, circuit: Circuit, unitary: bool) -> None:
    """Section 23: a state simulation has n <= 16 wires, a unitary n <= 8."""
    cap = ctx.limits.max_interval_unitary_qubits if unitary else ctx.limits.max_interval_state_qubits
    if circuit.num_qubits > cap:
        raise Unsupported("resource_limit", "interval simulation exceeds the width limit")


def _eps(circuit: Circuit, p: int) -> Fraction:
    e = eps(circuit, p)
    if e > Fraction(1, 4):  # 18.3
        raise malformed("evidence.precision is too low for a circuit (eps > 1/4)")
    return e


def _run(ctx: Context, circuit: Circuit, p: int, start: dict, columns: int = 1) -> tuple[list, list]:
    """One fixed-point simulation, charged I(c) = (G_e + 1) 2^n 8 L(p)^2 before it starts (23)."""
    words = p // 64 + 1
    ctx.charge((elementary_count(circuit) + 1) * (8 * words * words << circuit.num_qubits))
    return simulate(circuit, p, start)


def _decide(is_pass: bool, pass_proven: bool, fail_proven: bool):
    if pass_proven and fail_proven:
        raise ArithmeticError("both the pass test and the fail test were proven")
    proven, refuted = (pass_proven, fail_proven) if is_pass else (fail_proven, pass_proven)
    return True if proven else (False if refuted else None)


# -- 18.4 state ----------------------------------------------------------------


def verify_state(sc: StateClaim, evidence, ctx: Context, report: dict):
    p = _precision(evidence, ctx, report)
    if "phase" in evidence or "witness" in evidence:
        raise malformed("evidence.phase and evidence.witness belong to equivalence claims")
    circuit, n, k, qubits = sc.circuit, sc.n, sc.k, sc.qubits
    if k < n and n != circuit.num_qubits:  # 18.4: a reduced state needs a state without ancillas
        raise malformed("interval: a reduced state needs logical_qubits = num_qubits")
    _width(ctx, circuit, False)
    e_c = _eps(circuit, p)
    e_t = Fraction(0)
    if sc.target is not None:
        _width(ctx, sc.target, False)
        e_t = _eps(sc.target, p)
    e = 2 * e_c + 4 * e_t
    report["error_bound"] = approx(e)
    one = 1 << p
    unit2 = Fraction(1, one * one)  # 4^-p

    re, im = _run(ctx, circuit, p, {0: (one, 0)})
    logical = 1 << n
    leak2 = sum(x * x + y * y for x, y in zip(re[logical:], im[logical:])) * unit2
    W = sum(x * x + y * y for x, y in zip(re[:logical], im[:logical])) * unit2

    def spell(x: int) -> int:  # y: bit j of y is qubit qubits[j] of x
        return sum(((x >> q) & 1) << j for j, q in enumerate(qubits))

    if sc.target is None:
        # Total variation: sum_y |p_y - q_y| over all 2^k outcomes, p_y = sum_r |a[y, r]|^2.
        common, numerators = sc.entries
        ctx.charge((common.bit_length() // 64 + 1) << k)  # section 23: 2^k L(bits(D))
        prob = [0] * (1 << k)  # units of 4^-p
        for x in range(logical):
            prob[spell(x)] += re[x] * re[x] + im[x] * im[x]
        listed = dict(numerators)
        total = Fraction(sum(abs(p_y * common - (listed.get(y, 0) << (2 * p))) for y, p_y in enumerate(prob)),
                         common << (2 * p))  # fmt: skip

        def case_pass(theta):
            return total <= 2 * theta

        def case_fail(theta):
            return not case_pass(theta)
    else:
        t_re, t_im = _run(ctx, sc.target, p, {0: (one, 0)})
        T = sum(x * x + y * y for x, y in zip(t_re, t_im)) * unit2
        if T == 0:
            raise ArithmeticError("the fixed-point target is zero")
        # overlaps[r] = sum_y conj(t_y) a[y, r], units of 4^-p; for k = n there is only r = 0.
        qmask = sum(1 << q for q in qubits)
        overlaps: dict = {}
        for x in range(logical):
            y = spell(x)
            a, b, c, d = t_re[y], -t_im[y], re[x], im[x]
            o_re, o_im = overlaps.get(x & ~qmask, (0, 0))
            overlaps[x & ~qmask] = (o_re + a * c - b * d, o_im + a * d + b * c)
        Fs = sum(x * x + y * y for x, y in overlaps.values()) * unit2 * unit2
        if k < n:

            def case_pass(theta):
                return (W - theta * theta) * T <= Fs

            def case_fail(theta):
                return Fs < (1 - theta - e) * T

        elif not sc.with_phase:

            def case_pass(theta):
                return (W - theta * theta) * T <= Fs

            def case_fail(theta):
                return not case_pass(theta)

        else:
            twice_real = 2 * overlaps[0][0] * unit2

            def case_pass(theta):
                return le_times_sqrt(W + 1 - theta * theta, T, twice_real)

            def case_fail(theta):
                return not case_pass(theta)

    low, high = sc.tau - e, sc.tau + e
    pass_proven = low >= 0 and leak2 <= low * low and case_pass(low)
    fail_proven = high < 0 or leak2 > high * high or case_fail(high)
    return _decide(sc.is_pass, pass_proven, fail_proven)


# -- 18.5 equivalence ------------------------------------------------------------


def verify_equivalence(ec: EquivalenceClaim, evidence, ctx: Context, report: dict):
    p = _precision(evidence, ctx, report)
    if ec.measured:
        raise malformed("interval evidence needs compare 'unitary'")
    a, b, n, tau = ec.a, ec.b, ec.a.num_qubits, ec.tau
    needs_phase = ec.is_pass and not ec.with_phase
    if ("phase" in evidence) != needs_phase:
        raise malformed("evidence.phase is required for a pass up to a global phase, forbidden elsewhere")
    if ("witness" in evidence) != (not ec.is_pass):
        raise malformed("evidence.witness is required for a fail claim, forbidden for a pass claim")
    _width(ctx, a, ec.is_pass)
    one = 1 << p
    size = 1 << n

    if ec.is_pass:
        c_re, c_im = one, 0
        if needs_phase:
            phase = evidence["phase"]
            if not isinstance(phase, list) or len(phase) != 2:
                raise malformed("evidence.phase must be [re, im]")
            c_re, c_im = integer(phase[0], "evidence.phase"), integer(phase[1], "evidence.phase")
        kappa = Fraction(abs(c_re * c_re + c_im * c_im - one * one), one * one)
        e_a, e_b = _eps(a, p), _eps(b, p)
        e = (1 << ((n + 1) // 2)) * (2 * e_a + e_b)
        report["error_bound"] = approx(e)
        if kappa > 1:
            return False
        q_sum = 0  # Q in units of 2^-4p
        for x in range(size):
            a_re, a_im = _run(ctx, a, p, {x: (one, 0)})
            b_re, b_im = _run(ctx, b, p, {x: (one, 0)})
            for y in range(size):
                d_re = (b_re[y] << p) - (c_re * a_re[y] - c_im * a_im[y])
                d_im = (b_im[y] << p) - (c_re * a_im[y] + c_im * a_re[y])
                q_sum += d_re * d_re + d_im * d_im
        Q = Fraction(q_sum, 1 << (4 * p))
        low, high = tau - e - kappa, tau + e - kappa
        proven = low >= 0 and Q <= low * low
        refuted = high < 0 or Q > high * high
        return _decide(True, proven, refuted)

    witness = evidence["witness"]
    check_members(witness, "evidence.witness", ("x", "y", "s"))
    x = small_int(witness["x"], 0, size - 1, "evidence.witness.x")
    y = small_int(witness["y"], x, size - 1, "evidence.witness.y")
    s = small_int(witness["s"], 0, 3 if x != y else 0, "evidence.witness.s")
    e = 2 * (_eps(a, p) + _eps(b, p))
    report["error_bound"] = approx(e)
    start = {x: (one, 0)}
    if x != y:
        start[y] = ((one, 0), (0, one), (-one, 0), (0, -one))[s]  # i^s 2^p
    a_re, a_im = _run(ctx, a, p, start)
    b_re, b_im = _run(ctx, b, p, start)
    # v~ = <A~|B~> / (2 * 4^p), without the 2 when x = y.
    scale = Fraction(1, (1 if x == y else 2) << (2 * p))
    v_re = sum(ar * br + ai * bi for ar, ai, br, bi in zip(a_re, a_im, b_re, b_im)) * scale
    v_im = sum(ar * bi - ai * br for ar, ai, br, bi in zip(a_re, a_im, b_re, b_im)) * scale
    tau2 = tau * tau
    if not ec.with_phase:
        mod2 = v_re * v_re + v_im * v_im
        low, high = 1 - tau2 / 2 - e, 1 - tau2 / 2 + e
        proven = low > 0 and mod2 < low * low
        refuted = high <= 0 or mod2 >= high * high
    else:
        proven = 2 - 2 * (v_re + e) > tau2
        refuted = 2 - 2 * (v_re - e) <= tau2
    return _decide(False, refuted, proven)
