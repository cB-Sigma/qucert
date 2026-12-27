"""Result type, failure exceptions and resource limits (spec sections 10 and 11)."""

from __future__ import annotations

from dataclasses import dataclass, field

VALID, INVALID, UNSUPPORTED = "valid", "invalid", "unsupported"
EXIT_CODES = {VALID: 0, INVALID: 1, UNSUPPORTED: 2}


class CheckFailure(Exception):
    """Raised anywhere in the checker to end the check with a non-valid status."""

    status = UNSUPPORTED

    def __init__(self, code: str, message: str):
        super().__init__(f"{code}: {message}")
        self.code = code
        self.message = message


class Invalid(CheckFailure):
    """Sections 10 and 17: malformed, hash_mismatch, source_mismatch, angle_rule, ring_order, not_proven,
    gate_set, symbol_relation, source_profile, rewrite_step."""

    status = INVALID


class Unsupported(CheckFailure):
    """Section 10: version, unknown_member, unknown_gate, claim_type, evidence_type,
    target_kind, angle_rule_name, resource_limit, feature, undecided, rewrite_rule (and internal_error, see
    README)."""

    status = UNSUPPORTED


def malformed(message: str) -> Invalid:
    return Invalid("malformed", message)


@dataclass(frozen=True)
class Limits:
    """Section 11 defaults.  They may be raised; no option skips a check."""

    max_file_bytes: int = 64 * 2**20
    max_gates: int = 2**20
    max_state_qubits: int = 14  # wires of a circuit simulated as a state
    max_unitary_qubits: int = 7  # wires of a circuit simulated column by column
    max_coefficients: int = 2**22  # 2^n d (state), 4^n d (unitary)
    max_ring_work: int = 2**26  # 2^n d^2 (state), 4^n d^2 (unitary)
    work_budget: int = 2**32  # W: ring-coefficient operations over the whole check
    # Section 23 (evidence of version 1.1).
    max_precision: int = 384  # interval: p
    max_interval_state_qubits: int = 16
    max_interval_unitary_qubits: int = 8
    max_symbolic_qubits: int = 7
    max_symbols: int = 8
    max_grid_points: int = 4096
    # Section 34 (evidence zx-rewrite of version 1.2).
    max_zx_steps: int = 2**22
    max_zx_spiders: int = 2**22  # spiders of a diagram at any time (the translation's and those of `unfuse`)
    max_zx_edges: int = 2**22  # edges of a diagram: after a primitive of the translation, after a step
    # Section 42 (the rule pp of version 1.3).
    max_zx_pp_terms: int = 2**22  # T of one pp step: the pairs (entry, set) that condition (B) sums over


@dataclass(frozen=True)
class Result:
    """Outcome of checking one certificate."""

    status: str  # "valid" | "invalid" | "unsupported"
    reason: str | None  # reason code, None when valid
    message: str  # free text
    report: dict = field(default_factory=dict)  # section 10 report, JSON-serialisable

    @property
    def ok(self) -> bool:
        return self.status == VALID

    @property
    def exit_code(self) -> int:
        return EXIT_CODES[self.status]

    def to_json(self) -> dict:
        return {"status": self.status, "reason": self.reason, "message": self.message, **self.report}
