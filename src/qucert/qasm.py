"""The source text profile `qasm2-flat` (spec section 22): a hand-written parser and the lowering of
a program to a gate list.

`lower` returns the number of qubits and the gates as the JSON values a certificate holds, so that
"the result is exactly the circuit" is a comparison of canonical forms.  Nothing is read, included or
evaluated beyond the text itself.  The profile is defined on characters and tokens (22.1), and what
that section does not allow is outside the profile.
"""

from __future__ import annotations

import re

from . import binary64
from .errors import Invalid
from .num import read_double

MAX_QUBITS = 16384  # 22.1
MAX_NUMBER = 64  # 22.1: characters of a number token
MAX_DEPTH = 32  # 22.2: nesting of parentheses
_WHITE = " \t\n\r"
_ALLOWED = re.compile(r"[\x20-\x7e\t\n\r]*")  # 22.1, characters
_COMMENT = re.compile(r"//[^\n]*")
# 22.1, tokens.  Each alternative is greedy and the alternatives cannot start with the same
# character (except `->` before `-`), so a match is the longest token at its position.
_TOKEN = re.compile(
    r"(?P<word>[A-Za-z][A-Za-z0-9_]*)"
    r"|(?P<num>(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)"
    r'|(?P<str>"qelib1\.inc")'
    r"|(?P<op>->|[\[\](),;+\-*/])"
)
_NUMBER = re.compile(r"([0-9]*)(?:\.([0-9]*))?(?:[eE]([+-]?[0-9]+))?")
_INTEGER = re.compile(r"0|[1-9][0-9]{0,8}")

# 22.3: statement -> (parameters, controls, targets, gate of the vocabulary).
GATES = {
    "id": (0, 0, 1, None),
    **{name: (0, 0, 1, name) for name in ("x", "y", "z", "h", "s", "sdg", "t", "tdg", "sx", "sxdg")},
    "swap": (0, 0, 2, "swap"),
    "cx": (0, 1, 1, "x"), "CX": (0, 1, 1, "x"), "cy": (0, 1, 1, "y"), "cz": (0, 1, 1, "z"),
    "ch": (0, 1, 1, "h"), "csx": (0, 1, 1, "sx"),
    "ccx": (0, 2, 1, "x"), "c3x": (0, 3, 1, "x"), "c4x": (0, 4, 1, "x"),
    "cswap": (0, 1, 2, "swap"),
    "p": (1, 0, 1, "p"), "u1": (1, 0, 1, "p"),
    "rz": (1, 0, 1, "rz"), "rx": (1, 0, 1, "rx"), "ry": (1, 0, 1, "ry"),
    "rzz": (1, 0, 2, "rzz"),
    "u3": (3, 0, 1, "u"), "u": (3, 0, 1, "u"), "U": (3, 0, 1, "u"),
    "u2": (2, 0, 1, "u"),
    "cp": (1, 1, 1, "p"), "cu1": (1, 1, 1, "p"), "crz": (1, 1, 1, "rz"), "crx": (1, 1, 1, "rx"),
    "cry": (1, 1, 1, "ry"),
    "cu3": (3, 1, 1, "u"),
    "cu": (4, 1, 1, "u"),
}  # fmt: skip

# 22.1: words that are not register names.  The keywords and functions of OpenQASM 2.0 that start
# with a lower-case letter, every statement name of 22.3 and the other gate names of qelib1.inc.
RESERVED = frozenset(GATES) | frozenset((
    "include", "qreg", "creg", "gate", "opaque", "barrier", "measure", "reset", "if", "pi",
    "sin", "cos", "tan", "exp", "ln", "sqrt",
    "u0", "rxx", "rccx", "rc3x", "c3sqrtx",
))  # fmt: skip


def _profile(message: str) -> Invalid:
    return Invalid("source_profile", f"source text outside the profile qasm2-flat: {message}")


def _tokens(text: str) -> list:
    """22.1: the tokens of the text (comments already removed) as (kind, text)."""
    out, pos = [], 0
    while pos < len(text):
        if text[pos] in _WHITE:
            pos += 1
            continue
        match = _TOKEN.match(text, pos)
        if match is None:
            raise _profile(f"no token starts with {text[pos]!r}")
        if match.lastgroup == "num" and match.end() - pos > MAX_NUMBER:
            raise _profile("a number of more than 64 characters")
        out.append((match.lastgroup, match.group()))
        pos = match.end()
    return out


class _Expression:
    """22.2: expr, term and atom over the tokens of a parameter list; binary64 evaluation."""

    def __init__(self, tokens: list):
        self.tokens, self.pos = tokens, 0

    def peek(self):
        return self.tokens[self.pos][1] if self.pos < len(self.tokens) else None

    def take(self):
        self.pos += 1
        return self.tokens[self.pos - 1]

    def expr(self, depth: int = 0):
        value = self.term(depth)
        while self.peek() in ("+", "-"):
            value = (binary64.add if self.take()[1] == "+" else binary64.sub)(value, self.term(depth))
        return value

    def term(self, depth: int):
        value = self.atom(depth)
        while self.peek() in ("*", "/"):
            value = (binary64.mul if self.take()[1] == "*" else binary64.div)(value, self.atom(depth))
        return value

    def atom(self, depth: int):
        """atom := ('-' | '+')* (NUMBER | 'pi' | '(' expr ')'): each '-' flips the sign of the value."""
        negate = False
        while self.peek() in ("+", "-"):
            negate ^= self.take()[1] == "-"
        if self.pos >= len(self.tokens):
            raise _profile("incomplete parameter expression")
        kind, text = self.take()
        if kind == "num":
            digits, fraction, exponent = _NUMBER.fullmatch(text).groups()
            value = binary64.from_decimal(digits, fraction or "", int(exponent or 0))
        elif kind == "word" and text == "pi":
            value = binary64.PI
        elif text == "(":
            if depth >= MAX_DEPTH:
                raise _profile("parentheses nested more than 32 deep")
            value = self.expr(depth + 1)
            if self.peek() != ")":
                raise _profile("unbalanced parentheses")
            self.take()
        else:
            raise _profile(f"{text[:20]!r} in a parameter expression")
        return binary64.neg(value) if negate else value


class _Program:
    def __init__(self, max_k: int, max_gates: int):
        self.max_k, self.max_gates = max_k, max_gates
        self.registers: dict = {}  # name -> (is_quantum, offset, size)
        self.num_qubits = 0
        self.measured = 0  # bit mask of the measured qubits
        self.started = False  # a barrier, measure or gate statement has been seen
        self.gates: list = []

    # -- operands ----------------------------------------------------------------

    @staticmethod
    def _integer(token, what: str) -> int:
        """22.1: an integer is a number token of the form 0 or [1-9][0-9]{0,8}."""
        kind, text = token
        if kind != "num" or not _INTEGER.fullmatch(text):
            raise _profile(f"{what} must be an integer: 0 or [1-9][0-9]{{0,8}}")
        return int(text)

    def _declare(self, tokens: list, quantum: bool) -> None:
        if len(tokens) != 5 or tokens[1][0] != "word" or tokens[2][1] != "[" or tokens[4][1] != "]":
            raise _profile("a declaration is 'qreg NAME[SIZE]' or 'creg NAME[SIZE]'")
        name = tokens[1][1]
        if not name[0].islower():
            raise _profile(f"register name {name[:20]!r} does not start with a lower-case letter")
        if name in RESERVED:
            raise _profile(f"{name[:20]!r} is a reserved word, not a register name")
        if name in self.registers:  # qreg and creg share one name space
            raise _profile(f"register {name[:20]!r} declared twice")
        size = self._integer(tokens[3], "a register size")
        if size < 1:
            raise _profile("a register has at least one bit")
        if quantum:
            if self.started:
                raise _profile("qreg after the first barrier, measure or gate statement")
            if self.num_qubits + size > MAX_QUBITS:
                raise _profile(f"more than {MAX_QUBITS} qubits")
            self.registers[name] = (True, self.num_qubits, size)
            self.num_qubits += size
        else:
            self.registers[name] = (False, 0, size)

    def _operand(self, tokens: list, quantum: bool) -> tuple:
        """NAME or NAME[INDEX] -> (register name, offset, size, index or None)."""
        if not tokens or tokens[0][0] != "word" or len(tokens) not in (1, 4):
            raise _profile("an operand is NAME or NAME[INDEX]")
        name = tokens[0][1]
        register = self.registers.get(name)
        if register is None or register[0] != quantum:
            raise _profile(f"{name[:20]!r} is not a declared {'qreg' if quantum else 'creg'}")
        index = None
        if len(tokens) == 4:
            if tokens[1][1] != "[" or tokens[3][1] != "]":
                raise _profile("an operand is NAME or NAME[INDEX]")
            index = self._integer(tokens[2], "an index")
            if index >= register[2]:
                raise _profile("index out of range")
        return name, register[1], register[2], index

    def _operands(self, tokens: list) -> list:
        """ARGS: one or more qubit operands separated by commas."""
        groups, current = [], []
        for token in tokens:
            if token[1] == ",":
                groups.append(current)
                current = []
            else:
                current.append(token)
        groups.append(current)
        return [self._operand(group, True) for group in groups]

    @staticmethod
    def _mask(operands: list) -> int:
        mask = 0
        for _, offset, size, index in operands:
            mask |= ((1 << size) - 1) << offset if index is None else 1 << (offset + index)
        return mask

    # -- statements ----------------------------------------------------------------

    def statement(self, tokens: list) -> None:
        kind, head = tokens[0]
        if kind != "word":
            raise _profile(f"a statement cannot start with {head[:20]!r}")
        if head in ("qreg", "creg"):
            self._declare(tokens, head == "qreg")
        elif head == "barrier":
            self._operands(tokens[1:])
            self.started = True
        elif head == "measure":
            self._measure(tokens[1:])
        elif head in GATES:
            self._gate(head, tokens[1:])
        else:
            raise _profile(f"statement {head[:20]!r}")

    def _measure(self, tokens: list) -> None:
        arrows = [i for i, token in enumerate(tokens) if token[1] == "->"]
        if len(arrows) != 1:
            raise _profile("a measurement is 'measure QARG -> CARG'")
        qarg = self._operand(tokens[: arrows[0]], True)
        carg = self._operand(tokens[arrows[0] + 1 :], False)
        if (qarg[3] is None) != (carg[3] is None) or (qarg[3] is None and qarg[2] != carg[2]):
            raise _profile("measure: both sides a single bit, or whole registers of equal size")
        self.started = True
        self.measured |= self._mask([qarg])

    def _gate(self, name: str, tokens: list) -> None:
        n_params, n_controls, n_targets, vocabulary = GATES[name]
        params = []
        if tokens and tokens[0][1] == "(":
            depth, close = 0, None
            for i, token in enumerate(tokens):
                depth += (token[1] == "(") - (token[1] == ")")
                if depth == 0:
                    close = i
                    break
            if close is None:
                raise _profile("unbalanced parentheses")
            if n_params == 0:
                raise _profile(f"{name} takes no parameters")
            parser = _Expression(tokens[1:close])
            try:
                while True:
                    params.append(parser.expr())
                    if parser.peek() != ",":
                        break
                    parser.take()
            except binary64.NotFinite as exc:
                raise _profile(f"a parameter is not finite ({exc})") from None
            if parser.pos != close - 1:
                raise _profile("malformed parameter list")
            tokens = tokens[close + 1 :]
        if len(params) != n_params:
            raise _profile(f"{name} takes {n_params} parameter(s)")
        operands = self._operands(tokens)
        if len(operands) != n_controls + n_targets:
            raise _profile(f"{name} takes {n_controls + n_targets} operand(s)")
        # Every application has distinct qubits, and all whole registers have the same size: no register
        # is whole twice, no single qubit is given twice, and none belongs to a whole register (it would
        # meet itself at i = INDEX).
        whole = [name for name, _, _, index in operands if index is None]
        singles = [(name, index) for name, _, _, index in operands if index is not None]
        if (len(set(whole)) != len(whole) or len(set(singles)) != len(singles)
                or any(name in whole for name, _ in singles)):  # fmt: skip
            raise _profile("the operands of one application must be distinct qubits")
        sizes = {size for _, _, size, index in operands if index is None}
        if len(sizes) > 1:
            raise _profile("whole registers in one statement must have the same size")
        if self._mask(operands) & self.measured:
            raise _profile("a gate on a measured qubit")
        self.started = True
        if vocabulary is None:  # id
            return
        # 16.3: every double is read as an angle (the gphase tolerance for the fourth parameter of cu).
        angles = []
        for i, value in enumerate(params):
            angle = read_double(binary64.to_hex(value), self.max_k, name == "cu" and i == 3)
            if angle is None:
                raise _profile("an angle of 2^32 or more is outside the format")
            angles.append(angle)
        if name == "u2":  # u([1, 1], f, l): the first angle is exactly pi/2, without f
            angles.insert(0, [1, 1])
        for i in range(sizes.pop() if sizes else 1):
            qubits = [offset + (i if index is None else index) for _, offset, _, index in operands]
            gate = {"g": vocabulary, "q": qubits[n_controls:]}
            if n_controls:
                gate["c"] = [[c, 1] for c in sorted(qubits[:n_controls])]
            if angles:
                gate["a"] = angles[:3]
            self.gates.append(gate)
            if name == "cu":  # then gphase(g) with the same control
                self.gates.append({"g": "gphase", "q": [], "c": gate["c"], "a": angles[3:]})
            if len(self.gates) > self.max_gates:
                raise Invalid("source_mismatch", "the source text has more gates than the circuit")


def lower(text: str, max_k: int, max_gates: int) -> tuple[int, list]:
    """Sections 22.1 to 22.3: (num_qubits, gates) of the program `text`.  Raises
    Invalid('source_profile') for a text outside the profile, and Invalid('source_mismatch') as soon as
    the program has more than `max_gates` gates (22.1, bounded work: the circuit it is compared with
    has that many)."""
    if not _ALLOWED.fullmatch(text):
        raise _profile("a character other than U+0020..U+007E, tab, line feed, carriage return")
    tokens = _tokens(_COMMENT.sub("", text))
    if not tokens or tokens[-1][1] != ";":
        raise _profile("the last token of the text must be ';'")
    statements, current = [], []
    for token in tokens:
        if token[1] == ";":
            if not current:
                raise _profile("an empty statement")
            statements.append(current)
            current = []
        else:
            current.append(token)
    program = _Program(max_k, max_gates)
    for position, statement in enumerate(statements):
        if position == 0:
            if statement != [("word", "OPENQASM"), ("num", "2.0")]:
                raise _profile("the first statement must be 'OPENQASM 2.0'")
        elif position == 1 and statement[0] == ("word", "include"):
            if statement != [("word", "include"), ("str", '"qelib1.inc"')]:
                raise _profile('the only include is "qelib1.inc"')
        else:
            program.statement(statement)
    if program.num_qubits < 1:
        raise _profile("a program declares at least one qubit")
    return program.num_qubits, program.gates
