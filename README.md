# qucert

An independent checker for [qassert](https://github.com/cB-Sigma/qassert)
proof certificates. qucert checks certificates in the qucert format, versions
1.0 and 1.1
(spec: [docs/certificates.md](https://github.com/cB-Sigma/qassert/blob/main/docs/certificates.md)).

A certificate is a JSON file holding one or two gate lists and one claim about
them ("this circuit prepares that state within `atol`", "these two circuits
implement the same unitary"). qassert writes one with
[`--certificate PATH`](https://github.com/cB-Sigma/qassert#proof-certificates)
(`qassert state ... --certificate proof.json`, `qassert equiv ... --certificate proof.json`).
`qucert` re-verifies the claim with exact integer arithmetic. It was written
from the format specification alone and shares no code with qassert: the
point is a second implementation of the arithmetic.

- Pure Python >= 3.11, standard library only, no dependencies.
- Everything is integers, rationals, JSON and SHA-256. No floats anywhere:
  also the binary64 arithmetic that the specification prescribes for the
  angles of a source program is done with integers (`binary64.py`).

What a certificate can prove depends on its evidence:

| evidence | format | circuits | how qucert checks it |
|---|---|---|---|
| `recompute`, `phase`, `row_phases`, `witness` | 1.0 | angles `pi*m/2^k`, up to 14 qubits (7 for an equivalence) | exact simulation in `Z[1/2][zeta_N]` |
| `interval` | 1.1 | any angle, up to 16 qubits (8 for an equivalence pass) | fixed-point simulation with a proven error bound; decides only outside that bound |
| `symbolic` | 1.1 | any angle, up to 7 qubits | an identity in the angles, checked exactly on a grid of roots of unity |
| `stabilizer-tableau` | 1.1 | Clifford circuits, up to 16384 qubits | Pauli propagation |
| `phase-polynomial` | 1.1 | `x`, `cx`, `swap` and diagonal gates, any angle, up to 16384 qubits | exact canonical form |

## Install

```console
$ pip install qucert
```

## Use

```console
$ qucert check bell-state-pass.json
bell-state-pass.json: valid
$ qucert check --json cert.json          # one JSON report per line
$ qucert check - < cert.json             # standard input
$ qucert check --source circuit=bell.qasm cert.json   # also compare a source file's hash and size
```

| exit code | meaning |
|---|---|
| 0 | `valid`: well formed, and the claim is proven for the gate lists in the file |
| 1 | `invalid`: malformed, inconsistent, or the claim is not proven (reason codes `malformed`, `hash_mismatch`, `source_mismatch`, `angle_rule`, `ring_order`, `not_proven`, `gate_set`, `symbol_relation`, `source_profile`) |
| 2 | `unsupported`: newer version or extension (`version`, `unknown_member`, `feature`, ...), a resource limit (`resource_limit`), or an approximate test that neither proved nor refuted the claim (`undecided`); says nothing about the claim |
| 3 | the checker could not run (unreadable file, bad usage) |

With several files the exit code is the worst one (3, then 1, then 2, then 0).

```python
import qucert

result = qucert.check("cert.json")      # a path, bytes, or a parsed JSON object
result.status      # "valid" | "invalid" | "unsupported"
result.reason      # reason code, None when valid
result.report      # scope, ring_order, delta, tau, circuit hashes, evidence, work, ...
```

With evidence `interval` (and the cosine comparisons of `phase-polynomial`) a
test has three outcomes: proven (`valid`), refuted (`invalid`, `not_proven`),
or neither (`unsupported`, `undecided`). `valid` is returned only for a true
statement and `not_proven` only for a refuted test, however a checker rounds.

## What it checks (trust model)

The specification (section 1) separates three statements:

| | statement | checked by qucert? |
|---|---|---|
| S1 | The claim holds for the gate lists `E` in the certificate. | Yes, by exact arithmetic in `Z[1/2][zeta_N]`. This is the proof. |
| S2 | Each angle that came from a float is that float read under the stated rule, and the float circuit `F` is within `delta` of `E` in operator norm; with scope `float`, the claim holds for `F` too. | Yes, with rational arithmetic and bounds on pi. |
| S3 | `F` is the user's source circuit (gate definitions expanded, measurements stripped, layout undone). | Only for a circuit that carries its program text (1.1, `source.text`, profile `qasm2-flat`): qucert parses and lowers the text itself and requires the gate list to be exactly the result (S3a of section 22.4). Otherwise **no**: the certificate binds itself to the source by SHA-256 only; `--source` compares hash and size. |

So `valid` means: the gate lists *in this file* satisfy (or violate) the
stated criterion at the stated tolerance; with scope `float`, also when the
angles are the recorded doubles instead of the exact `pi*m/2^k` values. For a
circuit with a source text it also means that the gate list is the circuit
which that text denotes under section 22 (the report marks those circuits
`source_text_checked`). It does **not** mean that the embedded text is the
program the user means, or that another tool reads it as the same circuit;
without a text, it does not mean that the gate lists are a faithful lowering
of anything.
qucert trusts only its own code, Python's integers, its JSON parser and
`hashlib`; no number in the certificate is trusted, and wrong evidence (a
phase, a witness, a symbol) makes a certificate `invalid`, never wrongly
`valid`.

## Layout

| module | role | spec |
|---|---|---|
| `jsonio.py` | strict JSON parsing, RFC 8785 canonical form, SHA-256 | 2, 11 |
| `num.py` | Integer / Rational / Float64 encodings, pi bounds, the angle rule, reading a double as an angle | 3, 5, 16.3 |
| `ring.py` | arithmetic in `Z[1/2][zeta_N]`, exact sign decisions | 6, 7 |
| `gates.py` | circuit parsing, the 20-gate vocabulary, exact simulation | 4, 6, 16.3, 16.4 |
| `claims.py` | `state` and `equivalence` claims with the 1.0 evidence forms, `delta`/`tau` | 8, 9 |
| `claims11.py` | the same claims as the 1.1 evidence types read them | 16.2, 17 |
| `fixed.py` | `TRIG`, fixed-point matrices and simulation, the error bound | 18.1 - 18.3 |
| `interval.py` | evidence `interval` | 18.4, 18.5 |
| `symbolic.py` | evidence `symbolic` | 19 |
| `tableau.py` | evidence `stabilizer-tableau` | 20 |
| `phasepoly.py` | evidence `phase-polynomial` | 21 |
| `binary64.py` | IEEE 754 binary64 with integers and rationals | 22.2 |
| `qasm.py` | the source text profile `qasm2-flat`: parser and lowering | 22 |
| `checker.py` | the procedure in order; results and report | 2, 10, 12, 16.1, 23 |
| `cli.py` | command line | 10 |

A file with `"qucert_version": "1.0"` takes exactly the path it took before
1.1 existed: none of the 1.1 modules is reached.

## Limits

Certificates are untrusted input. The defaults are those of section 11 of
the specification, which are also the limits under which qassert issues
certificates: 64 MiB file, nesting depth 32, 2^20 gates per circuit; per state
simulation `n <= 14`, `2^n d <= 2^22` and `2^n d^2 <= 2^26`; per unitary
(equivalence pass) `n <= 7` and the same with `4^n`; sign precision 2^17 bits;
total work `W <= 2^32` ring-coefficient operations. `n` is the wire count of
each simulated circuit (target circuits and witness simulations included),
`d = ring_order / 2`. `W` is the specification's estimate, which qucert charges
as it goes (each simulation before it runs, the long-integer work on a
probabilities target or a target vector once it has been read); the report's
`work` is the amount
charged, `W` itself for a valid certificate. Raise the budget with
`--max-work N` or `qucert.Limits(work_budget=N)`, the other limits with
`qucert.Limits(...)`. Exceeding a limit gives `unsupported`, never a guess.
There is no option that skips a check.

For the evidence of version 1.1 the limits and the work `W` are those of
section 23: `interval` with `p <= 384`, a state simulation on at most 16 wires
and a unitary on at most 8; `symbolic` on at most 7 wires, 8 symbols and 4096
grid points; `stabilizer-tableau` and `phase-polynomial` up to 16384 wires.
`W` is charged before the work it stands for, so `--max-work` bounds a check
of any evidence type; the report's `work` is the amount charged. A source
text adds no work beyond the gate list it has to equal (22.1).

An internal error is reported as `unsupported` with reason `internal_error`.

## Reading of the specification

Where the specification leaves a choice, qucert takes the stricter one.

Version 1.0 (part I):

- Nesting depth counts containers; the certificate object itself is depth 1.
- An Integer string is at most 5000 characters including a minus sign.
- The `m` of an angle satisfies `|m| < 2^63`.
- `generator`, when present, has string members `name` and `version`; other
  members are allowed there (and anything in `context`).
- A `circuit` target's `logical_qubits` equals the number of compared qubits.
- If a target circuit leaves an ancilla outside `|0>`, neither verdict is
  proven, whatever the leak of the main circuit.
- Evidence of a known type that is not the form the claim takes is `malformed`.
- A source file passed for a circuit that has no `source` member is
  `source_mismatch`.

Version 1.1 (part II), the file:

- **A 1.0 file is checked by part I alone.** Part II says both "a 1.1 checker
  returns for [a 1.0 file] what a 1.0 checker returns" and (16.2) that a 1.1
  evidence type in a 1.0 file is `malformed`. A 1.0 checker answers
  `unsupported` (`evidence_type`) there, and so does qucert; likewise
  `requires` in a 1.0 file is `unsupported` (`unknown_member`), an angle
  object and a width above 64 are `malformed`. Neither reading gives `valid`.
- A file with minor version 1 or later is a 1.1 file: `requires` is required
  (`malformed` without it), also when the list is empty. A minor version
  above 1 is processed by the rules of 1.1.
- Order of the first checks (16.1): `qucert_version`; then an unknown
  top-level member (`unknown_member`); then an unknown string in `requires`
  (`feature`), even if the list is otherwise malformed; only then missing
  members and the form of `requires`.
- `evidence.precision` above 384 is `unsupported` (`resource_limit`, section
  23), below 64 `malformed` (section 18).
- More than 8 symbols is `unsupported` (`resource_limit`, section 23); no
  symbol at all is `malformed`.
- An unknown member of an angle object, of `evidence` or of a witness is
  `unsupported` (`unknown_member`), as for every other object (section 2).
- `{"rad": r, "f": f}` with `f` a negative zero and `r = 0` is accepted: the
  value of `f` equals `r`. The symbols of `symbolic` evidence are Rationals
  with any denominator (the power-of-two rule of 16.3 is stated for `rad`).
- A `source` with a `text` in a format other than `qasm2-flat` is
  `malformed`; `"format": "qasm2-flat"` without a text is just a name.

Claims and evidence:

- `interval`, state claims: "if `k < n` then `n = num_qubits`" (18.4) is
  applied to `probabilities` targets as well as to circuit targets.
- `interval`: the fixed-point target of a state claim being exactly zero, or
  both the pass and the fail test coming out proven, cannot happen within the
  bound `eps <= 1/4`; qucert treats either as an internal error
  (`unsupported`), never as a verdict.
- `interval`, equivalence pass: with `kappa <= 1` a supplied phase of any
  modulus (even 0) is used as the specification says; the test is still sound.
- `stabilizer-tableau`: an angle with `k >= 2` or in radians puts its gate
  outside the gate set also for an uncontrolled `gphase`, although the table
  of 20.2 needs no `j` for it (16.2: angles with `k <= 1` only).
- `stabilizer-tableau`, state claims: the whole work `W` of section 23 is
  charged before the tableau is built, also when a `SELECT` returns 0 and the
  remaining ones are skipped.
- `phase-polynomial`: `monomials` of section 23 is charged for every pass
  claim with equal linear parts, also a `measured` one (whose test does not
  need 21.3) and also when some `r_p` is not 0; the residue is defined from
  the `d_p` alone.
- `TRIG` is proven for `|r| < 2^64` (18.2), and the sums of 21.4 stay below
  `2^60` within the limits; qucert reports an internal error (`unsupported`)
  for a larger `|r|` instead of using the method outside its proof.
- `Pq` and `2^k L(bits(D))` of section 23 are charged as the entries of a
  `probabilities` target are read, before the long-integer work they stand
  for; the `L` there is `floor(bits(D) / 64) + 1`.

The source text (section 22). The profile is defined on characters and
tokens, and qucert follows that text literally: what 22.1 allows is inside,
everything else outside. Points worth knowing:

- Tokens are greedy, so `OPENQASM2.0` is the word `OPENQASM2` and the number
  `.0`, not the header; `rx(pi)q[0]` and `include"qelib1.inc"` are fine.
- A number longer than 64 characters is not a token: outside the profile.
- A register name is any word that starts with a lower-case letter, also
  `pi`, `h` or `qreg` (the first word of a statement decides what the
  statement is; an operand position holds a register). The specification
  reserves no words, so qucert reserves none.
- A `barrier` takes one or more qubit operands and nothing else is asked of
  them: they may repeat, name measured qubits, and be whole registers of
  different sizes. The rules "distinct qubits" and "same size" are stated
  for the applications of a gate.
- A gate without parameters takes no parentheses at all (`h() q[0]` and
  `h(1) q[0]` are outside): the number of expressions is the one of 22.3.
- "Parentheses are nested at most 32 deep" counts the parentheses of the
  grammar of 22.2; the pair around the parameter list of a gate is not one
  of them. `rx((((...1...)))) q[0]` with 32 pairs inside is accepted, with 33
  it is outside the profile.
- A qubit may be measured more than once; classical bits are not tracked.
- A double of magnitude `2^32` or more ("outside the format", 16.3) makes the
  text `source_profile`.
- `cu` always produces its `gphase`, also for the angle `0` (`[0, 0, f]`).
- Bounded work: as soon as the program has more gates than the circuit it is
  compared with, the result is `source_mismatch`, without lowering the rest;
  statements that produce no gate (`id`, `barrier`, `measure`) are handled
  without a loop over their registers.

## Development

```console
$ python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'
$ .venv/bin/pytest
```

`numpy` (in the `dev` extra) is used only by `tests/test_gates.py` for
floating-point cross-checks; without it those tests are skipped. It is never
imported at run time.

## License

Apache-2.0
