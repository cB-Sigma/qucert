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

qucert was written from the specification alone, and wherever the text left
a choice it took the stricter one and wrote the choice down here. Those notes
were reported back, and the specification now settles them:
[section 28 of docs/certificates.md](https://github.com/cB-Sigma/qassert/blob/main/docs/certificates.md#28-clarifications-within-11)
("Clarifications within 1.1") lists each point with the section that decides
it. They are clarifications of version 1.1, not a new version. The list below
says, for every earlier note, where it is settled and whether qucert had to
change.

Version 1.0 (part I), recorded in section 28 as the readings conformant
checkers share; qucert is unchanged:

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

Version 1.1, the file:

| point | settled in | as | qucert |
|---|---|---|---|
| a 1.1 evidence type, or `requires`, in a 1.0 file | 16.1, 16.2 | the file is checked by part I alone: `unsupported` (`evidence_type`, `unknown_member`); an angle object and a width above 64 are `malformed` | unchanged |
| minor version 1 or higher | 16.1 | `requires` is required, also when empty; a minor above 1 is processed by the rules of 1.1 | unchanged |
| order of the first checks | 16.1 | `qucert_version`; unknown top-level member; unknown string in `requires`, even in an otherwise malformed list; then the rest | unchanged |
| unknown member of an angle object, of `evidence`, of a witness, of a `source` | 16.1, 16.3 | `unsupported` (`unknown_member`) | unchanged |
| `{"rad": 0, "f": negative zero}` | 16.3 | accepted: the values are equal | unchanged |
| symbols of `symbolic` evidence | 19 | any Rational; none is `malformed`, more than 8 `unsupported` (`resource_limit`) | unchanged |
| `evidence.precision` out of range | 18 | below 64 `malformed`, above 384 `unsupported` (`resource_limit`) | unchanged |
| `source` with a `text` in another format | 22 | `malformed`; `"format": "qasm2-flat"` without a text is just a name | unchanged |

Claims and evidence:

| point | settled in | as | qucert |
|---|---|---|---|
| `interval`, state claims with `k < n` | 18.4 | no ancillas, for `probabilities` targets as for circuit targets | unchanged |
| `interval`, equivalence pass, modulus of `phase` | 18.5 | used as given (even 0); `kappa` accounts for it | unchanged |
| `gphase` in `stabilizer-tableau` evidence | 16.2, 20.2, 20.4 | without controls it is no primitive, with **any** angle (`k >= 2` and `{"rad": ...}` included); with controls it is outside the gate set | **changed**: qucert used to answer `gate_set` for an uncontrolled `gphase` whose angle is not a multiple of `pi/2` |
| `stabilizer-tableau`, state claims: work | 23 | `W` is a function of the certificate; skipped `SELECT`s count | unchanged |
| `phase-polynomial`: when `monomials` counts | 21.3, 23 | pass claims with `compare: "unitary"` and equal linear parts, whatever `tau` and the `r_p` (the residue is defined from the `d_p` alone); not `measured` claims | **changed**: qucert used to charge them for `measured` claims too |
| `TRIG` for `|r| >= 2^64` | 21.4 | cannot arise within the limits; an internal error (`unsupported`), not a verdict | unchanged |
| `Pq` and `2^k L(bits(D))` | 23 | charged as the entries of a `probabilities` target are read; `L(b) = floor(b / 64) + 1` | unchanged |

The source text (section 22). The profile is defined on characters and
tokens:

| point | settled in | as | qucert |
|---|---|---|---|
| greedy tokens | 22.1 | decided before the grammar: `OPENQASM2.0` is the word `OPENQASM2` and the number `.0`, not the header; `rx(pi)q[0]` and `include"qelib1.inc"` are fine | unchanged |
| a number longer than 64 characters | 22.1 | not a token: outside the profile | unchanged |
| register names | 22.1 | a word that starts with a lower-case letter and is not reserved. Reserved: the OpenQASM 2.0 keywords and functions (`qreg`, `gate`, `pi`, `sin`, ...), every statement name of 22.3 (`h`, `cx`, `cu`, ...) and the other gate names of `qelib1.inc` | **changed**: qucert used to reserve nothing (`qreg pi[1];` was accepted) |
| `barrier` operands | 22.1 | one or more qubit operands; they may repeat, name measured qubits, and be whole registers of different sizes | unchanged |
| a gate without parameters | 22.1 | takes no parentheses (`h() q[0]` and `h(1) q[0]` are outside) | unchanged |
| nesting of parentheses | 22.2 | counts the parentheses of the expression grammar, not the pair around the parameter list: 32 pairs inside are accepted, 33 are not | unchanged |
| repeated measurement | 22.1 | allowed; classical bits are not tracked | unchanged |
| a double of magnitude `2^32` or more that is not read as `[m, k, f]` | 22.2 | `source_profile` | unchanged |
| `cu` with the angle 0 | 22.3 | always produces its `gphase` (`[0, 0, f]`); every statement produces exactly the gates of its row | unchanged |
| bounded work | 22.1 | as soon as the program has more gates than the circuit: `source_mismatch` | unchanged |

What remains qucert's own, where the specification asks for no particular
behaviour:

- `interval`: the fixed-point target of a state claim being exactly zero, or
  both the pass and the fail test coming out proven, cannot happen within the
  bound `eps <= 1/4`; qucert treats either as an internal error
  (`unsupported`), never as a verdict.
- Statements that produce no gate (`id`, `barrier`, `measure`) are handled
  without a loop over their registers.

### A soundness bug that the cross-check found

Revisions of qucert before this fix could return `valid` for a false
`phase-polynomial` pass claim. The residue test of 21.3 merges one stream of
subsets per residue element; the streams were generator expressions inside a
list comprehension, which read their coefficient `d` when consumed, so every
stream carried the `d` of the *last* residue element. With residues of
different denominators, fractional terms were hidden: `t q0; z q1; cx q0,q1;
z q1; cx q0,q1` was accepted as the identity up to a global phase. A
randomized cross-check of qassert's emitter against qucert found it. The
streams are now built by a function, and `tests/test_phasepoly.py` checks the
residue test against brute force (exhaustively for small cases, and on random
circuits through the whole checker); the certificate that was wrongly
accepted is `tests/data/regressions/phase-polynomial-false-pass.json`.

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
