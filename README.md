# qucert

[![CI](https://github.com/cB-Sigma/qucert/actions/workflows/ci.yml/badge.svg)](https://github.com/cB-Sigma/qucert/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/qucert)](https://pypi.org/project/qucert/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25701787.svg)](https://doi.org/10.5281/zenodo.25701787)

An independent checker for [qassert](https://github.com/cB-Sigma/qassert)
proof certificates. qucert checks certificates in the qucert format, versions
1.0, 1.1, 1.2 and 1.3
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
| `zx-rewrite` | 1.2 | equivalence up to a global phase: any gate (a controlled gate on at most 6 qubits), any angle, up to 16384 qubits | builds the ZX diagram of "`a`, then the inverse of `b`" itself and replays the certificate's derivation step by step, testing each rule's condition exactly |
| `zx-rewrite` with the rule `pp` | 1.3 | the same, and identities that hold because a phase polynomial is trivial (spider nests: `c3x` against itself, Grover diffusion with other targets) | the eighth rule re-phases the leaves of phase gadgets; its condition (the coefficients `c_M` of section 40.2 are even integers) is decided on integers |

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
| 1 | `invalid`: malformed, inconsistent, or the claim is not proven (reason codes `malformed`, `hash_mismatch`, `source_mismatch`, `angle_rule`, `ring_order`, `not_proven`, `gate_set`, `symbol_relation`, `source_profile`, `rewrite_step`) |
| 2 | `unsupported`: newer version or extension (`version`, `unknown_member`, `feature`, `rewrite_rule`, ...), a resource limit (`resource_limit`), or an approximate test that neither proved nor refuted the claim (`undecided`); says nothing about the claim |
| 3 | the checker could not run (unreadable file, bad usage) |

With several files the exit code is the worst one (3, then 1, then 2, then 0).

```python
import qucert

result = qucert.check("cert.json")      # a path, bytes, or a parsed JSON object
result.status      # "valid" | "invalid" | "unsupported"
result.reason      # reason code, None when valid
result.report      # scope, ring_order, delta, tau, circuit hashes, evidence, work, ...
```

With evidence `zx-rewrite` an `invalid` result (`rewrite_step`, `not_proven`)
says that the derivation is broken, not that the circuits differ: that
evidence has no fail claims. The report gives the number of `steps`, the work
and, for a step that does not apply, its index (`failed_step`, from 0).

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
| `zx.py` | evidence `zx-rewrite`: diagrams and phases, the translation of a gate list, the seven rules, the replay; the rule `pp` of 1.3 | 29 - 34, 40 - 42 |
| `checker.py` | the procedure in order; results and report; the feature `zx-pp` | 2, 10, 12, 16.1, 23, 29, 39 |
| `cli.py` | command line | 10 |

A file with `"qucert_version": "1.0"` takes exactly the path it took before
1.1 existed: none of the 1.1 modules is reached. A file with minor version 1
takes the path it took before 1.2 existed: `zx-rewrite` is not a feature
there (`unsupported`, `feature`) and not an evidence type (`unsupported`,
`evidence_type`). A file with minor version 2 takes the path it took before
1.3 existed: `zx-pp` is not a feature there (`unsupported`, `feature`) and
`pp` is not a rule (`unsupported`, `rewrite_rule`).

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

For evidence `zx-rewrite` (version 1.2) the limits and `W` are those of
section 34: at most 2^22 steps; a diagram of at most 2^22 spiders at any time
(those the translation makes and those of `unfuse` together) and at most 2^22
edges; a phase product of at most 6 wires (beyond that the gate is outside
the gate set, `invalid`); and `W = 2n + (work of the translation) + (work of
the steps) <= 2^32`, charged primitive by primitive and step by step (each
step after its condition has held, before its effect). `qucert.Limits` has
`max_zx_steps`, `max_zx_spiders` and `max_zx_edges` besides `work_budget`.
qucert replays about one to one and a half million units of work per second,
so the default budget bounds a check at roughly an hour; the certificates
qassert emits (`W` of a few thousand) take milliseconds.

The two limits on the size of a diagram are what bounds memory. The work
does not: local complementation on a spider with `k` neighbours makes up to
`k (k - 1) / 2` edges for `k` gates, so a certificate of 1.4 MB could ask
for 800 million edges within `W <= 2^32`. qucert computes the number of
edges a step would leave before it applies the step (section 34 gives the
formula for `lc`, `pivot` and `unfuse`; the other rules add none) and refuses
it, with `unsupported` (`resource_limit`), without allocating anything
(such a file of 137 kB took 0.6 GB before; it is refused in 0.6 s with 38 MB
now). What a check can take within the limits is then linear in the size of
the file: the largest diagram, 2.8 million spiders and 4.2 million edges,
needs a file of 45 MB and about 2.7 GB.

For the rule `pp` of version 1.3 the limit and the work are those of
section 42: a step has at most `T <= 2^22` *terms* (the pairs of an entry and
a set of spiders that condition (B) sums over), and its work is
`1 + sum_i deg(h_i) + T`, under the same budget. `T` is computed in closed
form from the degrees of the hubs and the denominators of the differences,
with exact binomials and without forming a set, and is tested before the
step is charged; a step over the limit is refused with `unsupported`
(`resource_limit`) without allocating anything (a hub with 200000
neighbours and a difference `pi / 2^29` is refused in 10 ms).
`qucert.Limits(max_zx_pp_terms=N)` raises the limit. The sets are formed
grouped by their smallest spider, so at most the sums of one spider's sets
are held at a time. A step at the limit takes about half a second
(`8` gadgets with the phase `pi/4` on the same 146 spiders, `T = 4150488`,
is accepted in 0.4 s; 4 gadgets with `pi/2` on 1447 spiders, `T = 4190512`,
in 0.4 s); the examples of section 44 take 0.3 to 3 ms each. Memory at the
limit is the transient that section 42 states (0.25 to 0.45 GB): when the
sets of a step all have the same smallest spider they are held at once, and
a gadget on 22 spiders with a difference `pi / 2^29` (`T = 2^22 - 1`) takes
0.39 GB and 7 s while (B) is tested, nothing after the step.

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

### 1.2

Part III (sections 29 to 38) was implemented from its text alone, without
reading qassert's implementation; the examples of `docs/examples/v1.2` were
used afterwards, as black-box test vectors (`tests/data/examples/v1.2`). Where
the first text left a choice, qucert took the reading below. Each still
rejects whatever the other reading rejects; where the two differ only in
*which* rejection, the reason is given.

**All ten are settled now.** A cross-check of qucert against qassert's
reference checker on generated and hostile certificates followed, and
section 38 of the specification ("Clarifications within 1.2") records what
came of it. Points 1 to 8 and 10 are settled as qucert read them, and the
text says so where the table names a section. Point 9 is settled the other
way for its second half: the limit on spiders now counts the vertices of
`unfuse` too (it is a limit on the spiders of a diagram at any time), and
qucert follows. Section 38 also settles what was not a reading but an
omission, and qucert implements each:

| point | settled as (section) | qucert |
|---|---|---|
| memory within the work budget | new limits on the diagram: 2^22 spiders at any time, 2^22 edges, the edges tested on what a step would leave, before it is applied (34) | new in this revision: `Limits.max_zx_edges`, and `max_zx_spiders` covers `unfuse` |
| the order of checks after the first three of 16.1 | top level, hashes, angle rule, circuits and then `requires`, angles read from floats, ring order, source texts, claim and evidence; required for minor version 2 or higher (29.1) | the order qucert has had since 0.1.0, for every version |
| an unknown member of `evidence` and a wrong hash | `invalid` (`hash_mismatch`) (29.1) | unchanged |
| a 1.1 file with evidence `zx-rewrite`, more than 64 wires and no `wide` | `invalid` (`malformed`); with `wide`, `unsupported` (`evidence_type`) (29.1) | unchanged (point 4 below is the case with `wide`) |
| `requires` with `zx-rewrite` and evidence of another type, or the reverse | `invalid` (`malformed`) (29.1) | unchanged |
| `gf` on two spiders of phase 0 that are each other's hub | allowed, `c = sqrt(2)` (32.5, 32.8) | unchanged; now tested |
| the report | SHOULD: the work charged also when the result is not `valid`, the index of the step for `rewrite_step` and `resource_limit` (33) | unchanged |

| # | point | sections | qucert's reading | why |
|---|---|---|---|---|
| 1 | an unknown member of `zx-rewrite` evidence together with a claim that point 1 of 33 rejects | 16.1, 33 | `unsupported` (`unknown_member`), decided before the claim | 16.1 answers what a later version may add as `unsupported`; a later minor version could add a member of this evidence that admits other claims |
| 2 | "in this order" in point 2 of 33 | 33 | each condition is decided for *all* steps before the next condition: a step that is not a non-empty list with a string first is `malformed` wherever it is; then an unknown rule anywhere is `unsupported` (`rewrite_rule`), also when an earlier step has malformed arguments; then the arguments | the bullets are a list of conditions in order, and "all of this is decided for all steps before any step is applied"; the result then does not depend on where in the list the steps are |
| 3 | when the gate set (31.3) is decided | 31.2, 31.3, 33, 34 | for the whole gate list `C` (point 4 of 33), before the translation starts and before anything is charged; after the tolerance (point 3) | 31.3 defines the gate set per gate, statically; deciding it as each `PHASE` is reached would make a file `unsupported` or `invalid` (`gate_set`) depending on the budget. Both reject |
| 4 | a 1.1 file with evidence `zx-rewrite` and a wide circuit (with `wide` in `requires`; without it the file is `malformed` by its circuits) | 16.4, 29.1 | `unsupported` (`evidence_type`), as qucert 0.1.0 answered | 29.1: for a minor-1 file a 1.2 checker returns what 16.1 says, and "neither can be valid or invalid"; qucert decides an unknown evidence type before the width rule of 16.4, which concerns the 1.1 evidence types |
| 5 | a 1.2 file without evidence `zx-rewrite` (only 1.0 and 1.1 content) | 29.1, 16.1 | checked as usual, `valid` if it holds | 29.1's "SHOULD write the lowest version" is a rule for generators; a checker processes a minor version by the rules it knows (16.1). Rejecting would turn a SHOULD into a MUST |
| 6 | `id` with exactly one boundary neighbour: which `s` is meant in `s XOR 1` | 32.1 | the type of the edge from `v` to the boundary neighbour (qucert computes `s XOR t` of both edges, which is the same, because the edge to the spider is Hadamard by (G2)) | "say `a`" renames the neighbours; the type of the edge to the spider is always 1, and only this reading is sound (the tensor tests confirm it) |
| 7 | a `z` reached inside another row with exactly one control (`x` with one control, the last `z` of `iswap` without controls, `swap`'s `x` with one control in `K + {q0}`...) | 31.3 | `CZ(c, t)`, not `PHASE(pi; {c, t})` | the first row applies to every `z` "with exactly one control", and the written-out forms of 31.3 (`x` with one control, `iswap`) require it; the vertex numbers depend on it |
| 8 | the work `2n` and the completion of the diagram | 31.1, 34 | `2n` is charged once, when the translation starts; the `n` closing edges are not charged separately | 34 charges primitives and steps only; the worked examples of section 36 (`W = 2 + 6` for `h t h rx(-pi/4)`) agree |
| 9 | the limits "2^22 steps" and "2^22 spiders" | 33, 34 | inclusive: exactly 2^22 is allowed, one more is `unsupported` (`resource_limit`). (The first text counted "every new vertex of section 31", and qucert did not count the vertices of `unfuse`; section 38 makes it a limit on the spiders of a diagram at any time, and they count now) | as every other limit of sections 11, 23 and 34 ("at most") |
| 10 | report of the index of a failing step | 33 | `failed_step` (from 0) for `invalid` (`rewrite_step`) and for a budget that runs out during the replay; not for `not_proven` at the end | "the index of the step at which it stopped" |

One statement of the first text was not right (informative text, no rule
was affected), and is corrected: section 36 and the README of
`docs/examples/v1.2` said that a 1.1 checker answers `unsupported`
(`feature`) for every file of that directory. For
`invalid/missing-feature.json`, whose `requires` is empty, it cannot: no
unknown feature is listed, so a 1.1 checker gets to the evidence and answers
`unsupported` (`evidence_type`) (qucert 0.1.0 does). Nothing in part III
was found unsound: the factors of all seven rules and the translation of
every gate were checked numerically (below).

How 1.2 is tested (`tests/test_zx*.py`, standard library only):

- every rule on random small graph-like diagrams, evaluated as tensors before
  and after the step by the tests' own evaluator of the sum of 30.3
  (`tests/zxeval.py`), against the factor `c` that section 32 states; the
  conditions restated in the test, so that qucert must accept a candidate
  step exactly when the restated condition holds; the work of each step;
  (G1) to (G3) after it; the degenerate instances of 32.8;
- the translation of every gate of the vocabulary without and with up to
  two controls (all combinations of open and closed controls), some with up
  to five, against the matrix of section 4 up to a non-zero factor, and the
  same for the inverse of 20.4; the vertex numbering of the Toffoli gate;
  the work of the primitives;
- the examples of `docs/examples/v1.2`, each with the documented result,
  steps and `W`, a budget of exactly `W` and of `W - 1`; tampered
  derivations and circuits; the order of checks; booleans and strings for
  integers; version and feature mismatches; limits;
- the size of a diagram: on random diagrams the count of edges qucert keeps
  is the count the diagram has, a step that adds edges is refused exactly
  when the diagram after it would be over the limit, and a refused step has
  been charged and has changed nothing; the certificates that ask for a
  quadratic number of edges (`lc` and `pivot` on a spider with thousands of
  neighbours) are refused at the step, in milliseconds;
- random end-to-end proofs: random circuits against rewritten versions of
  themselves, a small greedy rewriter of the tests' own
  (`tests/zxgreedy.py`) that finds derivations, which qucert must accept,
  and mutations of them (last step dropped, a vertex that is not there, a
  false claim with the same steps), which it must reject; the same rewriter
  on false claims never reaches the identity diagram.

### 1.3

Part IV (sections 39 to 46: the feature `zx-pp` and the rule `pp`) was
implemented from its text alone, without reading qassert's implementation;
the examples of `docs/examples/v1.3` were used afterwards, as black-box test
vectors (`tests/data/examples/v1.3`), and every one gives its documented
result (and, for the valid ones, the documented steps and `W`). Section 41
settles most points of detail in its own table; qucert follows each. Where
the text still left a choice, qucert took the reading below; each rejects
whatever the other reading rejects. Section 46 of the specification
("Clarifications within 1.3") has since settled the one of them on which
qucert and qassert's reference checker gave different results, reading 5,
as qucert reads it; nothing in qucert's behaviour changed.

| # | point | sections | qucert's reading | why |
|---|---|---|---|---|
| 1 | which rule set applies | 39.1, 41 | the minor version alone: 2 has the seven rules (a step `pp` is `unsupported`, `rewrite_rule`, in point 2), 3 and higher the eight; a minor above 3 is processed by the rules of 1.3 | as stated in 39.1 |
| 2 | when `zx-pp` is *used* | 39.1, 41 | only in a file of minor version 3 or higher, when `evidence` is an object, its `type` the string `zx-rewrite`, its `steps` an array, and some element of it a non-empty array whose first element is the string `pp`, whatever else the step is (`["pp"]`, `["pp", 5]` count). A step whose first element is `["pp"]` or `"PP"` does not | 39.1 defines it on the JSON value; a minor-2 file "does not use the feature, which its version does not have" |
| 3 | `zx-pp` in `requires` of a file of minor version 1 or 2 | 16.1, 39.1 | `unsupported` (`feature`) in step 3 of 16.1, also when the list is malformed otherwise or the file has no `pp` step; in a 1.0 file `requires` itself is `unsupported` (`unknown_member`) | 39.1 |
| 4 | the order of the tests inside one entry | 40.1, 41 | `g`, then `k`, then `m` (the range of `m` depends on `k`), then lowest terms; strict ascent once all entries are read. Every failure is `malformed`, so only the message depends on the order | 41 makes all of it `malformed` in point 2 |
| 5 | a JSON number that breaks the rule of section 2 (an integer of `2^53` or more, or a number with a fraction or an exponent such as `1.0`), as `g` or anywhere, `context` included | 2, 3, 10, 16.1, 41, 46 | refused when the file is read, by the JSON parser: `malformed` before the version, the member names, `requires` and the rule names are looked at, and the report has no `work`. So a file with such a number *and* another major version, an unknown member, an unknown feature or an unknown rule is `invalid` (`malformed`), never `unsupported`. qucert has done this since 0.1.0, for files of every version. **Settled** by 16.1 ("Reading the file comes before the order"), 41 and 46 as a MUST; the first text of 41 named a `g` of `2^53` or more among the failures of point 2, where qassert's reference checker met it, after the unknown rules | the rule of section 2 is for every JSON number of the file and is part of reading it ("parse" in section 10); nothing of a later part can relax it, and part I has no MUST that puts the version first |
| 6 | `sum_i deg(h_i)` in the work | 40.4 | over *all* entries, also those with `delta_i = 0` (which have no terms) | the formula sums over every `i`; the example `invalid/pp-not-constant.json` agrees (`W = 66`, with the degree of the hub of the entry whose difference is 0) |
| 7 | the limit on `T` | 40.4, 42 | inclusive (`T = 2^22` is allowed, `2^22 + 1` is not); `T` is a partial sum when it is over the limit (the sum stops); a refused step reports the work before it and its index (`failed_step`) | "`T <= 2^22`"; 41 on the reported work; 33 asks for the index for `resource_limit` |
| 8 | raising the limit on `T` | 34, 42 | `Limits.max_zx_pp_terms`, default `2^22`; like the other limits it can be raised, never lowered below the specified value by default | 34 allows options that raise limits; the MUSTs of 42 hold for the defaults |
| 9 | (A) for a step with an entry that is no vertex, a boundary vertex, or not a leaf, together with a later entry over the limit on `T` | 40.4, 41 | `invalid` (`rewrite_step`): all of (A) is decided before `T` is computed | 40.4, and "nothing is charged before all of (A) holds" |
| 10 | which `d_i` and which `e_i` | 40.2, 41 | `d_i` as held (reduced to `[0, 2)`), `delta_i` reduced modulo 2 again, `e_i` from `delta_i` in lowest terms | as settled in 41 |
| 11 | a `d_i` that is not dyadic | 30.2, 34 | cannot happen (every `d` of a phase is dyadic); if it did, an internal error (`unsupported`), not a verdict | 30.2 |
| 12 | the report | 33, 41 | no new member: `steps`, `work` and `failed_step` as for the seven rules | 41: "the reports of 33 are as there" |

Nothing in part IV was found unsound. The proof of 40.5 was followed step by
step, and the tests check its two directions independently: on random
diagrams with gadgets (hubs of phase 0 and `pi`, hubs joined to each other
or to the boundary, second leaves, gadgets on no spider and on equal sets,
leaves with radian parts, entries that name non-leaves, hubs, boundary
vertices and missing numbers), qucert accepts a step exactly when the
restated (A) holds and the phase polynomial is the same function of the
bits *by brute force over every assignment*, and then the tensor of the
diagram (`tests/zxeval.py`) is the same before and after with the factor 1.
Section 46 records two more things about condition (A) that qucert's tests
confirm (`tests/test_zx_pp.py`): the clause that no two hubs are joined is
necessary (two spiders that are each other's hub pass (B) vacuously, and
re-phasing both from 0 to `pi/4` changes the number they are from `sqrt(2)`
to `1.707 + 0.293i`), and the clause that two entries have different hubs
is implied by (B) for a step that changes a phase, and kept. Two remarks on
the text, neither of which affects a result:

- 42 said that the entries of a step that passes (A) are at most as many as
  the diagram has spiders; by 40.5 the `2j` leaves and hubs are distinct,
  so they are at most half as many. The text now says so (46).
- The JSON schema of 1.3 does not express that `zx-pp` needs minor version
  3 and a `pp` step, or the lowest terms and the ascent of the entries
  (a schema cannot); the text does, and qucert follows the text.

How 1.3 is tested (`tests/test_zx_pp.py`, `tests/zxpp.py`):

- soundness on random diagrams with gadgets, as above (thousands of steps,
  some hundreds that change a phase, each checked as a tensor); the
  criterion against (B) restated with fractions and against brute force on
  gadgets on up to 8 spiders with denominators up to `2^5`, and
  exhaustively on the nests of one and two spiders;
- the order of the tests and the work reported in each failure path: (A)
  (nothing charged, whatever the limits), `T` over the limit (nothing
  charged), the budget (the charge included), (B) (the charge included),
  and the combinations of two failures;
- the limit on `T` at the boundary (`T = 2^22` decided, `2^22 + 1` refused,
  and decided again with the limit raised), the closed form of `T` against
  `math.comb`, and `3^m - 2^m - 1` for the nests of 42;
- every malformed form of a step and of an entry (`k = 30`, `m = 2^(k+1)`,
  even `m`, booleans and strings, three or four elements, unsorted,
  repeated leaves) is `malformed` before the replay;
- the number rule is decided when the file is read (46): `2^53` or `1.0`
  in an entry or in `context`, together with another major version, an
  unknown member, an unknown feature, `zx-pp` in a 1.2 file, an unknown
  rule or an unknown member of `evidence`, is `malformed` without a `work`
  in the report, for the value in memory and for the bytes of the file;
  with `2^53 - 1` instead, each file gets the answer of its other fault;
- the version and feature matrix (1.0 to 1.4 files, with and without
  `zx-pp`, with and without a `pp` step), the detection of the feature on
  the JSON shape, and the 1.2 examples unchanged;
- hostile steps: hubs with 200000 neighbours and differences `pi / 2^29`,
  many entries that together go over the limit, are refused before anything
  is allocated (measured with `tracemalloc`), and 200000 entries that fail
  (A) in a certificate;
- every example of `docs/examples/v1.3` with its documented result, steps,
  `W`, failing step, a budget of `W` and `W - 1`, the answers of older
  versions, and its source files;
- end to end: a small search of the tests' own (`tests/zxpp.py`: the greedy
  rewriter of 1.2, then a `pp` step that sets the admissible gadgets to 0
  when the brute-force polynomial allows it) finds proofs for `c3x`, `c3z`,
  `c3y`, `c4x`, a `swap` with two controls and `c3x` with open controls
  against themselves, which qucert accepts (for `c3x` the same 35 steps and
  `W = 427` as qassert's example, found independently); their mutants (a
  leaf left at `pi/4`, a gadget left out, unsorted entries, the `pp` step
  dropped, version 1.2, `requires` without `zx-pp`, a false claim with the
  same steps) are rejected, and the search never proves a false claim.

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

`numpy` (in the `dev` extra) is used only by some tests (`tests/test_gates.py`
and a few others) for floating-point cross-checks; without it those tests are
skipped. It is never imported at run time. The tests of versions 1.2 and 1.3
do not need it.

## License

Apache-2.0
