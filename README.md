# qucert

An independent checker for [qassert](https://github.com/cB-Sigma/qassert)
proof certificates. qucert checks certificates in the qcert format, version 1.x
(spec: [docs/certificates.md](https://github.com/cB-Sigma/qassert/blob/main/docs/certificates.md)).
The tool is named qucert; the certificate format, and its `qcert_version` field, keep
the name qcert.

A certificate is a JSON file holding one or two gate lists and one claim about
them ("this circuit prepares that state within `atol`", "these two circuits
implement the same unitary"). qassert writes one with
[`--certificate PATH`](https://github.com/cB-Sigma/qassert#proof-certificates)
(`qassert state ... --certificate proof.json`, `qassert equiv ... --certificate proof.json`).
`qucert` re-verifies the claim with exact integer arithmetic. It was written
from the format specification alone and shares no code with qassert: the
point is a second implementation of the arithmetic.

- Pure Python >= 3.11, standard library only, no dependencies.
- Everything is integers, rationals, JSON and SHA-256. No floats anywhere.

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
| 1 | `invalid`: malformed, inconsistent, or the claim is not proven (reason codes `malformed`, `hash_mismatch`, `source_mismatch`, `angle_rule`, `ring_order`, `not_proven`) |
| 2 | `unsupported`: newer version or extension, or a resource limit; says nothing about the claim |
| 3 | the checker could not run (unreadable file, bad usage) |

With several files the exit code is the worst one (3, then 1, then 2, then 0).

```python
import qucert

result = qucert.check("cert.json")      # a path, bytes, or a parsed JSON object
result.status      # "valid" | "invalid" | "unsupported"
result.reason      # reason code, None when valid
result.report      # scope, ring_order, delta, tau, circuit hashes, ...
```

## What it checks (trust model)

The specification (section 1) separates three statements:

| | statement | checked by qucert? |
|---|---|---|
| S1 | The claim holds for the gate lists `E` in the certificate. | Yes, by exact arithmetic in `Z[1/2][zeta_N]`. This is the proof. |
| S2 | Each angle that came from a float is that float read under the stated rule, and the float circuit `F` is within `delta` of `E` in operator norm; with scope `float`, the claim holds for `F` too. | Yes, with rational arithmetic and bounds on pi. |
| S3 | `F` is the user's source circuit (gate definitions expanded, measurements stripped, layout undone). | **No.** The certificate binds itself to the source by SHA-256 only; `--source` compares hash and size. |

So `valid` means: the gate lists *in this file* satisfy (or violate) the
stated criterion at the stated tolerance; with scope `float`, also when the
angles are the recorded doubles instead of the exact `pi*m/2^k` values. It
does **not** mean that those gate lists are a faithful lowering of the source.
qucert trusts only its own code, Python's integers, its JSON parser and
`hashlib`; no number in the certificate is trusted, and wrong evidence (a
phase, a witness) makes a certificate `invalid`, never wrongly `valid`.

## Layout

| module | role | spec |
|---|---|---|
| `jsonio.py` | strict JSON parsing, RFC 8785 canonical form, SHA-256 | 2, 11 |
| `num.py` | Integer / Rational / Float64 encodings, pi bounds, the angle rule | 3, 5 |
| `ring.py` | arithmetic in `Z[1/2][zeta_N]`, exact sign decisions | 6, 7 |
| `gates.py` | circuit parsing, the 20-gate vocabulary, exact simulation | 4, 6 |
| `claims.py` | `state` and `equivalence` claims, every evidence form, `delta`/`tau` | 8, 9 |
| `checker.py` | the procedure in order; results and report | 2, 10, 12 |
| `cli.py` | command line | 10 |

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

An internal error is reported as `unsupported` with reason `internal_error`.

## Reading of the specification

Where the specification leaves a choice, qucert takes the stricter one:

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
