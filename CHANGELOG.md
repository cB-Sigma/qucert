# Changelog

## 0.3.0 (2026-12-28)

- Check qucert format 1.3 (part IV of the specification, sections 39 to 42):
  the rule `pp` of evidence `zx-rewrite`, *phase-polynomial rewriting*. One
  step gives the leaves of any number of phase gadgets new phases when the
  phase polynomial stays the same function of the bits of their spiders
  modulo `2 pi`; condition (B), that every coefficient `c_M` is an even
  integer, is decided on integers. Spider nests (`c3x` against itself, the
  Grover diffusion with another target) now have certificates.
- The feature `zx-pp` in `requires` of a file with minor version 3 or
  higher, detected from the JSON shape of the steps as section 39.1 says. In
  files with minor version 1 or 2 it is an unknown feature (`unsupported`,
  `feature`), and in a file with minor version 2 a step `pp` is an unknown
  rule (`unsupported`, `rewrite_rule`), as before.
- New limit (section 42): `Limits.max_zx_pp_terms` (2^22), the terms `T` of
  one `pp` step, computed in closed form before any set is formed and tested
  before the step is charged; the work of a `pp` step is
  `1 + sum_i deg(h_i) + T` under the same `work_budget`.
- The clarifications within 1.3 (section 46 of the specification) need no
  change in qucert. The one point on which qucert and qassert's reference
  checker gave different results is settled as qucert has read it since
  0.1.0: a JSON number that breaks the rule of section 2 (an integer of
  `2^53` or more, a number with a fraction or an exponent) makes the file
  `invalid` (`malformed`) when it is read, before the version, an unknown
  member, an unknown feature or an unknown rule is looked at, and the report
  of such a file has no `work`. New tests for exactly that
  (`tests/test_zx_pp.py`), and the new example
  `v1.3/invalid/number-and-unknown-rule.json`.
- README: the readings of part IV ("Reading of the specification", 1.3),
  with reading 5 (the number rule) marked as settled by sections 16.1, 41
  and 46; the limits and timings of `pp`.
- The emitted examples in `tests/data/examples` are those of qassert 0.6.0
  (the generator version in them and the hash over it; nothing else).
- `CITATION.cff`: how to cite qucert (releases are archived with a DOI from
  this one on). A test keeps its version equal to the package's.
- Behaviour on 1.0, 1.1 and 1.2 files is unchanged.

## 0.2.0 (2026-12-27)

- Check qucert format 1.2 (part III of the specification, sections 29 to 34):
  evidence `zx-rewrite`, an equivalence up to a global phase proven by a
  derivation in the ZX calculus. qucert builds the diagram of "`a`, then the
  inverse of `b`" itself by the fixed translation of section 31, replays the
  steps (`id`, `lc`, `pivot`, `unfuse`, `gf`, `neg`, `copy`), testing each
  rule's condition exactly on phases `(r, d)`, and accepts when the identity
  diagram is left. Wide circuits (up to 16384 qubits) and source texts
  (section 22) work with it. New module `zx.py`.
- The feature `zx-rewrite` in `requires` of a file with minor version 2 or
  higher. Files with minor version 1 are answered as before: `zx-rewrite` is
  an unknown feature there (`unsupported`, `feature`).
- New reason codes: `invalid` (`rewrite_step`) and `unsupported`
  (`rewrite_rule`).
- New limits (section 34): `Limits.max_zx_steps`, `Limits.max_zx_spiders`
  and `Limits.max_zx_edges` (each 2^22); the work `W` of section 34 under the
  same `work_budget`. The two limits on the size of a diagram bound the
  memory of a check, which the work does not: an `lc` or a `pivot` on a
  spider with `k` neighbours can make `k^2 / 2` edges for `k` gates. The
  number of spiders is limited at any time (the vertices of `unfuse` count),
  and the number of edges a step would leave is computed and tested before
  the step is applied, so a step that is refused allocates nothing.
- The report of a `zx-rewrite` check has `steps`, `translation_vertices`,
  `final_spiders` and, for a step that does not apply or at which a limit
  is met, `failed_step`.
- The clarifications within 1.2 (section 38 of the specification) are
  implemented: the gate set is decided for the whole gate list before the
  translation; the order of checks of section 29.1 (hashes before anything
  looks into `evidence`; `requires` with the circuits); `gf` on two spiders
  that are each other's hub. Of these only the size limits changed qucert's
  behaviour during the development of 0.2.0.
- README: the readings of part III that qucert took ("Reading of the
  specification", 1.2) and how section 38 settled each.
- Behaviour on 1.0 and 1.1 files is unchanged.

## 0.1.0 (2026-12-27)

- First release. Checks qucert format 1.0 (evidence `recompute`, `phase`,
  `row_phases`, `witness`: exact simulation in `Z[1/2][zeta_N]`) and 1.1
  (angles in radians, wide circuits, evidence `interval`, `symbolic`,
  `stabilizer-tableau`, `phase-polynomial`, and the source text profile
  `qasm2-flat`), following the settled 1.1 specification (section 28).
- Standard library only; no floats in any decision; the limits and the work
  budget of sections 11 and 23; three-valued results.
