# Changelog

## 0.2.0 (unreleased)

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
- New limits (section 34): `Limits.max_zx_steps` and `Limits.max_zx_spiders`
  (both 2^22); the work `W` of section 34 under the same `work_budget`.
- The report of a `zx-rewrite` check has `steps`, `translation_vertices`,
  `final_spiders` and, for a step that does not apply, `failed_step`.
- README: the readings of part III that qucert takes ("Reading of the
  specification", 1.2).
- Behaviour on 1.0 and 1.1 files is unchanged.

## 0.1.0 (2026-12-27)

- First release. Checks qucert format 1.0 (evidence `recompute`, `phase`,
  `row_phases`, `witness`: exact simulation in `Z[1/2][zeta_N]`) and 1.1
  (angles in radians, wide circuits, evidence `interval`, `symbolic`,
  `stabilizer-tableau`, `phase-polynomial`, and the source text profile
  `qasm2-flat`), following the settled 1.1 specification (section 28).
- Standard library only; no floats in any decision; the limits and the work
  budget of sections 11 and 23; three-valued results.
