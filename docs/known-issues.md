# Known issues

Findings from a code review of `ot_rsh_gaps.py` (December 2026), most
important first. None of them changes the verified headline result (maleic
anhydride, ω = 0.385 bohr⁻¹, PASS), but several weaken the guarantee the
verification loop makes, which is that no number goes unchecked.

| # | Issue | Effect | Severity |
|---|---|---|---|
| 1 | Tuning plot mixes the two tuning passes | Misleading figure in the evidence | High: visible |
| 2 | Re-convergence after an instability is not checked for convergence | A non-converged state could pass silently | High: correctness |
| 3 | Custom thresholds do not reach the SCF checks | `s2_deviation` and `stability_retries` cannot be changed | Medium: latent |
| 4 | ω-at-bound is not re-checked after a re-tune | An edge optimum after a re-tune goes unflagged | Medium |
| 5 | Basis check has no stability or boundness checks | The larger-basis gap is less verified than the main one | Medium |
| 6 | Post-tuning checks are always labelled `ot_final` | The audit log misattributes results from `ot_retuned` | Low: cosmetic |
| 7 | Baselines are unverified by default, but shown next to verified numbers | A reader may assume PBE/B3LYP passed the same checks | Low: documentation |
| 8 | Module-level caches persist across calls | Library results can depend on call order | Low: design |
| 9 | Dead `else` branch in the stability loop | None | Trivial |
| 10 | No fast unit tests or CI | Regressions in verdict logic go unnoticed | Process |

---

### 1. Tuning plot mixes the two tuning passes

[`ot_rsh_gaps.py:340`](../ot_rsh_gaps.py#L340), [`:383`](../ot_rsh_gaps.py#L383),
[`:393`](../ot_rsh_gaps.py#L393)

`trace` is created once per `tune_omega` call. When the loop re-tunes,
`search()` appends the second pass to the same list, and the function
returns `sorted(trace)`. `tuning.png` then draws one line through points
from two different J(ω) curves: one computed against the saddle-point
cation, one against the stable cation.

You can see this in `evidence/run3_verified/tuning.png`: vertical jumps at
ω = 0.390 (J = 0.29 and 0.07 eV) and ω = 0.470 (J = 0.26 and 0.54 eV).

**Fix:** record a pass index with each point, or reset `trace` before the
re-tune. Plot the final pass, and optionally the discarded pass as a dashed
line.

### 2. Re-convergence after an instability is not checked for convergence

[`ot_rsh_gaps.py:270`](../ot_rsh_gaps.py#L270)

After a stability failure, the SCF is re-run from the stabilized orbitals
(`mf.kernel(dm0=dm)`), and the result is accepted without checking
`mf.converged`. The rerun uses whichever solver rung succeeded first, often
plain DIIS, which is exactly what struggles on these states. If it does not
converge, stability analysis then runs on an unconverged solution and may
even pass.

**Fix:** check `mf.converged` after the rerun; on failure, escalate through
the remaining ladder rungs or log `scf_convergence` FAIL.

### 3. Custom thresholds do not reach the SCF checks

[`ot_rsh_gaps.py:204`](../ot_rsh_gaps.py#L204), [`:330`](../ot_rsh_gaps.py#L330)

`solve()` takes `thr: Thresholds = Thresholds()`, but `three_states()` never
passes one. The spin-contamination threshold and the number of stability
retries are therefore always the defaults, whatever `Thresholds` instance
the caller made. The CLI uses defaults, so current results are unaffected.

**Fix:** add `thr` to `three_states()` and pass it through every call site.
This also avoids a dataclass instance as a default argument.

### 4. ω-at-bound is not re-checked after a re-tune

[`ot_rsh_gaps.py:383`](../ot_rsh_gaps.py#L383)

The edge check (5a) runs after the first search only. The re-tune calls
`search(*bounds)` again, and its result is not checked against the bounds.

**Fix:** factor the edge check and widening into a helper and call it after
every search.

### 5. Basis check has no stability or boundness checks

[`ot_rsh_gaps.py:460`](../ot_rsh_gaps.py#L460)

The larger-basis states are computed with `final=False`: convergence ladder
only, with no stability analysis, no spin check and no anion-boundness
check. A larger diffuse basis is precisely where anion states are most
likely to change character.

**Fix:** use `final=True` for the basis check, and log `anion_bound` for the
larger basis too.

### 6. Post-tuning checks are always labelled `ot_final`

[`ot_rsh_gaps.py:437`](../ot_rsh_gaps.py#L437), [`:442`](../ot_rsh_gaps.py#L442)

`tuning_residual_J` and `anion_bound` are logged with stage `ot_final` even
when the values come from the re-tuned states (`ot_retuned`). In
`evidence/run3_verified/audit.jsonl`, J = 0.062 eV is recorded under
`ot_final`, but J at the original `ot_final` ω would have been different.

**Fix:** have `tune_omega` return the stage name of its final states and
use it.

### 7. Baselines are unverified by default, but shown next to verified numbers

[`ot_rsh_gaps.py:423`](../ot_rsh_gaps.py#L423)

PBE and B3LYP states get stability and spin checks only with
`--check-baselines`, to save time. The verdict column in `gaps.md` and the
`[PASS]` label in `gaps.png` sit next to these numbers, so a reader may
assume they passed the same checks.

**Fix:** either mark baseline columns as unverified in the outputs, or
include a `baselines_checked` column.

### 8. Module-level caches persist across calls

[`ot_rsh_gaps.py:173-175`](../ot_rsh_gaps.py#L173-L175)

`_DM_CACHE` (starting densities) and `_STICKY_STABILITY` (states to
re-check) are global. That is intentional and a large speed-up within one
molecule. But when the module is used as a library, the starting guess and
the set of stability-checked states depend on what ran before in the same
process. The cache key also omits the functional and ω, so PBE densities
seed B3LYP and LRC-ωPBE. That is fine as a starting guess, but worth
knowing.

**Fix:** move both caches onto a context object passed through `study()`, or
provide a `reset_caches()` helper.

### 9. Dead `else` branch in the stability loop

[`ot_rsh_gaps.py:273-274`](../ot_rsh_gaps.py#L273-L274)

Every iteration of the retry loop ends in `break` (stable, or out of
retries), so the `for … else` branch never runs. Harmless, but it suggests
a code path that does not exist.

### 10. No fast unit tests or CI

`test_refinement.py` is a valuable integration test, but it needs PySCF and
about two minutes. `verdict()`, `AuditLog.write()` and the `ThreeStates`
arithmetic are pure Python and could be unit-tested in milliseconds, with no
quantum chemistry, on every push.

---

## Evidence provenance notes

These are not code defects, but they matter for a project whose point is
traceability:

- `evidence/run1_before_retune.log` and `run1_audit.jsonl` come from an
  **earlier revision** of the loop: no stability probe, no sticky stability,
  no automatic re-tune. That is the point of keeping them: they show what the
  earlier loop reported.
- `evidence/run1_before_retune.log` ends at `== benzene (def2-svp) ==`. That
  run was stopped before benzene finished.
- The audit table printed at the end of `evidence/run3_verified.log` lacks
  the final `tuned_on_stable_states` PASS row that
  `evidence/run3_verified/audit.md` contains. The `.md` file was produced by
  a slightly later revision of `AuditLog.write()` (from the same JSONL
  records). The current code prints that row and reproduces the committed
  `audit.md` byte for byte.
- The "unverified" ΔSCF gap of 10.64 eV quoted in the README is **not
  printed in any evidence file**. It is consistent with the logged J values,
  but cannot be re-derived from them alone; see
  [case-study.md](case-study.md#provenance-of-every-headline-number).
