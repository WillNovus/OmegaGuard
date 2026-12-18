# Known issues

Findings from a code review of `ot_rsh_gaps.py` (December 2026), and how
each was fixed. Each finding weakened the loop's promise that no number goes
unchecked, so each fix is guarded by a test that fails if the bug comes back
(checked by putting the bugs back in and running the tests).

| # | Issue | Status | Guarded by (in `tests/`) |
|---|---|---|---|
| 1 | Tuning plot mixed the two tuning passes | Fixed | `test_unstable_state_at_the_optimum_triggers_a_retune` |
| 2 | Re-convergence after an instability was not checked for convergence | Fixed | `test_stalled_reconvergence_escalates_instead_of_passing`, `test_reconvergence_that_never_converges_fails` |
| 3 | Custom thresholds did not reach the SCF checks | Fixed | `test_three_states_passes_thresholds_to_every_state`, `test_thresholds_reach_every_scf_call`, `test_custom_*_are_respected` |
| 4 | ω-at-bound was not re-checked after a re-tune | Fixed | `test_retune_also_checks_the_search_bounds` |
| 5 | Basis check had no stability or boundness checks | Fixed | Regression run (formaldehyde, see [case-study.md](case-study.md#after-the-fixes)) |
| 6 | Post-tuning checks were always labelled `ot_final` | Fixed | `test_unstable_state_at_the_optimum_triggers_a_retune` |
| 7 | Unverified baselines shown next to verified numbers | Fixed | `test_gaps_md_says_when_baselines_were_not_stability_checked` |
| 8 | Module-level caches persisted across calls | Fixed | `test_reset_caches_forgets_sticky_states` |
| 9 | Dead `else` branch in the stability loop | Removed | – |
| 10 | No fast unit tests or CI | Fixed | 29 tests; GitHub Actions on every push and pull request |

---

### 1. Tuning plot mixed the two tuning passes

**Was:** when the loop re-tuned, the second search appended its points to
the first search's list, and `tuning.png` drew one line through both. The
two passes are different J(ω) curves (one computed on a saddle-point cation,
one on the stable cation), which produced the vertical jumps in
`evidence/run3_verified/tuning.png` at ω = 0.390 and 0.470. Compare
`evidence/after_fixes/maleic_anhydride/tuning.png`.

**Fix:** `tune_omega()` returns a `Tuning` record whose points are tagged
with their pass. The plot draws the final pass as a solid line, and a
discarded pass as a separate, faded dashed line.

### 2. Re-convergence after an instability was not checked for convergence

**Was:** after a stability failure, the SCF was re-run from the stabilized
orbitals and the result was accepted without checking `mf.converged`. An
unconverged state could then pass stability analysis.

**Fix:** `_reconverge()` checks convergence. If the re-run stalls, it
escalates (level shift + damping, then the second-order solver, both from
the stabilized density), logging each step under `scf_convergence`. If
nothing converges: FAIL. The first re-run attempt is unchanged, so results
that were already right are identical.

### 3. Custom thresholds did not reach the SCF checks

**Was:** `three_states()` never passed its `Thresholds` to `solve()`, so
`s2_deviation` and `stability_retries` were always the defaults.

**Fix:** the instance is passed through `study()`, `tune_omega()`,
`three_states()` and `solve()`. The default argument is now `None` instead of
a shared dataclass instance.

### 4. ω-at-bound was not re-checked after a re-tune

**Was:** check 5a ran after the first search only.

**Fix:** every search goes through the same bound check, logged under
`tuning` or `retuning`. An optimum at the edge of the widest window is a
FAIL.

### 5. Basis check had no stability or boundness checks

**Was:** larger-basis states got the convergence ladder only.

**Fix:** they get stability and spin checks like the main basis, and the
anion is checked for boundness again under `basis_check`. Diffuse functions
are exactly where an anion's character can change.

**Effect on the evidence:** formaldehyde's anion is still unbound in
def2-SVPD (HOMO +0.58 eV, down from +1.49 eV in def2-SVP), so the re-run
gains a third WARN, `anion_bound@basis_check`. All six new stability and spin
records pass.

### 6. Post-tuning checks were always labelled `ot_final`

**Was:** `tuning_residual_J` and `anion_bound` were logged under `ot_final`
even when the values came from the re-tuned states.

**Fix:** `ThreeStates` carries the stage it came from, and both checks are
logged under it (`ot_final` or `ot_retuned`).

### 7. Unverified baselines shown next to verified numbers

**Was:** PBE and B3LYP states are stability-checked only with
`--check-baselines`, but nothing in the outputs said so.

**Fix:** `gaps.md` adds a note when the baselines were checked for SCF
convergence only, and `gaps.csv` has a `baselines_checked` column.

### 8. Module-level caches persisted across calls

**Was:** cached densities and sticky-stability flags survived between
calls, so library results could depend on what ran earlier in the process.

**Fix:** `study()` calls the new `reset_caches()` at the start of each
molecule. Within one molecule the caches are kept: they are a large
speed-up, and the sticky flags are part of the verification.

### 9. Dead `else` branch in the stability loop

Removed when the loop was restructured.

### 10. No fast unit tests or CI

**Fix:** `tests/` holds 29 pytest tests. Most drive the solver ladder,
stability loop and tuning logic with scripted fake SCF objects and analytic
J(ω) curves, so failures are provoked on demand and run in milliseconds.
One test runs real PySCF on water to catch API changes between versions.
`.github/workflows/tests.yml` runs them on Python 3.10 and 3.12.
`test_refinement.py` remains the integration test.

---

## Still open

These are boundaries of the method rather than bugs; see
[verification.md](verification.md#6-what-the-loop-does-not-check):

- ω is not re-tuned in the larger basis; the basis check tests the gap at a
  fixed ω.
- Stability analysis proves a *local* minimum only.
- No single-call, structured verifier interface yet (needed for agentic use;
  see [value.md](value.md#what-omegaguard-needs-before-agents-use-it)).

## Evidence provenance notes

These are not code defects, but they matter for a project whose point is
traceability:

- The original files in `evidence/` were produced **before** these fixes.
  They stay as they are, as a historical record. `evidence/after_fixes/`
  holds the same runs with the fixed code: every shared number is identical
  ([comparison](case-study.md#after-the-fixes)).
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
  records). The pre-fix code prints that row and reproduces the committed
  `audit.md` byte for byte.
- The "unverified" ΔSCF gap of 10.64 eV quoted in the README was not
  printed by the code that produced runs 1 and 3. **Resolved:** the fixed
  code logs the optimum a re-tune discards, and
  `evidence/after_fixes/maleic_anhydride/gaps.csv` records it
  (`pre_retune_dscf_gap_eV` = 10.636); see
  [case-study.md](case-study.md#provenance-of-every-headline-number).
