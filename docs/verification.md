# The verification and refinement loop

OmegaGuard's rule is simple: **no number is trusted until it has passed a set
of deterministic physics checks.** When a check fails, the loop takes a
corrective action if one exists, and records the failure if not. Every check
and every action is written to a machine-readable audit log, and each
molecule ends with a verdict:

| Verdict | Meaning |
|---|---|
| **PASS** | Every check passed, or every problem found was fixed and the fix itself passed. |
| **WARN** | Usable, with stated caveats. At least one warning has no corrective action, e.g. an unbound anion. |
| **FAIL** | Do not use. A check failed and refinement could not recover. |

No language model or other learned component decides whether a number is
right. Every check is an explicit physical test with a numeric threshold.

---

## 1. Where the checks run

```mermaid
flowchart TD
    A[SMILES] --> B[RDKit ETKDG + MMFF94 geometry]
    B --> C["PBE and B3LYP baselines<br/>neutral, cation, anion"]
    C --> D["Tuning probe at the first ω<br/>stability + spin on all 3 states"]
    D --> E["Bounded search over ω<br/>minimize J²(ω)"]
    E --> F{"ω within 0.01 of<br/>a search bound?"}
    F -- yes --> G["Widen to [0.01, 1.2]<br/>search again"]
    G --> H
    F -- no --> H["Checkpoint at tuned ω<br/>stability + spin on all 3 states"]
    H --> I{"Any state had to be<br/>re-stabilized?"}
    I -- yes --> J["Mark that state 'sticky'<br/>re-tune ω on stable states<br/>(bound check again)"]
    J --> K["Checkpoint at re-tuned ω"]
    K --> L
    I -- no --> L["Tuning residual J<br/>anion boundness"]
    L --> M{"--basis-check?"}
    M -- yes --> N["Recompute at tuned ω in larger basis<br/>stability, spin, boundness again"]
    N --> O
    M -- no --> O["Verdict + gaps.csv + audit.jsonl"]
```

Every SCF calculation in that diagram goes through the convergence ladder
(check 1). The stage names below are the ones that appear in the audit log:

| Stage | What runs | Checks |
|---|---|---|
| `pbe`, `b3lyp` | Baseline functionals, three charge states | 1; plus 2 and 3 only with `--check-baselines` |
| `tuning_probe` | First ω of the search | 1, 2, 3 on all three states |
| `tuning` | Every later ω of a search, including a re-tune | 1; plus 2 on states marked sticky; 5a after the first search |
| `ot_final` | Three states at the tuned ω | 1, 2, 3; then 4 and 5b unless a re-tune follows |
| `retuning` | End of a re-tune search | 5a |
| `ot_retuned` | Three states after a re-tune | 1, 2, 3, then 4 and 5b |
| `basis_check` | Three states in the larger basis | 1, 2, 3, then 6 and 4 |

A stage label with a suffix, such as `ot_final:cation`, names the charge
state: `neutral` (*N*), `cation` (*N*−1) or `anion` (*N*+1).

## 2. The checks

### Check 1: SCF convergence (`scf_convergence`)

**What can go wrong.** Open-shell ions often stall or oscillate under plain
DIIS, especially far from the default ω.

**What the loop does.** Each rung of a solver ladder runs only if the last
one failed ([`solve`](../ot_rsh_gaps.py)):

| Rung | Settings |
|---|---|
| `diis` | Default DIIS, starting from the last converged density for this geometry, basis and charge |
| `diis_fresh_guess` | DIIS from a superposition-of-atoms guess |
| `level_shift_damping` | Level shift 0.3 Hartree, damping 0.5, up to 300 cycles |
| `second_order` | Newton (second-order) solver |

Convergence threshold: 10⁻⁸ Hartree, density fitting on. Each failed rung is
logged as WARN with action `"<rung> did not converge; escalating"`. Success
on a later rung is logged as PASS with `"converged with <rung>"`. If every
rung fails, a FAIL is logged and `ScfFailure` is raised; the molecule's row
in `gaps.csv` carries the error and the verdict FAIL.

**Seen in the evidence.** The PBE cation of maleic anhydride needed
`level_shift_damping` in every run.

### Check 2: wavefunction stability (`stability_internal`, `stability_external`)

**What can go wrong.** SCF finds a *stationary* point of the energy, which
is not necessarily a *minimum*. A saddle-point solution has the wrong energy
and the wrong orbitals, and nothing in a converged SCF output says so.

**What the loop does.** PySCF's stability analysis (`mf.stability`)
diagonalizes the orbital Hessian:

- **Internal** (all states): is there a lower solution of the same type
  (RKS→RKS, UKS→UKS)? If so, the SCF is re-converged from the stabilized
  orbitals, up to `stability_retries = 2` times; if it is still unstable,
  FAIL.
- **External** (closed-shell states only): is there a lower *unrestricted*
  solution? This signals diradical or multireference character, which the
  restricted picture cannot describe. It is logged as WARN with detail
  `"RKS->UKS instability"`; there is no automatic fix.

Three refinements were added after the maleic anhydride case study
([case-study.md](case-study.md)) showed they were needed:

1. **Stability probe.** The first ω of the search runs the full checks on
   all three states, so an unstable starting point is caught before tuning
   builds on it.
2. **Sticky stability.** A state found unstable once is re-checked at
   *every* later ω. Without this, plain SCF slid back to the saddle point at
   the next ω, even when started from the stable density.
3. **Re-tune on stable states.** If any state at the tuned-ω checkpoint had
   to be re-stabilized, ω was tuned against a saddle point. The loop logs
   `tuned_on_stable_states` WARN, runs the ω search again from the cached
   stable densities, and re-runs the checkpoint. If no state needs
   re-stabilizing the second time, `tuned_on_stable_states` is PASS, with the
   old and new ω recorded in `detail`. The discarded optimum (ω, J, and
   both gaps as the unstable state gave them) goes into the WARN's `detail`
   and into the `pre_retune_*` columns of `gaps.csv`, so the size of the
   error the loop prevented is on record.

**Re-convergence is itself checked.** The re-run from stabilized orbitals
first reuses the solver settings that converged the state originally. If
that stalls, the loop logs `scf_convergence` WARN and escalates: level shift
+ damping, then the second-order solver, both from the stabilized density.
If neither converges, `scf_convergence` FAIL and the molecule stops there.
An unconverged state is never passed on to stability analysis.

### Check 3: spin contamination (`spin_contamination`)

**What can go wrong.** The cation and anion are doublets (exact
⟨S²⟩ = 0.75). Large deviations mean the unrestricted solution mixes in
higher spin states, which makes its energy and orbitals unreliable.

**What the loop does.** At every checkpoint it logs |⟨S²⟩ − S(S+1)|. Above
`s2_deviation = 0.10` → WARN. In the evidence, all deviations are between
0.001 and 0.015.

### Check 4: anion boundness (`anion_bound`)

**What can go wrong.** If the anion's HOMO is above zero, the extra electron
is not bound. In a finite basis it is held only by the basis functions, so
the EA, and therefore ω, mostly reflects the basis set, not the molecule.

**What the loop does.** At the tuned ω: anion HOMO < 0 → PASS, otherwise
WARN with detail `"anion HOMO > 0: EA and omega are basis-set dependent"`.
It is logged under the stage that produced the final states (`ot_final` or
`ot_retuned`), and again under `basis_check` when a larger basis is used.
This is a WARN, not a FAIL: the number is well defined in its basis and
still useful, but it needs that caveat. Formaldehyde triggers it in both
bases: the anion HOMO is +1.49 eV in def2-SVP and still +0.58 eV in
def2-SVPD.

### Check 5: tuning quality (`omega_at_bound`, `tuning_residual_J`)

**What can go wrong.** (a) The optimizer returns a point at the edge of the
search window because the true minimum lies outside it. (b) The minimum of
J exists but is shallow and large, so the IP theorem is not actually
satisfied.

**What the loop does.**

- **5a `omega_at_bound`.** If the optimum is within `omega_edge = 0.01`
  bohr⁻¹ of either bound, log WARN, widen the window once from
  [0.05, 0.6] to [0.01, 1.2], and search again. Still at an edge → FAIL.
  This runs after every search, including a re-tune (logged under
  `retuning`). `test_refinement.py` provokes it on purpose.
- **5b `tuning_residual_J`.** J at the optimum ≤ 0.25 eV → PASS;
  ≤ 0.50 eV → WARN; otherwise FAIL.

**Note.** Check 5b alone is not enough. In the maleic anhydride case, tuning
against the saddle-point cation gave J = 0.22 eV, which *passes* 5b. Only
check 2 caught the problem.

### Check 6: basis convergence (`basis_convergence`, optional)

**What can go wrong.** The gap is still changing with basis size, so the
reported value is not converged.

**What the loop does.** With `--basis-check BASIS`, the three states are
recomputed at the tuned ω in the larger basis, and the eigenvalue gaps are
compared. A change above `basis_gap_ev = 0.10` eV → WARN. The
larger-basis states get the same stability and spin checks as the main
ones, and the anion is checked for boundness again, since diffuse functions
are exactly where an anion can change character. ω is *not* re-tuned in
the larger basis; this checks the gap at fixed ω.

## 3. Verdict logic

From [`verdict()`](../ot_rsh_gaps.py):

```text
FAIL  if any record has status FAIL
WARN  if any record has status WARN and no action
PASS  otherwise
```

A WARN that carries an `action` is a refinement step: escalate the solver,
re-converge, widen the bounds, re-tune. It is judged by the check that
follows it, not counted on its own. A WARN without an action is a caveat
that nothing could fix, and it stays on the verdict.

`gaps.csv` also records `n_warn`, `n_fail`, and `flags`, a `;`-separated list
of `check@stage` for every unresolved WARN or FAIL, e.g.
`anion_bound@ot_final;basis_convergence@basis_check`.

## 4. Thresholds

All thresholds live in one dataclass, [`Thresholds`](../ot_rsh_gaps.py):

| Field | Default | Used by |
|---|---|---|
| `s2_deviation` | 0.10 | Check 3 |
| `j_warn_ev` | 0.25 eV | Check 5b |
| `j_fail_ev` | 0.50 eV | Check 5b |
| `omega_edge` | 0.01 bohr⁻¹ | Check 5a |
| `basis_gap_ev` | 0.10 eV | Check 6 |
| `stability_retries` | 2 | Check 2 |

The same instance is passed through `study()`, `tune_omega()`,
`three_states()` and `solve()`, so a custom value reaches every check that
uses it.

## 5. The audit log

### `audit.jsonl`

One JSON object per line, one line per check or action, in the order they
happened:

| Field | Always present | Meaning |
|---|---|---|
| `time` | yes | Local time, ISO 8601 |
| `molecule` | yes | Key from `MOLECULES` |
| `stage` | yes | Stage, with `:neutral` / `:cation` / `:anion` for per-state checks |
| `check` | yes | One of the check names above |
| `status` | yes | `PASS`, `WARN` or `FAIL` |
| `value` | no | Measured value (rounded to 5 decimals); unit depends on the check |
| `threshold` | no | Threshold it was compared against |
| `action` | no | Corrective action taken |
| `detail` | no | Explanation, e.g. `"omega 0.4326 -> 0.3852"` |

Units of `value`: ω in bohr⁻¹ for `omega_at_bound` and
`tuned_on_stable_states`; eV for `tuning_residual_J`, `anion_bound` (the
anion HOMO) and `basis_convergence` (the gap change); dimensionless for
`spin_contamination`.

Example (from `evidence/run3_verified/audit.jsonl`):

```json
{"time": "2026-11-28T07:52:00", "molecule": "maleic_anhydride", "stage": "ot_final:cation", "check": "stability_internal", "status": "WARN", "action": "re-converging; checking this state at every omega from now on"}
{"time": "2026-11-28T08:09:39", "molecule": "maleic_anhydride", "stage": "ot_retuned", "check": "tuned_on_stable_states", "status": "PASS", "value": 0.38522, "detail": "omega 0.4326 -> 0.3852"}
```

Useful queries with [`jq`](https://jqlang.github.io/jq/):

```bash
# Everything that was not a clean PASS
jq -c 'select(.status != "PASS")' results/audit.jsonl

# Every corrective action the loop took
jq -r 'select(.action) | "\(.stage)\t\(.check)\t\(.action)"' results/audit.jsonl

# Spin contamination per checkpoint
jq -r 'select(.check == "spin_contamination") | "\(.stage)\t\(.value)"' results/audit.jsonl
```

### `audit.md`

A human-readable table of every record that is not a plain PASS (any WARN
or FAIL, and any record with an action or detail). The audit files are
rewritten after each molecule, so they stay current even if a later
molecule crashes.

### Console output

Only records that are not PASS, or that carry an action, are printed while
the run is in progress. Clean runs stay quiet.

## 6. What the loop does not check

Stating the boundaries is part of the verification:

- **Geometry quality.** Force-field geometries are used as given.
- **Basis-set completeness**, unless `--basis-check` is given, and even then
  only for the gap at a fixed ω.
- **Baseline stability.** PBE and B3LYP states are stability-checked only
  with `--check-baselines`. `gaps.md` says so when they were not, and
  `gaps.csv` records it in `baselines_checked`.
- **Global minimum.** Stability analysis proves a solution is a *local*
  minimum. A lower state in a different region of orbital space can still
  exist.
- **Multireference character**, beyond the RKS→UKS external-instability
  flag.
- **Piecewise linearity directly.** A cheap extra diagnostic would compare
  ε<sub>LUMO</sub>(*N*) with −*A*; all three states are already computed.
  See the roadmap in [value.md](value.md).
