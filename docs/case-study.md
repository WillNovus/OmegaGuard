# Case study: what the verification loop caught

All numbers on this page come from the files in [`evidence/`](../evidence).
The last section maps every headline number to its source file.

| Evidence | Molecule | What it shows |
|---|---|---|
| `run1_before_retune.log`, `run1_audit.jsonl` | Maleic anhydride | An earlier loop revision **detects** the bad ω but cannot fix it: WARN |
| `run3_verified.log`, `run3_verified/` | Maleic anhydride | The current loop **detects and fixes** it: PASS |
| `formaldehyde/` | Formaldehyde | Checks 4 and 6 fire on a molecule with an unbound anion: WARN |
| `test_refinement.log` | Formaldehyde | The ω-at-bound refinement detects and recovers a bad search window |

---

## 1. Maleic anhydride: a wrong ω that looked right

**Setup.** Maleic anhydride (C₄H₂O₃, 9 atoms), RDKit/MMFF94 geometry,
def2-SVP basis, LRC-ωPBE tuned over ω ∈ [0.05, 0.6] bohr⁻¹.

### What happened during tuning

The ω search was run twice: first as an unverified pipeline would run it,
then again after the loop found the problem. The J(ω) values from the two
passes, from `run3_verified.log`:

| ω (bohr⁻¹) | J, pass 1 (cation not checked) | J, pass 2 (cation kept stable) |
|---|---|---|
| 0.2601 | 0.968 eV | 0.968 eV |
| 0.3837 | | 0.063 eV |
| **0.3852** | | **0.062 eV ← optimum** |
| 0.3862 | | 0.062 eV |
| 0.3899 | 0.286 eV | 0.070 eV |
| 0.3950 | | 0.091 eV |
| 0.4316 | 0.222 eV | |
| **0.4326** | **0.222 eV ← apparent optimum** | |
| 0.4336 | 0.222 eV | |
| 0.4349 | 0.222 eV | |
| 0.4702 | 0.263 eV | 0.541 eV |

The two passes agree at ω = 0.26, where the cation was stable both times,
and disagree everywhere else. In pass 1, after the first ω, the cation's SCF
converged to a **saddle point**: a stationary solution of the Kohn–Sham
equations that is not a minimum and has too high an energy. Nothing in the
converged SCF output shows this. The curve is smooth, the minimum is clean,
and J = 0.22 eV is under the 0.25 eV acceptance threshold.

### Three versions of the answer

| | Unverified | Earlier loop (run 1) | Current loop (run 3) |
|---|---|---|---|
| Tuned ω (bohr⁻¹) | 0.433 | 0.433 | **0.385** |
| OT eigenvalue gap | 10.70 eV | 10.70 eV | **10.28 eV** |
| OT ΔSCF gap | 10.64 eV* | 10.25 eV | **10.24 eV** |
| J at optimum | 0.22 eV | 0.32 eV | **0.062 eV** |
| Check 5b (J ≤ 0.25 eV) | would PASS | WARN | PASS |
| Verdict | none | **WARN** | **PASS** |

\* Not printed in the evidence files; see [provenance](#provenance-of-every-headline-number).

- **Unverified.** The optimizer's answer, taken at face value. Every number
  looks reasonable, and the J check passes.
- **Earlier loop (run 1).** Stability analysis ran only at the final
  checkpoint. It found the cation unstable at ω = 0.433 and re-converged it
  to the stable solution. With the correct cation, J rose to 0.32 eV, so
  check 5b flagged WARN. That is honest, but not fixed: ω was still the one
  tuned against the saddle point.
- **Current loop (run 3).** The same detection, followed by refinement. The
  cation is marked "sticky" (stability-checked at every later ω), ω is
  re-tuned from the stable densities, and every state is re-checked at the
  new ω. Result: ω = 0.385, J = 0.062 eV, all checks PASS.

**Size of the error.** Δω = 0.047 bohr⁻¹ and an eigenvalue-gap error of
0.42 eV. For scale, a published ML model predicts tuned ω with a mean
absolute error of 0.005 bohr⁻¹ (Ju et al. 2021), so this one label error is
about 9× the model's mean error.

**What the ΔSCF gap shows.** With the correct cation, the ΔSCF gap barely
depends on ω (10.25 eV at ω = 0.433, 10.24 eV at 0.385). The eigenvalue gap
moves by 0.42 eV over the same range. A wrong ω mostly corrupts the
eigenvalues, which are the numbers OT-RSH is used for.

### Timeline of the verified run

From `evidence/run3_verified/audit.jsonl`. The run started at about
07:43:55 and took 25 min 44 s.

| Time | Stage | Event |
|---|---|---|
| 07:44:16–07:44:45 | `pbe:cation` | DIIS fails twice; converges with level shift + damping (**check 1**) |
| 07:46:06–07:47:59 | `tuning_probe` | At ω = 0.26 all three states are stable; ⟨S²⟩ deviations 0.009 and 0.007 (**checks 2, 3**) |
| 07:50:10 | `tuning` | Search ends at ω = 0.4326, not at a bound (**check 5a** PASS) |
| 07:52:00 | `ot_final:cation` | **Cation internally unstable.** Re-converged and marked sticky (**check 2**) |
| 07:54:35 | `ot_final` | `tuned_on_stable_states` WARN → re-tune ω |
| 07:57:09 | `tuning:cation` | At ω = 0.39, SCF slides back to the saddle point even from the stable density; the sticky check catches it and re-converges |
| 08:07:03–08:09:39 | `ot_retuned` | All three states stable at ω = 0.3852; `tuned_on_stable_states` PASS (`omega 0.4326 -> 0.3852`) |
| 08:09:39 | `ot_final` | J = 0.062 eV (**check 5b** PASS); anion HOMO −1.24 eV, bound (**check 4** PASS) |

Two design lessons came out of this run and are now built into the loop:

1. **One stability probe is not enough.** The cation was stable at the
   probe ω (0.26) and became a problem only at larger ω. Stability depends
   on ω.
2. **Re-converging once is not enough.** Even when started from the stable
   density, plain SCF fell back to the saddle point at the next ω, which is
   why a state found unstable once is checked at every ω after that.

### Cost

The search that produced the wrong answer finished about 6.3 min into the
run. An unverified pipeline would have stopped after one more evaluation, at
roughly 7–8 minutes. Detecting and fixing the problem took the total to
25.7 min, about 3–4× as long, for a result that is right instead of wrong.

## 2. Formaldehyde: an honest WARN

**Setup.** def2-SVP, with a basis-convergence check in def2-SVPD. 46 s in
total. Files: `evidence/formaldehyde/`.

| Quantity | Value |
|---|---|
| PBE eigenvalue / ΔSCF gap | 3.49 / 12.54 eV |
| B3LYP eigenvalue / ΔSCF gap | 5.95 / 12.58 eV |
| Tuned ω | 0.463 bohr⁻¹ (J = 0.111 eV, PASS) |
| OT eigenvalue / ΔSCF gap | 12.52 / 12.49 eV |
| OT IP / EA | 10.91 / **−1.58** eV |
| Anion HOMO at tuned ω | **+1.49 eV** |
| Eigenvalue gap in def2-SVPD | 12.30 eV (Δ = **0.22 eV**) |

Every stability and spin check passed (⟨S²⟩ deviations ≤ 0.011), and the
tuning itself is clean. But:

- **Check 4 → WARN.** The anion HOMO is positive and the EA is negative:
  the extra electron is not bound. In a finite basis set the "anion" is an
  artifact of the basis, so the EA, and the ω tuned to it, mostly reflect
  the basis set.
- **Check 6 → WARN.** Adding diffuse functions (def2-SVPD) moves the gap by
  0.22 eV, more than the 0.10 eV threshold. This is the same physics: an
  unbound electron spreads into whatever diffuse functions are available.

**Verdict: WARN**, with flags
`anion_bound@ot_final;basis_convergence@basis_check`. The result is not
thrown away (the IP side of the tuning is fine), and it is not passed off as
clean either. This is the intended behavior for physically difficult cases.

## 3. `test_refinement.py`: provoking a bad search window

The test checks that check 5a detects an optimum stuck at a search bound
and recovers from it. From `evidence/test_refinement.log`:

1. Tune formaldehyde normally: reference ω = **0.4628** bohr⁻¹.
2. Tune again in a window that ends 0.10 below that: [0.05, 0.3628].
3. The search ends at ω = 0.3610, within 0.01 of the upper bound →
   `omega_at_bound` WARN, window widened to [0.01, 1.2].
4. The widened search finds ω = **0.4635** → `omega_at_bound` PASS.
5. Recovered vs reference: |Δω| = 0.0007, within the test's 0.01
   tolerance. **PASS.** (1 min 47 s)

## Provenance of every headline number

| Number | Value | Source |
|---|---|---|
| Unverified ω | 0.4326 | `run1_audit.jsonl` (`omega_at_bound`), and the tuning trace in `run1_before_retune.log` |
| Unverified eigenvalue gap | 10.70 eV | `run1_before_retune.log`, final line. The neutral is unaffected by the cation's instability |
| Unverified J | 0.2216 eV | Tuning trace at ω = 0.4326, both run logs |
| Unverified ΔSCF gap | 10.64 eV | **Not in the evidence files** (see below) |
| Run-1 J after re-stabilizing | 0.319 eV | `run1_audit.jsonl` (`tuning_residual_J`) |
| Run-1 ΔSCF gap | 10.25 eV | `run1_before_retune.log`, final line |
| Verified ω, gaps, IP, EA, J | 0.3852; 10.275, 10.237, 11.424, 1.187 eV; 0.0619 eV | `run3_verified/gaps.csv` |
| Formaldehyde numbers | as above | `formaldehyde/gaps.csv`, `formaldehyde/audit.jsonl` |
| Refinement test | 0.4628 → 0.4635 | `test_refinement.log` |

**About the 10.64 eV value.** It is the ΔSCF gap computed with the
saddle-point cation at ω = 0.433, which no evidence file prints. It is
consistent with the logged data: only the cation changes between the
unverified and re-stabilized evaluations, so
J²<sub>unverified</sub> − J²<sub>stable</sub> must equal 2*xd* + *d*², where
*d* is the shift in the IP. With *d* = 10.64 − 10.25 = 0.39 eV, the logged J
values (0.2216 and 0.3190 eV) give a self-consistent solution with an
implied EA of ≈ 1.2 eV, close to the 1.19 eV found at the tuned ω. Consistent
is not the same as recorded, though. A future version should log the
pre-stabilization energies so the number can be traced directly.

**Code revisions.** Run 1 used an earlier revision of the loop (no
stability probe, no sticky checks, no re-tune). Run 3, the formaldehyde run
and the refinement test match the current logic. See the provenance notes in
[known-issues.md](known-issues.md#evidence-provenance-notes).

## Reproduction

On 2026-12-17 the committed code was re-run on a different machine, in a
fresh virtual environment: Linux, Python 3.11.8, PySCF 2.15.1,
RDKit 2026.09.3, SciPy 1.17.1, NumPy 2.4.6.

| Run | Compared against `evidence/` | Result |
|---|---|---|
| Maleic anhydride (def2-SVP) | `run3_verified/gaps.csv`, `gaps.md`, `audit.md` | Byte-identical |
| | `run3_verified/audit.jsonl`, timestamps removed | Identical: same instability at ω = 0.4326, same re-tune to 0.3852, PASS |
| | Console tuning trace | Identical: every ω and J to 4 decimals, both passes |
| Formaldehyde (def2-SVP, basis check def2-SVPD) | `gaps.csv`, `audit.md` | Byte-identical |
| | `audit.jsonl`, timestamps removed | Identical, record for record |
| `test_refinement.py` | Log, timing lines removed | Identical: every ω and J to 4 decimals; PASS |

The geometry is deterministic (fixed RDKit seed), and so is the whole
pipeline, so results can be checked exactly rather than to a tolerance.
Wall times on that machine (124 min for maleic anhydride, 13.5 min for
formaldehyde, 27 min for the test) were inflated by other jobs and are not
a benchmark.

To repeat the check:

```bash
python ot_rsh_gaps.py --molecules formaldehyde --basis def2-svp \
    --basis-check def2-svpd --out repro
diff evidence/formaldehyde/gaps.csv repro/gaps.csv
diff <(jq -c 'del(.time)' evidence/formaldehyde/audit.jsonl) \
     <(jq -c 'del(.time)' repro/audit.jsonl)
```
