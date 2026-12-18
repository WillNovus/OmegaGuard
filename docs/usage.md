# Usage

## Install

Python 3.10 or newer.

Tested on 2026-12-17 with Python 3.11, PySCF 2.15.1, RDKit 2026.09.3,
SciPy 1.17.1, NumPy 2.4.6 and Matplotlib 3.11.2. Those versions reproduce
the committed evidence exactly: the original runs with the code as first
committed, and `evidence/after_fixes/` with the current code
([details](case-study.md#reproduction)).

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

PySCF runs on Linux and macOS. On Windows, use WSL.

## Command line

```bash
python ot_rsh_gaps.py [--molecules NAME ...] [--basis BASIS]
                      [--basis-check BASIS] [--check-baselines]
                      [--quick] [--out DIR]
```

| Option | Default | Meaning |
|---|---|---|
| `--molecules` | the default set | One or more keys from the molecule table below |
| `--basis` | `def2-svpd` | Main basis set. Anions need diffuse functions, so prefer a `…D` basis |
| `--basis-check BASIS` | off | Recompute the gap at the tuned ω in a larger basis (check 6), e.g. `def2-tzvpd` |
| `--check-baselines` | off | Also run stability and spin checks on PBE and B3LYP (roughly doubles their cost) |
| `--quick` | off | Maleic anhydride + benzoquinone, and switch the default basis to `def2-svp` |
| `--out` | `results` | Output directory |

### Built-in molecules

| Key | SMILES | Sets | Notes |
|---|---|---|---|
| `formaldehyde` | `C=O` | | Tiny (~1 min). Unbound anion: exercises check 4 |
| `maleic_anhydride` | `O=C1OC(=O)C=C1` | default, quick | The case study: unstable cation during tuning |
| `benzoquinone` | `O=C1C=CC(=O)C=C1` | default, quick | Bound anion, strong acceptor |
| `tcne` | `N#CC(C#N)=C(C#N)C#N` | default | Tetracyanoethylene, very strong acceptor |
| `benzene` | `c1ccccc1` | | Unbound anion in reality; EA basis-dependent |
| `naphthalene` | `c1ccc2ccccc2c1` | default | Acene series |
| `anthracene` | `c1ccc2cc3ccccc3cc2c1` | default | Acene series |
| `tetracene` | `c1ccc2cc3cc4ccccc4cc3cc2c1` | | Acene series; slowest |

### Recipes

```bash
# Smoke test: about a minute
python ot_rsh_gaps.py --molecules formaldehyde --basis def2-svp --basis-check def2-svpd

# Reproduce the maleic anhydride case study (~25 min on 4 cores)
python ot_rsh_gaps.py --molecules maleic_anhydride --basis def2-svp

# The two-molecule quick set
python ot_rsh_gaps.py --quick

# The default five molecules in def2-SVPD: run overnight
python ot_rsh_gaps.py

# The acene series, with a basis-convergence check
python ot_rsh_gaps.py --molecules naphthalene anthracene tetracene --basis-check def2-tzvpd

# Provoke the ω-at-bound refinement and assert it recovers (~2 min)
python test_refinement.py
```

PySCF uses OpenMP. Set `OMP_NUM_THREADS` to control how many cores it uses.

## Tests

```bash
pip install pytest
pytest                     # unit tests, plus one real PySCF calculation on water
python test_refinement.py  # integration test: a full tuning, ~2 min
```

The unit tests drive the solver ladder, stability loop and tuning logic
with scripted fake SCF objects and analytic J(ω) curves. Convergence
failures, instabilities and bad search windows are provoked on demand, so
those tests run in milliseconds. GitHub Actions runs `pytest` on every push
and pull request, on Python 3.10 and 3.12.

## Outputs

Everything goes to `--out` (default `results/`, which git ignores):

| File | Content |
|---|---|
| `gaps.csv` | One row per molecule, all numbers, verdict and flags |
| `gaps.md` | Markdown summary table, ready to paste into the README |
| `audit.jsonl` | Every check and action, one JSON object per line ([schema](verification.md#5-the-audit-log)) |
| `audit.md` | Table of every check that did not pass cleanly, and every action |
| `gaps.png` | Bar chart: PBE, B3LYP and OT-RSH eigenvalue gaps vs OT-RSH ΔSCF gap |
| `tuning.png` | J(ω) tuning curves: the final pass as a solid line; a pass discarded by a re-tune as a faded dashed line |

### `gaps.csv` columns

All energies in eV, ω in bohr⁻¹.

| Column | Meaning |
|---|---|
| `molecule`, `basis` | Inputs |
| `pbe_eigen_gap_eV`, `pbe_dscf_gap_eV` | PBE eigenvalue gap and ΔSCF gap |
| `b3lyp_eigen_gap_eV`, `b3lyp_dscf_gap_eV` | Same for B3LYP |
| `omega_opt_bohr-1` | Tuned ω |
| `ot_eigen_gap_eV`, `ot_dscf_gap_eV` | OT-RSH eigenvalue gap and ΔSCF gap at the tuned ω |
| `ot_ip_eV`, `ot_ea_eV` | Vertical IP and EA at the tuned ω |
| `ot_J_eV` | Tuning residual J at the tuned ω |
| `retuned` | `True` if ω was re-tuned because the first optimum rested on an unstable state |
| `pre_retune_omega_bohr-1`, `pre_retune_eigen_gap_eV`, `pre_retune_dscf_gap_eV`, `pre_retune_J_eV` | Only after a re-tune: the discarded optimum, as an unverified run would have reported it |
| `ot_eigen_gap_<basis>_eV` | Only with `--basis-check`: the eigenvalue gap in the larger basis |
| `baselines_checked` | Whether the PBE and B3LYP states were stability-checked (`--check-baselines`) |
| `verdict`, `n_warn`, `n_fail`, `flags` | Verification outcome ([verdict logic](verification.md#3-verdict-logic)) |
| `error` | Only if the SCF ladder failed completely |

## Runtime

Measured wall times:

| Run | Basis | Time |
|---|---|---|
| Formaldehyde, with basis check | def2-SVP → def2-SVPD | 46 s |
| `test_refinement.py` (two full tunings of formaldehyde) | def2-SVP | 1 min 47 s |
| Maleic anhydride, no re-tune (earlier loop revision, with `--check-baselines`; verdict WARN) | def2-SVP | 17.5 min |
| Maleic anhydride, with automatic re-tune | def2-SVP | 25.7 min |

Cost grows steeply with molecule size and with diffuse or triple-zeta basis
sets. For anything beyond the quick set, plan on hours.

## Using it as a library

```python
import ot_rsh_gaps as m

atoms = m.geometry_from_smiles("O=C1C=CC(=O)C=C1")  # any SMILES
log, thr = m.AuditLog(), m.Thresholds()

omega, states, tuning = m.tune_omega(atoms, "def2-svpd", log, "benzoquinone", thr)

print(f"omega = {omega:.4f} bohr^-1")
print(f"eigenvalue gap = {states.eigen_gap * m.HARTREE_TO_EV:.2f} eV")
print(f"dSCF gap       = {states.delta_scf_gap * m.HARTREE_TO_EV:.2f} eV")
print(m.verdict(log.for_molecule("benzoquinone")))
```

Things to know:

- `tune_omega` runs checks 1, 2, 3 and 5a. Checks 4, 5b and 6 run in
  `study()`, so `j_warn_ev`, `j_fail_ev` and `basis_gap_ev` only take effect
  there. Call `study()` to get every check.
- The third return value is a `Tuning` record. It holds every J(ω)
  evaluation tagged with its pass, `tuning.curve()` returns the final pass
  sorted by ω, and `tuning.pre_retune` holds the discarded optimum if a
  re-tune happened.
- SCF densities and "sticky" stability flags live in module-level caches.
  `study()` clears them for each molecule. When calling `tune_omega()`
  directly, call `m.reset_caches()` between independent runs if you need the
  same isolation. `test_refinement.py` keeps them on purpose, to speed up its
  second tuning.

## Adding a molecule

Add an entry to the `MOLECULES` dictionary at the top of `ot_rsh_gaps.py`:

```python
MOLECULES = {
    ...
    "pyrazine": "c1cnccn1",
}
```

Then run `python ot_rsh_gaps.py --molecules pyrazine`. The input must be a
**closed-shell neutral** molecule. The code assigns the lowest spin to each
charge state: a restricted singlet for the neutral and unrestricted doublets
for the cation and anion. Radicals, and ions whose ground state is not the
lowest spin, are outside what it handles.

## Troubleshooting

| Symptom | Likely cause | What to do |
|---|---|---|
| Verdict FAIL with `scf_convergence` | Every solver rung failed, usually on an ion | Check the geometry. Try a smaller basis to confirm, then a different one. |
| WARN `anion_bound` | Anion HOMO > 0: the extra electron is unbound | Expected for some molecules. Treat EA and ω as basis-dependent. |
| WARN `stability_external` | RKS→UKS instability of the neutral | Possible diradical character. OT-RSH with a restricted reference is questionable here. |
| WARN or FAIL `tuning_residual_J` | The IP theorem cannot be satisfied well at any ω | Check the audit for re-stabilized states; try a larger basis. |
| FAIL `omega_at_bound` | No minimum in [0.01, 1.2] bohr⁻¹ | Usually a broken state. Inspect the tuning curve and the audit log. |
| Very slow ions | Ladder escalating at every ω | Expected for difficult cations. Look for `scf_convergence` actions in the audit. |
