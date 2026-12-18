# OmegaGuard

[![tests](https://github.com/WillNovus/OmegaGuard/actions/workflows/tests.yml/badge.svg)](https://github.com/WillNovus/OmegaGuard/actions/workflows/tests.yml)

**Optimally tuned range-separated hybrid DFT, with a verification loop that
refuses to trust a number until it has passed physics checks.**

Semilocal DFT (e.g. PBE) gives Kohn–Sham eigenvalue gaps (LUMO − HOMO) far
smaller than the fundamental gap (IP − EA). A range-separated hybrid whose
parameter ω is tuned *per molecule*, from first principles and with no
fitting to experiment, closes that gap. OmegaGuard is a compact, open-source
reproduction of that idea, the optimal tuning of Stein, Kronik and Baer
(Kronik et al., *J. Chem. Theory Comput.* 2012), built on
[PySCF](https://pyscf.org) and [RDKit](https://www.rdkit.org).

It adds a verification and refinement loop. Every SCF result is checked
(convergence, wavefunction stability, spin contamination, anion boundness,
tuning quality, basis convergence), problems are fixed automatically where
possible, every step is written to an audit log, and each molecule gets a
**PASS / WARN / FAIL** verdict. All checks are deterministic physics tests;
no language model decides whether a number is right.

## Headline result

**1. The gap problem, reproduced and fixed.** For maleic anhydride
(def2-SVP), the PBE eigenvalue gap is 2.74 eV while PBE's own total-energy
gap is 9.42 eV. After tuning, the eigenvalue gap (10.28 eV) agrees with the
total-energy gap (10.24 eV) to 0.04 eV.

**2. A silent failure, caught.** During tuning, the cation's SCF converged
to a saddle point instead of a minimum, so ω was tuned against the wrong
electronic state. Nothing looked wrong: the tuning residual J was 0.22 eV,
inside the usual acceptance threshold of 0.25 eV. Stability analysis caught
it, and the loop re-tuned on the stable state:

| | Without verification | With verification |
|---|---|---|
| Tuned ω (bohr⁻¹) | 0.433 | **0.385** |
| Tuned eigenvalue gap | 10.70 eV | **10.28 eV** |
| Tuned ΔSCF gap | 10.64 eV | **10.24 eV** |
| J at optimum | 0.22 eV | **0.06 eV** |
| Verdict | – | **PASS** |

The unverified ω is off by 0.047 bohr⁻¹. A published ML model predicts tuned
ω with a mean error of 0.005 bohr⁻¹ (Ju et al. 2021), so this one unverified
label is about 9× that. Trained on, errors like this would dominate. Only
PASS results should become training labels.

→ Full walkthrough with timeline and provenance: [docs/case-study.md](docs/case-study.md)
· The project in one document: [technical whitepaper](docs/whitepaper.md)

<p align="center"><img src="evidence/run3_verified/gaps.png" width="600" alt="Bar chart for maleic anhydride: the PBE eigenvalue gap is 2.7 eV, B3LYP 4.9 eV, the OT-RSH eigenvalue gap 10.3 eV, and the OT-RSH total-energy gap 10.2 eV"></p>

## Quick start

```bash
git clone https://github.com/WillNovus/OmegaGuard.git
cd OmegaGuard
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# ~1 minute: tune formaldehyde, with a basis-convergence check
python ot_rsh_gaps.py --molecules formaldehyde --basis def2-svp --basis-check def2-svpd

# ~2 minutes: provoke the ω-at-bound refinement and assert it recovers
python test_refinement.py

# unit tests (scripted SCF failures, analytic tuning curves) + a PySCF smoke test
pip install pytest && pytest
```

Results go to `results/`: `gaps.csv` (numbers, verdict and flags per
molecule), `gaps.md`, `audit.jsonl`, `audit.md`, `gaps.png`, `tuning.png`.
All options: [docs/usage.md](docs/usage.md).

## Method

For each molecule:

1. Build a 3D geometry from SMILES (RDKit ETKDG + MMFF).
2. Run DFT on the neutral (*N*), cation (*N*−1) and anion (*N*+1).
3. Compare two gaps for PBE and B3LYP:
   - **eigenvalue gap:** ε<sub>LUMO</sub> − ε<sub>HOMO</sub> of the neutral
   - **ΔSCF gap:** IP − EA from total energies
4. Tune ω for LRC-ωPBE by minimizing

   ```math
   J^2(\omega) = \bigl[\varepsilon_{\text{HOMO}}(N) + \text{IP}(N)\bigr]^2 + \bigl[\varepsilon_{\text{HOMO}}(N+1) + \text{IP}(N+1)\bigr]^2
   ```

   so the HOMO energies satisfy the ionization-potential theorem for both
   the neutral and the anion.
5. Report the tuned eigenvalue gap next to the tuned ΔSCF gap.

Tuning constrains only HOMO energies, so the agreement between the tuned
eigenvalue gap (which uses the LUMO) and the ΔSCF gap is a genuine test,
not a tautology. Background: [docs/science.md](docs/science.md).

## Verification and refinement loop

| # | Check | What can go wrong | Automatic refinement |
|---|---|---|---|
| 1 | SCF convergence | Ions often stall under plain DIIS | Escalate: DIIS → fresh guess → level shift + damping → second-order solver; FAIL if none converge |
| 2 | Wavefunction stability | SCF lands on a saddle point, not a minimum | Re-converge from the stabilized orbitals (up to 2×, escalating the solver if that stalls); check that state at every later ω; if it happened at the tuned ω, **re-tune ω** from the stable states |
| 3 | Spin contamination | Open-shell ions with ⟨S²⟩ far from 0.75 | Flag (WARN) above a deviation of 0.10 |
| 4 | Anion boundness | Positive anion HOMO: the EA, and so ω, is a basis-set artifact | Flag (WARN) |
| 5 | Tuning quality | J(ω) still large at the optimum, or ω stuck at a search bound | Widen the search window once, after every search; WARN above 0.25 eV, FAIL above 0.5 eV |
| 6 | Basis convergence (optional) | Gap still changing with basis size | Recompute at the tuned ω in a larger basis, with checks 1–4 again; WARN above 0.10 eV |

A warning that triggered a corrective action is judged by the check that
follows it, not counted on its own. Every check and action goes to
`audit.jsonl` (machine-readable) and `audit.md` (summary).
Design, stages, thresholds and log schema: [docs/verification.md](docs/verification.md).

## Results

From the runs committed in [`evidence/`](evidence) (def2-SVP; all gaps in eV):

| Molecule | PBE eig. gap | PBE ΔSCF gap | B3LYP eig. gap | OT ω (bohr⁻¹) | OT eig. gap | OT ΔSCF gap | J | Verdict |
|---|---|---|---|---|---|---|---|---|
| maleic_anhydride | 2.74 | 9.42 | 4.90 | 0.385 | 10.28 | 10.24 | 0.062 | PASS |
| formaldehyde | 3.49 | 12.54 | 5.95 | 0.463 | 12.52 | 12.49 | 0.111 | WARN¹ |

¹ Unbound anion (anion HOMO +1.49 eV, EA −1.58 eV), and the gap moves
0.22 eV from def2-SVP to def2-SVPD. Both are flagged by design. The current
code also checks the anion in def2-SVPD, where it is still unbound (HOMO
+0.58 eV), which adds a third flag; see
[the case study](docs/case-study.md#2-formaldehyde-an-honest-warn).

Re-running the original code on another machine reproduces the maleic
anhydride result (including the detected instability and re-tune), the
formaldehyde outputs and the refinement test exactly. The runs were then
repeated after the [known-issues fixes](docs/known-issues.md): every number
above is unchanged, and the fixed code now records the optimum a re-tune
discards, so the unverified 10.64 eV ΔSCF gap is logged rather than inferred
([reproduction](docs/case-study.md#reproduction)).

The default five-molecule set (maleic anhydride, benzoquinone, TCNE,
naphthalene, anthracene; def2-SVPD) has not been run yet. Experimental
IP − EA values (NIST Chemistry WebBook, each cited) are planned as an
extra column.

### What the results show

PBE's eigenvalue gap recovers under a third of its own total-energy gap (29 %
for maleic anhydride, 28 % for formaldehyde), and B3LYP's about half. After
tuning ω, the eigenvalue gap matches the ΔSCF gap to within 0.04 eV for both
molecules, so the tuned orbital energies carry real physical meaning. The
ΔSCF gap hardly changes with ω (10.25 vs 10.24 eV between ω = 0.433 and
0.385), but the eigenvalue gap shifts by 0.4 eV, so any error in ω goes
straight into eigenvalue-derived properties. The smaller molecule has the
larger ω (formaldehyde 0.463 vs maleic anhydride 0.385 bohr⁻¹), consistent
with the expected fall of ω with size. Two molecules are not a trend, though;
the acene series will test it.

## Limitations

- Geometries are force-field (MMFF) structures, not DFT-optimized.
- Small basis sets: anions need diffuse functions, and def2-SVP(D) is still
  far from the basis-set limit, so absolute IP/EA values are approximate.
- Gas-phase molecules only. Solids need the screened variant (WOT-SRSH).
- Gaps here are fundamental gaps, not optical gaps (no exciton binding).
- Issues found in code review, and how each was fixed, are listed in
  [docs/known-issues.md](docs/known-issues.md).

## Next step: ML

Tuning costs dozens of SCF runs per molecule, so predicting ω from structure
with ML is attractive. This has been done for molecules similar to the
training data (e.g. stacked-ensemble ML-ωPBE, 2021). The open questions are
(a) knowing when a predictor is outside its training domain, so it can fall
back to explicit tuning, and (b) extending to molecular crystals with
screened tuned functionals. The verification loop here is the data-quality
layer for that: only PASS results should become training labels.
Value proposition and roadmap: [docs/value.md](docs/value.md).

The same verifier can act as a gate for AI agents that run calculations.
Workflow-level validation for such agents is becoming common, but checks on
the electronic state itself, the kind of failure shown above, appear to be
missing. Planned experiments:
[research directions](docs/value.md#research-directions-agentic-experimentation).

## Documentation

| Document | Contents |
|---|---|
| [docs/whitepaper.md](docs/whitepaper.md) | **Technical whitepaper:** aims, research questions, state of the art, results so far, limitations, proposed experiments |
| [docs/science.md](docs/science.md) | The gap problem, range-separated hybrids, the tuning condition, what the demo does and does not show |
| [docs/verification.md](docs/verification.md) | Every check, stage and threshold; verdict logic; audit-log schema and queries |
| [docs/case-study.md](docs/case-study.md) | The evidence: maleic anhydride before/after, formaldehyde, the refinement test, provenance |
| [docs/value.md](docs/value.md) | What OmegaGuard adds, who it is for, the cost of verification, roadmap, research directions for agentic experimentation |
| [docs/usage.md](docs/usage.md) | Install, CLI, molecules, outputs, runtimes, library use, troubleshooting |
| [docs/known-issues.md](docs/known-issues.md) | Code-review findings, their fixes, and evidence provenance notes |

## Repository layout

```text
OmegaGuard/
├── ot_rsh_gaps.py        # the whole method: geometry, SCF ladder, checks, tuning, reports
├── test_refinement.py    # integration test: ω-at-bound detection and recovery
├── tests/                # pytest unit tests (run in CI by .github/workflows/tests.yml)
├── requirements.txt
├── docs/                 # documentation (see table above)
└── evidence/             # committed runs: logs, audits, tables, plots
    ├── run1_before_retune.log, run1_audit.jsonl   # earlier loop: detects, cannot fix
    ├── run3_verified.log, run3_verified/          # current loop: detects and fixes
    ├── formaldehyde/                              # unbound anion + basis check
    ├── test_refinement.log
    └── after_fixes/                               # the same runs with the fixed code
```

## Run times

Measured: formaldehyde, 46 s; `test_refinement.py`, 1 min 47 s; maleic
anhydride at def2-SVP, 26 min (including an automatic re-tune). Diffuse and
triple-zeta basis sets and larger molecules take much longer. Run the full
default set overnight.

## References

- L. Kronik, T. Stein, S. Refaely-Abramson, R. Baer, *J. Chem. Theory Comput.*
  **8**, 1515 (2012).
- T. Stein, H. Eisenberg, L. Kronik, R. Baer, *Phys. Rev. Lett.* **105**,
  266802 (2010).
- M. A. Rohrdanz, K. M. Martins, J. M. Herbert, *J. Chem. Phys.* **130**,
  054112 (2009).
- C.-W. Ju, E. J. French, N. Geva, A. W. Kohn, Z. Lin, *J. Phys. Chem. Lett.*
  **12**, 9516 (2021).
- D. Wing et al., *PNAS* **118**, e2104556118 (2021).
- Q. Sun et al., *J. Chem. Phys.* **153**, 024109 (2020) (PySCF).

Full reference list: [docs/science.md](docs/science.md#references).

## License

MIT. See [LICENSE](LICENSE).
