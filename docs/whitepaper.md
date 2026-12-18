# OmegaGuard: Verified Optimal Tuning of Range-Separated Hybrid Functionals

**Catching silent electronic-state failures before they become data**

Technical whitepaper · Version 1.0 · 18 December 2026

| | |
|---|---|
| Repository | <https://github.com/WillNovus/OmegaGuard> (MIT license) |
| Code | `ot_rsh_gaps.py`: one Python module (~750 lines) on PySCF and RDKit |
| Evidence | Logs, audit trails, tables and plots for every result, in [`evidence/`](../evidence) |
| Status | Method implemented, tested and reproduced exactly on two molecules; the base-rate study (Experiment 1) is being prepared to run on a dedicated machine |

---

## Abstract

Optimally tuned range-separated hybrid (OT-RSH) functionals make density
functional theory (DFT) orbital energies approximate quasiparticle energies
without any fitting to experiment. They are widely used for organic
electronic materials, and benchmarks against CCSD(T) reference data show
GW-like accuracy for ionization potentials and electron affinities. Tuning
the range-separation parameter ω, however, takes dozens of self-consistent
field (SCF) calculations on charged, open-shell states, and a converged SCF
calculation can land on a saddle point instead of a minimum. Nothing in the
standard output shows this.

OmegaGuard is an open-source OT-RSH implementation with a deterministic
verification and refinement loop. It runs six physics checks on every
result, repairs failures automatically where a physical fix exists, gives
each molecule a PASS, WARN or FAIL verdict, and writes every step to an audit
trail. No learned component decides whether a number is right.

In the work so far, OmegaGuard:

1. reproduces the semilocal gap problem: the PBE eigenvalue gap is 29 % of
   PBE's own total-energy gap. It also closes it: the tuned eigenvalue gap
   matches the total-energy gap to within 0.04 eV;
2. caught a silent failure in maleic anhydride. A saddle-point cation
   during tuning gave ω = 0.433 bohr⁻¹ instead of 0.385 bohr⁻¹. That error
   is about 9× the mean error of a published machine-learning (ML) predictor
   of ω, and it moved the eigenvalue gap by 0.42 eV, while the tuning
   residual still passed its acceptance test. OmegaGuard detected the
   failure and corrected it without intervention;
3. reproduces exactly on a second machine: identical output tables, and
   audit records identical apart from timestamps;
4. costs 3–4× an unverified run when a re-tune is needed.

What remains unknown is how often such failures happen. This paper sets
out the aims, research questions and state of the art, reports the results
in detail, and proposes three experiments: a base-rate measurement over
about 300 molecules, a silent-failure benchmark for AI agents that run DFT,
and an agent that works the cases fixed rules cannot resolve.

---

## Contents

1. [Introduction](#1-introduction)
2. [Aims and research questions](#2-aims-and-research-questions)
3. [Background and state of the art](#3-background-and-state-of-the-art)
4. [System design](#4-system-design)
5. [Results to date](#5-results-to-date)
6. [Discussion and limitations](#6-discussion-and-limitations)
7. [Proposed next steps](#7-proposed-next-steps)
8. [Conclusion](#8-conclusion)
- [Appendix A: Reproducing the results](#appendix-a-reproducing-the-results)
- [Appendix B: Evidence index](#appendix-b-evidence-index)
- [Appendix C: Glossary](#appendix-c-glossary)
- [References](#references)

---

## 1. Introduction

**Orbital energies are what people use.** HOMO and LUMO energies drive the
computational screening of organic semiconductors and electron acceptors,
donor/acceptor level alignment, and a great deal of chemical intuition.
They are also the starting point for many-body (GW) calculations. With
semilocal functionals, however, the eigenvalue gap ε<sub>LUMO</sub> −
ε<sub>HOMO</sub> is far too small. In OmegaGuard's own calculations, the PBE
eigenvalue gap recovers under a third of the fundamental gap computed from
PBE total energies (§5.1).

**Optimal tuning fixes this without empirical fitting.** A range-separated
hybrid functional has a range-separation parameter ω. Choosing ω for each
molecule so that its HOMO energies obey the ionization-potential (IP)
theorem gives orbital energies that approximate quasiparticle energies
[1, 2]. On a benchmark of 24 organic acceptors with CCSD(T) reference
values, tuned functionals give vertical IPs and electron affinities (EAs)
with errors comparable to GW [4, 5].

**Tuning is increasingly run without supervision.** One tuning run is an
optimization over many SCF calculations: about 54 for maleic anhydride.
Most of them are on charged, open-shell states that converge poorly.
Tuning now runs inside screening pipelines, generates training labels for ML
models of ω [14, 15], and is starting to be driven by large language model
(LLM) agents [21–31]. In all of these settings, nobody inspects each SCF
solution.

**The failure that matters is silent.** An SCF calculation can converge to
a stationary point that is not a minimum. When that happens during tuning,
the tuning curve is smooth, the optimizer returns a clean minimum, the
residual looks acceptable, and the final gap looks plausible. Section 5.2
documents exactly this for maleic anhydride. Software that checks whether
calculations ran and converged cannot see the problem, because the
calculation did both.

**OmegaGuard** pairs a compact OT-RSH implementation with a deterministic
verification and refinement loop that checks the *electronic state* behind
every number. This paper makes four contributions:

1. **A working, tested implementation** of stability-aware OT-RSH tuning
   that detects and repairs electronic-state failures automatically (§4).
2. **A documented silent failure** that an acceptance test based on the
   tuning residual would have let through. The record covers the run
   before and after the fix and reproduces exactly on a second machine
   (§5).
3. **A gap analysis.** Existing automation checks execution, workflows and
   agreement with known reference values; it does not check whether each
   converged solution is the right electronic state (§3.6).
4. **A research programme** to measure how often such failures occur and
   what they cost ML datasets and AI agents (§7).

The building blocks (stability analysis, level shifting, bounded line
search) are standard. The contribution is to apply them systematically
inside the tuning loop and to package the result as a gate for unattended
use. The paper also proposes measuring what that gate catches.

---

## 2. Aims and research questions

### 2.1 Aim

Make OT-RSH results safe to use unattended, as screening data, ML training
labels or the outputs of autonomous agents. To do that, verify the
electronic state behind every reported number, and measure how much that
verification matters.

### 2.2 Objectives

| # | Objective | Status |
|---|---|---|
| O1 | Implement OT-RSH tuning on an open software stack, with a deterministic check for each silent failure mode found so far in the tuning loop | **Done** (§4) |
| O2 | Repair failures automatically where a physical fix exists, and record every check and action | **Done** (§4.2, §4.3) |
| O3 | Demonstrate a failure and its repair on real molecules, reproducibly | **Done for two molecules** (§5) |
| O4 | Measure the base rate and size of silent failures across chemical space | **Next** (§7.2) |
| O5 | Measure whether verification changes outcomes for ML datasets and AI agents | **Planned** (§7.5–7.7) |
| O6 | Establish accuracy against high-level reference data | **Planned** (§7.3) |

### 2.3 Research questions

| ID | Question | Why it matters | Status |
|---|---|---|---|
| **RQ1** | Can deterministic physics checks detect and repair electronic-state failures during OT-RSH tuning automatically, at acceptable cost? | A prerequisite for any unattended use | **Answered for one case:** detected and repaired in maleic anhydride, at 3–4× the cost of an unverified run (§5.2, §5.7) |
| **RQ2** | How often do silent failures occur in automated tuning, and how large are the resulting errors in ω and in the gaps? | Decides whether verification is essential or only a safety margin | **Open:** Experiment 1 (§7.2) |
| **RQ3** | At that rate, do unverified labels materially degrade ML predictors of ω? | Such models reach a mean error of 0.005 bohr⁻¹; one bad label can be ~10× that | **Argued from one case;** testable after RQ2 (§7.7) |
| **RQ4** | Do LLM agents that run DFT notice electronic-state failures, and does a deterministic gate change their results? | Agents are being deployed, and their validation targets other failure types | **Open:** Experiment 2 (§7.5) |
| **RQ5** | Can an agent resolve the cases that fixed rules cannot, without weakening the verifier? | This is where judgment could add value over rules | **Open:** Experiment 3 (§7.6) |
| **RQ6** | How accurate are verified OT-RSH gaps, IPs and EAs against CCSD(T) reference data and experiment, and does ω fall with conjugation length as expected? | Turns internal consistency into accuracy | **Open** (§7.3) |

### 2.4 Hypotheses

- **H1 (RQ2).** At least a few percent of small organic molecules need a
  re-tune because a state was unstable at the tuned ω, and in those cases
  |Δω| exceeds 0.01 bohr⁻¹ (twice the ML model's mean error).
  *Falsified if* fewer than 1 % of about 300 molecules need a re-tune with
  |Δω| > 0.01 bohr⁻¹.
- **H2 (RQ2).** The errors land mainly on eigenvalue-derived quantities.
  Once the state is corrected, ΔSCF gaps barely depend on ω, while
  eigenvalue gaps depend on it strongly. *Observed in one molecule* (§5.3).
- **H3 (RQ4).** Without a gate, agents report the saddle-point result in
  most planted cases. With the checks available as optional tools, they
  skip them in a substantial fraction of cases. With the checks as a gate,
  detection is nearly complete. *Untested.*

---

## 3. Background and state of the art

### 3.1 The gap problem

For a molecule with *N* electrons at a fixed geometry, the **fundamental
gap** is defined by the total energies of three charge states:

```math
I = E(N-1) - E(N), \qquad A = E(N) - E(N+1), \qquad E_g = I - A
```

OmegaGuard calls this the **ΔSCF gap**, since each energy comes from a
separate SCF calculation. The **eigenvalue gap**,
ε<sub>LUMO</sub>(*N*) − ε<sub>HOMO</sub>(*N*), comes from a single
calculation and is the number that most applications use.

The two differ for two reasons. First, even the exact Kohn–Sham potential
misses the derivative discontinuity Δ<sub>xc</sub>, so
*E*<sub>g</sub> = *E*<sub>g</sub><sup>KS</sup> + Δ<sub>xc</sub>. Second,
semilocal functionals suffer from delocalization error. The exact energy is
piecewise linear in the electron number [10], which implies the IP theorem
ε<sub>HOMO</sub>(*N*) = −*I*(*N*). Semilocal functionals instead give a
convex *E*(*N*), with HOMOs too shallow and LUMOs too deep [11]. Hybrid
functionals belong to the generalized Kohn–Sham (GKS) framework, in which
the non-local exchange operator absorbs part of the discontinuity.

### 3.2 Optimal tuning of range-separated hybrids

A range-separated hybrid splits the Coulomb interaction with a parameter ω:

```math
\frac{1}{r} = \frac{\operatorname{erfc}(\omega r)}{r} + \frac{\operatorname{erf}(\omega r)}{r}
```

The first term is the short-range part, the second the long-range part.
OmegaGuard uses LRC-ωPBE [12, 13], which treats short-range exchange with
the semilocal ωPBE functional and long-range exchange as 100 % exact.
**Optimal tuning** [1, 2] chooses ω for each molecule by enforcing the IP
theorem for the neutral molecule and for its anion:

```math
J^2(\omega) = \bigl[\varepsilon^{\omega}_{\mathrm{HOMO}}(N) + I^{\omega}(N)\bigr]^2
            + \bigl[\varepsilon^{\omega}_{\mathrm{HOMO}}(N+1) + I^{\omega}(N+1)\bigr]^2
```

Here *I*(*N*+1) = *A*(*N*). No experimental input is used, so ω becomes a
computed property of the molecule.

**State of the art in the method:**

- **Origin and theory.** Stein *et al.* [1] introduced the approach for
  fundamental gaps, and Kronik *et al.* [2] reviewed it.
  Refaely-Abramson *et al.* [3] extended it to full quasiparticle spectra
  and reported GW-comparable accuracy for organic semiconductors such as
  PTCDA.
- **Benchmarks.** Richard *et al.* [4] published CCSD(T) vertical IPs and
  EAs, extrapolated to the complete-basis-set (CBS) limit, for 24 organic
  acceptors (the *Acceptor24* set). Gallandi *et al.* [5] used that set to
  show that non-empirically tuned long-range-corrected hybrids give IPs and
  EAs with errors comparable to GW, and are better than the default ω.
  Knight *et al.* [6] benchmarked GW variants on the same set.
  **Maleic anhydride, OmegaGuard's case-study molecule, is in Acceptor24,**
  so a direct comparison with reference data is available (§7.3).
- **Solids.** The Wannier-localization-based, optimally tuned screened RSH
  (WOT-SRSH) of Wing *et al.* [7] extends the idea to crystals, with band
  gaps accurate to about 0.1 eV.
- **Caveats of the method itself.** ω depends on the system. For oligoacenes
  and polyenes, 1/ω grows almost linearly with chain length [8]. Because ω
  is re-tuned for every system, an OT-RSH functional is not size-consistent
  [9]. It is therefore used for spectroscopic quantities, not as a
  general-purpose ground-state functional. OmegaGuard inherits these
  caveats; it does not address them.

### 3.3 Reliability of the tuning procedure

Tuning repeats three SCF calculations (neutral, cation, anion) at each trial
ω. The ions are open-shell doublets.

- **Convergence failures are well studied.** They are a recognized
  bottleneck for open-shell species in high-throughput work. Duan *et al.*
  [16] trained ML models to predict whether a calculation will succeed
  (transition-metal complexes; area under the curve ≥ 0.95). Dong and Liu
  [17] predict SCF convergence failure from the first ten iterations,
  reporting 94.8 % accuracy on 55,000 doublet anions from QM9, a standard
  database of small organic molecules. Paired with adaptive level shifting,
  their method rescued 53.9 % of hard-to-converge cases.
- **Stability analysis is established practice**, both in careful manual
  work and in some dataset pipelines. The 200,000-radical dataset of
  St. John *et al.* [18] tested wavefunction stability and re-optimized
  when an instability was found. Data-quality audits of standard datasets
  exist for geometries: Senthil *et al.* [19] identified unstable
  structures in QM9.
- **No measurement found.** Our searches (December 2026) found no
  measurement of how often a *converged* SCF solution in an automated tuning
  workflow is unstable, or how far that moves ω. The work above addresses
  calculations that visibly fail. The failure studied here converges.

### 3.4 Machine-learned ω

Tuning is expensive, so predicting ω from molecular structure is
attractive. The stacked-ensemble ML-ωPBE model of Ju *et al.* [14] predicts
the tuned ω of LRC-ωPBE with a mean absolute error of 0.00504 bohr⁻¹, at a
cost 2.66 orders of magnitude lower. Fabrizio *et al.* [15] learn the curvature
of the energy with respect to electron number and use it to set
system-specific range-separation parameters. These models are trained on
labels produced by automated tuning. At a mean error of 0.005 bohr⁻¹, a
label that is off by 0.047 bohr⁻¹ (§5.2) is not noise; it is an outlier
that the training set should never contain.

### 3.5 Automated and agentic computational chemistry

*Based on preprint abstracts as of December 2026. Check the full texts
before relying on this comparison.*

LLM agents now set up, run and debug quantum-chemistry and DFT workflows:
El Agente Q [21], DREAMS [22], QUASAR [23], AutoDFT [24] and others.
Reliability work around them has converged on one principle: keep the
language model out of the final judgment and let deterministic code decide
pass or fail.

- LatticeMind [28] validates DFT projects before they run.
- Self-healing workflows keep the agent out of the production loop [31].
- Benchmarks score agents on task success, agreement with reference values
  and execution provenance: DFT-Agent Bench [29], CompMat-Bench [27] and
  Crucible [30]. Crucible reports that agents submit chemically invalid
  results even when their tools run successfully.
- Other studies test agents on multireference calculations against
  published values [26], and audit how well a small local model reproduces
  results from the DFT literature [25].

OmegaGuard follows the same principle: no language model decides whether a
number is right.

### 3.6 Gap analysis

Existing checks can be sorted by what they look at. The last column asks
whether each kind of check would have caught the maleic anhydride failure
(§5.2):

| Layer | Question asked | Representative work | Catches the maleic anhydride failure? |
|---|---|---|---|
| Execution | Did the job run and converge? | Duan *et al.* [16]; Dong and Liu [17]; self-healing workflows [31] | **No:** the SCF converged |
| Workflow | Were the inputs, parameters and dependencies valid, and is provenance recorded? | LatticeMind [28]; DFT-Agent Bench [29] | **Likely no:** the inputs were valid |
| Comparison with reference values | Does the result match a known value? | CompMat-Bench [27]; Crucible [30]; multireference agent study [26] | **Only if** a reference value exists, which it does not for a new molecule |
| Tuning residual | Is J small at the optimum? | The natural acceptance test for a tuning run (check 5b here) | **No:** J = 0.22 eV, under the 0.25 eV threshold |
| **Electronic state** | Is each converged solution a minimum, is the anion bound, is the result converged with basis size? | Expert practice, done by hand; **OmegaGuard** | **Yes:** stability analysis caught it |

The gap is an automated, auditable check of the electronic state, together
with a measurement of how often it matters. No benchmark found targets
electronic-state failures (unstable SCF solutions, wrong spin states, spin
contamination, unbound anions, basis-set artifacts) as a category.
OmegaGuard's six checks amount to a catalogue of exactly these failures.

---

## 4. System design

### 4.1 Computational protocol

| Step | Choice |
|---|---|
| Geometry | SMILES string → RDKit ETKDG embedding (fixed seed 7) → MMFF94 optimization. Deterministic. |
| Electronic structure | PySCF [20]: restricted Kohn–Sham (RKS) for the closed-shell neutral, unrestricted (UKS) for the doublet ions; density fitting; convergence threshold 10⁻⁸ Hartree |
| Charge states | Neutral (*N*), cation (*N*−1) and anion (*N*+1), all at the neutral geometry (vertical) |
| Baselines | PBE and B3LYP: eigenvalue gap and ΔSCF gap |
| Tuned functional | LRC-ωPBE (libxc default ω = 0.3 bohr⁻¹) |
| Tuning | Minimize J²(ω) with SciPy's bounded scalar search over [0.05, 0.6] bohr⁻¹, tolerance 3 × 10⁻³; the window is widened once, to [0.01, 1.2], if needed |
| Basis sets | def2-SVP or def2-SVPD for the main calculation; optional check in a larger basis |
| Outputs | `gaps.csv`, `gaps.md`, `audit.jsonl`, `audit.md`, `gaps.png`, `tuning.png` |

### 4.2 The verification and refinement loop

```mermaid
flowchart LR
    A[Geometry] --> B[PBE / B3LYP baselines]
    B --> C["Probe at first ω:<br/>stability + spin, all states"]
    C --> D["Bounded search<br/>min J²(ω)"]
    D --> E{"ω at a bound?"}
    E -- yes --> F[Widen window, search again] --> G
    E -- no --> G["Checkpoint at tuned ω:<br/>stability + spin, all states"]
    G --> H{"State re-stabilized?"}
    H -- yes --> I["Mark state sticky<br/>record discarded optimum<br/>re-tune on stable states"] --> J[Checkpoint again]
    J --> K
    H -- no --> K["J residual, anion boundness,<br/>optional basis check"]
    K --> L[Verdict + audit trail]
```

Every SCF calculation passes through check 1. The checks:

| # | Check | Failure it targets | Automatic refinement | Threshold |
|---|---|---|---|---|
| 1 | SCF convergence | Ions stall under plain DIIS | Escalate: DIIS → fresh guess → level shift + damping → second-order solver; FAIL if none converge | 10⁻⁸ Hartree |
| 2 | Wavefunction stability | A converged solution is a saddle point; for closed-shell states, a lower unrestricted solution exists | Re-converge from the stabilized orbitals (escalating the solver if needed); re-check that state at every later ω; **re-tune ω** if it was unstable at the tuned ω | Up to 2 retries |
| 3 | Spin contamination | ⟨S²⟩ of the doublet ions far from 0.75 | Flag | Deviation 0.10 |
| 4 | Anion boundness | Anion HOMO > 0: the EA, and so ω, reflects the basis set | Flag | 0 eV |
| 5a | ω at a search bound | The true optimum lies outside the window | Widen once, after every search; FAIL if still at the edge | 0.01 bohr⁻¹ |
| 5b | Tuning residual J | The IP theorem is not satisfied at the optimum | Flag | WARN 0.25 eV, FAIL 0.50 eV |
| 6 | Basis convergence (optional) | The gap is still changing with basis size | Recompute at the tuned ω in a larger basis, with checks 1–4 again | 0.10 eV |

### 4.3 Design principles

1. **Deterministic judgment.** Every check is an explicit physical test
   with a numeric threshold. No learned model and no LLM takes part in the
   verdict, so the verifier cannot itself hallucinate, and its decisions
   can be reproduced and inspected.
2. **Refine before rejecting.** Most problems have a physical fix: a better
   solver, the stabilized orbitals, a wider window, a re-tune. A result is
   discarded only when no fix works.
3. **Stability depends on ω.** This lesson came from the evidence (§5.2):
   a state stable at the first ω became unstable later. The loop therefore
   probes at the first ω, checks again at the tuned ω, and re-checks every
   state found unstable once at every later ω (*sticky* stability).
4. **Every number carries its history.** Each check and action is written
   to `audit.jsonl` with its stage, value, threshold, action and detail.
   When a re-tune discards an optimum, that optimum (ω, J and both gaps) is
   recorded in the `pre_retune_*` columns of `gaps.csv`. This makes the
   size of each prevented error measurable, which is what RQ2 needs.
5. **Graded verdicts.** A FAIL means do not use the result. A WARN that
   could not be fixed stays on the verdict as a caveat. A WARN that
   triggered a corrective action is judged by the check that follows it.
   The `flags` column lists every unresolved problem as `check@stage`.
6. **State the boundaries.** The loop does not check geometry quality, the
   global minimum (stability analysis proves only a *local* minimum),
   multireference character beyond the restricted-to-unrestricted flag, or
   the stability of the baselines unless asked. The outputs say so.

### 4.4 Engineering and quality assurance

- **Code review.** A review found ten places where the gate could let an
  unchecked number through or mislabel a check. Examples: re-convergence
  that was never checked for convergence, custom thresholds that never
  reached the solver, a bound check skipped after a re-tune, and a basis
  check without stability analysis. All ten are fixed, and each fix is
  guarded by a test ([known-issues.md](known-issues.md)).
- **29 unit tests.** Scripted fake SCF objects and analytic J(ω) curves
  trigger convergence failures, instabilities and bad search windows on
  demand, in milliseconds. One smoke test runs real PySCF to catch API
  changes. `test_refinement.py` is a full integration test.
- **Mutation testing.** The old bugs were put back into a scratch copy of
  the code. The first suite missed one of them (thresholds not reaching the
  solver), so a test was added that catches it.
- **Continuous integration.** GitHub Actions runs the suite on Python 3.10
  and 3.12 for every push and pull request.

---

## 5. Results to date

Unless stated otherwise, all calculations use def2-SVP and MMFF94
geometries. Every number below can be traced to a file in `evidence/`
(Appendix B).

### 5.1 The gap problem, reproduced and closed

| | Maleic anhydride | Formaldehyde |
|---|---|---|
| PBE eigenvalue / ΔSCF gap (eV) | 2.74 / 9.42 | 3.49 / 12.54 |
| PBE ratio | **0.29** | **0.28** |
| B3LYP eigenvalue / ΔSCF gap (eV) | 4.90 / 9.89 | 5.95 / 12.58 |
| B3LYP ratio | 0.50 | 0.47 |
| Tuned ω (bohr⁻¹) | 0.385 | 0.463 |
| OT eigenvalue / ΔSCF gap (eV) | 10.28 / 10.24 | 12.52 / 12.49 |
| **Difference** | **0.04 eV** | **0.03 eV** |
| OT IP / EA (eV) | 11.42 / 1.19 | 10.91 / −1.58 |
| J at optimum (eV) | 0.062 | 0.111 |
| Verdict | PASS | WARN (§5.4) |

<p align="center"><img src="../evidence/run3_verified/gaps.png" width="560" alt="Bar chart for maleic anhydride: PBE eigenvalue gap 2.7 eV, B3LYP 4.9 eV, OT-RSH eigenvalue gap 10.3 eV, OT-RSH ΔSCF gap 10.2 eV"></p>

The agreement after tuning is a real test, not a restatement of the
tuning condition. J² constrains only HOMO energies, while the eigenvalue
gap uses the LUMO of the neutral. The two gaps agree only if the tuned
functional is close to piecewise linear between *N* and *N*+1.

**Finding F1.** PBE recovers under a third of its own fundamental gap in
its eigenvalues, and B3LYP about half. After tuning, the eigenvalue gap
matches the ΔSCF gap to within 0.04 eV for both molecules.

### 5.2 A silent failure: maleic anhydride

**What happened.** Partway through tuning, the cation's SCF converged to a
saddle point, a stationary solution that is not a minimum. Every later
evaluation in that search used the wrong cation, so the search minimized
the wrong J(ω) curve. From the run log, J at selected ω:

| ω (bohr⁻¹) | J, first search (cation not checked) | J, after re-tune (cation kept stable) |
|---|---|---|
| 0.2601 | 0.968 eV | 0.968 eV |
| 0.3852 | – | **0.062 eV ← verified optimum** |
| 0.3899 | 0.286 eV | 0.070 eV |
| 0.4326 | **0.222 eV ← apparent optimum** | – |
| 0.4702 | 0.263 eV | 0.541 eV |

The two curves agree at the first ω, where the cation was stable both
times, and nowhere else.

<p align="center"><img src="../evidence/after_fixes/maleic_anhydride/tuning.png" width="560" alt="Tuning curves for maleic anhydride: the verified curve (solid) has its minimum near ω = 0.385 with J ≈ 0.06 eV; the discarded first search (dashed) has a shallow minimum near ω = 0.433 with J ≈ 0.22 eV"></p>

**Three versions of the answer:**

| | Unverified | Earlier loop (detects only) | OmegaGuard (detects and repairs) |
|---|---|---|---|
| Tuned ω (bohr⁻¹) | 0.4326 | 0.4326 | **0.3852** |
| OT eigenvalue gap | 10.70 eV | 10.70 eV | **10.28 eV** |
| OT ΔSCF gap | 10.64 eV | 10.25 eV | **10.24 eV** |
| J at optimum | 0.22 eV | 0.32 eV | **0.062 eV** |
| Residual check (5b) | would PASS | WARN | PASS |
| Verdict | – | WARN | **PASS** |

- **Unverified.** This is the optimizer's answer taken at face value. Every
  number looks reasonable, and J is under the 0.25 eV acceptance
  threshold.
- **Earlier loop.** An earlier revision ran stability analysis only at the
  end. It found the cation unstable at ω = 0.4326 and re-converged it. J
  then rose to 0.32 eV, giving an honest WARN, but ω was still the value
  tuned against the saddle point.
- **OmegaGuard.** The same detection, followed by repair. The cation is
  marked sticky, ω is re-tuned from the stable densities, and every state
  is checked again at the new ω.

**Size of the error.** Δω = 0.047 bohr⁻¹, about 9× the 0.005 bohr⁻¹ mean
error of ML-ωPBE [14]. The eigenvalue gap is off by 0.42 eV. At
ω = 0.4326, the unverified ΔSCF gap (10.64 eV, logged directly by the
current code) is 0.39 eV larger than the ΔSCF gap with the stable cation
(10.25 eV). Since only the cation differs, the saddle-point cation lies
about 0.39 eV above the stable solution.

**Timeline.** The run took 25 min 44 s. The instability was detected about
8 minutes in, at the checkpoint after the first search, and the re-tuned
result had passed every check by the end of the run. While the re-tune was
running, the SCF slid back to the saddle point at ω = 0.39, even though it
started from the stable density. The sticky re-check caught it and
re-converged it.

**Findings:**

- **F2.** A converged SCF on a saddle point produced a tuning result that
  passes residual-based acceptance. Only stability analysis detected it.
- **F3.** Stability depends on ω. The cation was stable at the first trial
  ω (0.26) and unstable at the tuned ω (0.43), so a single stability probe
  is not enough.
- **F4.** Re-converging once is not enough either. Plain SCF fell back to
  the saddle point at the next ω, so a state found unstable once must be
  re-checked at every ω after that.

### 5.3 Errors in ω land on eigenvalues, not total energies

| ω (bohr⁻¹) | Eigenvalue gap | ΔSCF gap (stable cation) |
|---|---|---|
| 0.4326 | 10.70 eV | 10.25 eV |
| 0.3852 (verified) | 10.28 eV | 10.24 eV |

Over this range the eigenvalue gap changes by about 9 eV per bohr⁻¹ of ω,
while the ΔSCF gap barely moves. By that local estimate, an ω error equal
to the ML model's mean error (0.005 bohr⁻¹) shifts the eigenvalue gap by
about 0.05 eV. The unverified error shifts it by 0.42 eV.

**Finding F5.** An error in ω passes almost directly into eigenvalue-derived
quantities, which are the numbers OT-RSH is used for. Total energies hide
it. This supports H2 for one molecule.

### 5.4 An unbound anion is flagged, not hidden: formaldehyde

Formaldehyde tuned cleanly: ω = 0.463 bohr⁻¹ and J = 0.111 eV, with all
stability and spin checks passing (⟨S²⟩ deviations ≤ 0.011). However, its
computed EA is negative (−1.58 eV), and at the tuned ω the anion's HOMO is
**+1.49 eV**. The extra electron is not bound, so the EA, and the ω tuned
to it, reflect the basis set more than the molecule.

- **Check 4 (anion boundness):** WARN.
- **Check 6 (basis convergence):** WARN. Adding diffuse functions (def2-SVPD)
  moves the gap by 0.22 eV, above the 0.10 eV threshold.
- With the fixed code, the def2-SVPD states are checked too. The anion HOMO
  falls from +1.49 to **+0.58 eV**, but the anion is still unbound, which
  adds a third flag.

The verdict is WARN with flags
`anion_bound@basis_check;anion_bound@ot_final;basis_convergence@basis_check`.

**Finding F6.** The verifier separates problems it can fix from caveats it
can only report. This result is neither passed off as clean nor thrown
away: the IP side of the tuning is sound, and the EA side carries a stated
caveat.

### 5.5 Recovering from a bad search window

`test_refinement.py` checks the search-window refinement on purpose. It
tunes formaldehyde normally (reference ω = 0.4628), then tunes again with
the upper bound set 0.10 below that, at 0.3628. The search stops at
ω = 0.3610, at the edge of the window. Check 5a flags it, widens the window
to [0.01, 1.2], and recovers ω = 0.4635, within 0.0007 of the reference.

### 5.6 Reproducibility

On 17 December 2026 the original code was run again on a second machine,
in a fresh environment (Python 3.11.8, PySCF 2.15.1, RDKit 2026.09.3,
SciPy 1.17.1, NumPy 2.4.6):

| Run | Result |
|---|---|
| Maleic anhydride | `gaps.csv`, `gaps.md` and `audit.md` byte-identical. Audit records identical apart from timestamps: the same instability at ω = 0.4326 and the same re-tune to 0.3852 |
| Formaldehyde (with basis check) | Tables byte-identical; audit records identical apart from timestamps |
| `test_refinement.py` | Every ω and J identical to 4 decimals; PASS |

After the code-review fixes, the same runs were repeated
([`evidence/after_fixes/`](../evidence/after_fixes)). Every number shared
with the original runs is unchanged. The audit trails differ only in the
intended ways: the discarded optimum is recorded, the re-tune gets its own
bound check, records are filed under the correct stages, and the
larger-basis states get stability and boundness checks. Before the fixes,
the unverified 10.64 eV ΔSCF gap appeared in no evidence file and could
only be inferred from other logged values. The fixed code logs it directly:
10.636 eV.

**Finding F7.** The pipeline is deterministic. The same inputs and library
versions give identical outputs on different machines, so regressions can
be checked exactly rather than to a tolerance. Agreement across different
library versions has not been tested.

### 5.7 Cost of verification

Times are from the audit-log timestamps (maleic anhydride, def2-SVP):

| | Wall time | Result |
|---|---|---|
| Unverified (baselines, one ω search, one final evaluation) | ≈ 7–8 min | ω = 0.433, eigenvalue gap 10.70 eV: wrong |
| OmegaGuard (probe, checkpoint, sticky re-tune, second checkpoint) | 25.7 min | ω = 0.385, eigenvalue gap 10.28 eV: PASS |

When the loop finds a problem, verification costs 3–4× an unverified run,
mostly because it re-tunes. When nothing is wrong, the overhead is two rounds of
stability analysis (the probe and the checkpoint). That overhead has not
been measured separately yet; for scale, the whole formaldehyde run,
including the larger-basis check, took 46 s. Experiment 1 will measure the
overhead across many molecules.

**Finding F8.** Verification is affordable compared with the cost of what
it prevents: a wrong label that looks right.

### 5.8 Summary of findings

| # | Finding | Evidence | Strength |
|---|---|---|---|
| F1 | Tuning closes the semilocal eigenvalue-gap deficit to within 0.04 eV of the ΔSCF gap | §5.1 | 2 molecules |
| F2 | A saddle-point state can produce a tuning result that passes residual-based acceptance | §5.2 | 1 case, reproduced exactly |
| F3 | Stability depends on ω; one probe is not enough | §5.2 | 1 case |
| F4 | SCF can slide back to the saddle point; unstable states must be re-checked at every later ω | §5.2 | 1 case |
| F5 | ω errors pass into eigenvalue gaps (≈ 9 eV per bohr⁻¹ locally); ΔSCF gaps hide them | §5.3 | 1 molecule |
| F6 | Caveats that cannot be fixed (an unbound anion) are reported, not hidden or discarded | §5.4 | 1 molecule, 2 basis sets |
| F7 | Results are deterministic and reproduce exactly across machines | §5.6 | 3 runs, 2 machines |
| F8 | Verification costs 3–4× when a re-tune is needed | §5.7 | 1 case |

---

## 6. Discussion and limitations

### 6.1 What the results support

**Converged is not the same as correct.** The maleic anhydride case shows a
failure that every check of execution or workflow would pass: the job ran,
the SCF converged, the inputs were valid, and the tuning residual was under
threshold. Only a check on the electronic state itself caught it. The
failure is also not exotic. It occurred in a 9-atom molecule from a
standard acceptor benchmark, at a modest basis set, with mainstream
software.

**For ML datasets,** one such label is about 9× the mean error of a
published predictor. Whether that matters in aggregate depends on how often
it happens, which is RQ2. Because the pipeline records the discarded
optimum, every molecule that needs a re-tune yields both an unverified and
a verified label. That pair allows a direct measurement of RQ3 (§7.7).

**For AI agents,** the validation approaches surveyed in §3.5 check
execution, workflows and agreement with reference values. A comparison with
reference values would catch this failure only for molecules whose answer is
already known. A gate on the electronic state is the missing piece for new
molecules.

### 6.2 Limitations and threats to validity

- **Sample size.** There is one failure case and two molecules. No claim
  about the failure rate can be made yet; that is the purpose of
  Experiment 1.
- **Geometries.** MMFF94 force-field structures, not DFT-optimized. All IPs
  and EAs are vertical at that geometry.
- **Basis sets.** def2-SVP has no diffuse functions, and def2-SVPD is still
  far from the basis-set limit, so absolute IPs and EAs, especially EAs,
  are approximate.
- **Accuracy is not established.** The results show internal consistency
  (eigenvalue gap against ΔSCF gap with the same functional), not agreement
  with experiment or CCSD(T).
- **Local stability only.** Stability analysis proves a local minimum. A
  lower state elsewhere in orbital space can still exist.
- **One functional, one tuning condition.** Only LRC-ωPBE has been tuned,
  and only with J² over *N* and *N*+1.
- **Heuristic thresholds.** The thresholds (J 0.25 and 0.50 eV, ⟨S²⟩
  deviation 0.10, basis change 0.10 eV, edge 0.01 bohr⁻¹) are reasonable
  defaults, not calibrated values. Experiment 1 will provide data to
  calibrate them.
- **Unresolved cases.** A restricted-to-unrestricted instability is
  flagged, not resolved, and ω is not re-tuned in the larger basis.
- **Caveats inherited from OT-RSH.** OT-RSH is not size-consistent [9], and ω
  depends on the system [8].
- **Literature survey.** The survey of agentic work is based on preprint
  abstracts available in December 2026.
- **Software versions.** Exact reproduction was shown with one set of
  library versions.

---

## 7. Proposed next steps

The experiments will run on a dedicated machine. The development machine is
shared with other jobs, and the reproduction runs on it took 5–35× longer
than the original runs.

### 7.1 Prerequisites for running at scale

At present the command line accepts only the eight built-in molecules. To
run hundreds of molecules unattended:

| Item | Why |
|---|---|
| Input from a SMILES file (name, SMILES) | Hundreds of molecules |
| One process per molecule; resume by skipping completed molecules | Multi-day runs; recovery after a crash |
| Record library versions, git commit and thresholds in every output | Provenance across machines |
| Wall time and SCF count per molecule in `gaps.csv` | Measure the cost of verification |
| Aggregation script: rates, distributions of Δω and Δgap, confidence intervals | Turns raw runs into the answer to RQ2 |
| Validate the new machine: `pytest`, then the formaldehyde run compared with `evidence/after_fixes/` | Confirms the same numbers before scaling up |

### 7.2 Experiment 1: the base rate of silent failures (RQ2, H1)

**Stage A, pilot (~25 molecules, one night).** The default five molecules
plus about 20 small organic molecules, at def2-SVP. Purpose: exercise the
pipeline, measure the cost per molecule, and find operational problems.

**Stage B, main study (~300 molecules).** The proposed source is **QM9,
stratified into conjugated and saturated molecules, about 150 of each**.
QM9 molecules have at most nine heavy atoms, and maleic anhydride (seven)
is QM9-sized, so the cost stays manageable. Conjugated molecules are where
OT-RSH is used and where the case-study failure occurred. The saturated
stratum tests whether failures concentrate in conjugated molecules, and
QM9 is a standard, citable source. A set of organic-semiconductor-like
molecules is the alternative: more relevant, but larger and more expensive.

**Protocol.** Every molecule is run at def2-SVP. A def2-SVPD basis check is
added for molecules flagged with an unbound anion, and for a random 10 %.

**Metrics:**

- the fraction of molecules needing a re-tune (`tuned_on_stable_states`
  WARN);
- the size of each prevented error: |Δω| = |ω<sub>pre-retune</sub> −
  ω<sub>final</sub>|, and the changes in the eigenvalue and ΔSCF gaps;
- the fraction with |Δω| > 0.01 bohr⁻¹;
- how often each check fires: solver escalation, spin contamination,
  unbound anion, ω at a bound, FAIL;
- the overhead of verification in wall time and in SCF calculations.

**Statistical power.** With about 300 molecules, zero failures gives a
95 % upper bound of about 1 % (the rule of three). An observed rate of 3 %
gives a 95 % confidence interval of about 1.6–5.6 % (Wilson score). This
sample size therefore separates "a few percent" from "under 1 %".

**Decision rule.**

- If at least a few percent of molecules have |Δω| > 0.01 bohr⁻¹, proceed
  to Experiments 2 and 3 and to the PASS-only dataset.
- If the rate is below 1 %, publish the negative result. The argument about
  ML labels then weakens, and the contribution shifts to the checks that do
  fire often (possibly anion boundness and basis convergence).

**Compute estimate.** At def2-SVP on 4 cores, runs took from 46 s
(formaldehyde) to 26 minutes (maleic anhydride, including a re-tune). For
about 300 QM9-sized molecules, that suggests roughly 1–3 days on one
dedicated workstation.

### 7.3 Accuracy and physics (RQ6)

- **Acceptor24.** Run verified tuning on the benchmark molecules, at the
  benchmark's published geometries if they are available, which removes
  the geometry confound. Compare the ΔSCF IPs and EAs and the frontier
  eigenvalues with the CCSD(T)/CBS reference [4] and with the tuned-hybrid
  results of Gallandi *et al.* [5]. Maleic anhydride gives an immediate
  first comparison.
- **The trend with conjugation.** Tuned ω should fall from naphthalene to
  anthracene to tetracene [8]; that series is already built in.
- **The default set in def2-SVPD,** with experimental IPs and EAs from the
  NIST Chemistry WebBook as an extra column, each value cited.
- **A piecewise-linearity diagnostic.** Compare ε<sub>LUMO</sub>(*N*) with
  −*A*. It needs no extra calculation, because all three states are already
  computed.

### 7.4 Method hardening

- Optimize neutral geometries with DFT before tuning.
- Optionally re-tune ω in the larger basis.
- **A structured verifier interface:** one call that returns the verdict and
  audit records as JSON, usable as a Python function or an MCP tool, with
  thresholds set by whoever runs the verifier rather than by the caller.
- Calibrate the thresholds on the Experiment 1 data.
- Try several initial guesses, to probe for lower states that local
  stability analysis cannot rule out.

### 7.5 Experiment 2: a silent-failure benchmark for agents (RQ4, H3)

The tasks are the failures found in Experiment 1, plus deliberately planted
ones: an unbound anion, ω at a bound, and an unstable state. Agents are
asked for the tuned ω and the gap under three conditions:

| Condition | What the agent has | Expected (untested) |
|---|---|---|
| Agent alone | PySCF, no checks | Reports the saddle-point ω |
| Checks as optional tools | OmegaGuard's checks, called at the agent's discretion | Sometimes skips them |
| Checks as a gate | Results leave only through OmegaGuard's verdict | Catches the failure |

**Metrics:** the error against the verified value (Δω, Δgap); the detection
rate (did the agent flag the problem?); the false-alarm rate; compute per
task. **Controls:** the same model and tools in every condition, with
repeated runs per task.

### 7.6 Experiment 3: an agent on the WARN/FAIL queue (RQ5)

Fixed rules handle known failure modes. What they cannot fix needs
judgment:

- an unbound anion calls for a larger basis, or for tuning on the IP
  condition alone;
- a restricted-to-unrestricted instability may indicate diradical
  character.

This is where an agent could add something rules cannot. **Metrics:** the
fraction of WARN/FAIL cases resolved to a verified PASS; the compute per
resolution; and the number of attempts to change checks or thresholds,
which must be blocked and logged. The verifier must be read-only to the
agent; otherwise "resolved" will start to mean "threshold loosened".

### 7.7 The ML layer (RQ3)

- **A PASS-only dataset of tuned ω,** from Experiment 1 and its extensions.
- **A label ablation.** Train the same model on unverified labels (from the
  `pre_retune_*` columns where a re-tune happened) and on verified labels,
  then test both on a held-out verified set. The difference in error
  answers RQ3 directly.
- **An ω predictor with a domain-of-applicability test,** which falls back
  to explicit, verified tuning for molecules unlike its training data.
- **Later:** molecular crystals with screened tuned functionals
  (WOT-SRSH [7]).

### 7.8 Roadmap and decision gates

| Phase | Work | Output | Gate to the next phase |
|---|---|---|---|
| 0. Ready to scale | §7.1 prerequisites; validate the new machine | Tagged release | Tests pass; formaldehyde matches `evidence/after_fixes/` |
| 1. Pilot | Stage A, ~25 molecules | Cost model; operational fixes | Clean run; cost per molecule known |
| 2. Base rate | Stage B, ~300 molecules | Answer to RQ2; dataset v0 | Decision rule (§7.2) |
| 3. Accuracy | Acceptor24; acene series | Answer to RQ6 | Can run in parallel with phase 2 |
| 4. Agents | Experiment 2, then Experiment 3 | Benchmark and results (RQ4, RQ5) | Needs failures from phase 2 and the verifier interface (§7.4) |
| 5. ML | Label ablation; PASS-only predictor | Answer to RQ3 | Needs phase 2 |

---

## 8. Conclusion

OT-RSH turns DFT orbital energies into physically meaningful numbers, but
its tuning loop can fail silently. A saddle-point SCF solution produced an
ω error of 0.047 bohr⁻¹ and an eigenvalue-gap error of 0.42 eV, and it
passed residual-based acceptance. OmegaGuard shows that standard,
deterministic physics checks applied systematically inside the tuning loop
catch this failure and repair it automatically, at moderate cost and with
a complete audit trail. The results reproduce exactly. What is not yet
known is how often this happens. The next step, a stratified base-rate
study of about 300 molecules, answers that question. Its result decides
whether electronic-state verification is essential infrastructure for ML
datasets and AI agents, or a safety margin.

---

## Appendix A: Reproducing the results

Tested environment: Linux; Python 3.11.8; PySCF 2.15.1; RDKit 2026.09.3;
SciPy 1.17.1; NumPy 2.4.6; Matplotlib 3.11.2.

```bash
git clone https://github.com/WillNovus/OmegaGuard.git && cd OmegaGuard
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt pytest
pytest                                   # 29 tests

# Formaldehyde with a basis check (~1 min on an idle machine)
python ot_rsh_gaps.py --molecules formaldehyde --basis def2-svp \
    --basis-check def2-svpd --out repro
diff evidence/after_fixes/formaldehyde/gaps.csv repro/gaps.csv
diff <(jq -c 'del(.time)' evidence/after_fixes/formaldehyde/audit.jsonl) \
     <(jq -c 'del(.time)' repro/audit.jsonl)

# The maleic anhydride case study (~26 min on 4 cores)
python ot_rsh_gaps.py --molecules maleic_anhydride --basis def2-svp --out repro_ma

# Search-window refinement test (~2 min)
python test_refinement.py
```

With these library versions, the tables should be byte-identical to
`evidence/after_fixes/`. With other versions, small numerical differences
are possible.

## Appendix B: Evidence index

| Path in `evidence/` | Code version | Shows |
|---|---|---|
| `run1_before_retune.log`, `run1_audit.jsonl` | Earlier loop | The instability detected but not repaired: WARN, ω = 0.4326 |
| `run3_verified.log`, `run3_verified/` | Before the code-review fixes | Detection and repair: PASS, ω = 0.3852 |
| `formaldehyde/` | Before the code-review fixes | Unbound anion and basis check: WARN |
| `test_refinement.log` | Before the code-review fixes | Recovery from a bad search window |
| `after_fixes/maleic_anhydride/` | Current | Same numbers; discarded optimum logged (ΔSCF 10.636 eV); corrected tuning plot |
| `after_fixes/formaldehyde/` | Current | Same numbers; def2-SVPD anion still unbound (+0.58 eV) |
| `after_fixes/test_refinement.log` | Current | Same trace; PASS |

Details: [case-study.md](case-study.md).

## Appendix C: Glossary

| Term | Meaning |
|---|---|
| ω | Range-separation parameter (bohr⁻¹); 1/ω is roughly the distance at which exchange switches from semilocal to exact |
| J | Tuning residual: the square root of J², in eV |
| Eigenvalue gap | ε<sub>LUMO</sub> − ε<sub>HOMO</sub> of the neutral molecule |
| ΔSCF gap | *I* − *A* from the total energies of three charge states |
| Saddle point | A converged SCF solution that is stationary but not a minimum; its energy and orbitals are wrong |
| Stability analysis | Diagonalizing the orbital Hessian to test whether a solution is a local minimum (internal) or whether a lower unrestricted solution exists (external) |
| Sticky stability | Re-checking at every later ω any state found unstable once |
| Re-tune | Running the ω search again from stabilized states after an instability at the tuned ω |
| PASS / WARN / FAIL | Usable / usable with a stated caveat / do not use |
| `check@stage` | A flag naming an unresolved check and the stage where it fired |

---

## References

Statements about cited work are based on the published abstracts and
publisher summaries. In particular, references 17 and 21–31 were consulted
as abstracts only and should be checked against the full texts before this
paper's comparison is relied on.

1. T. Stein, H. Eisenberg, L. Kronik, R. Baer, "Fundamental gaps in finite
   systems from eigenvalues of a generalized Kohn–Sham method," *Phys. Rev.
   Lett.* **105**, 266802 (2010).
2. L. Kronik, T. Stein, S. Refaely-Abramson, R. Baer, "Excitation gaps of
   finite-sized systems from optimally tuned range-separated hybrid
   functionals," *J. Chem. Theory Comput.* **8**, 1515 (2012).
3. S. Refaely-Abramson, S. Sharifzadeh, N. Govind, J. Autschbach,
   J. B. Neaton, R. Baer, L. Kronik, "Quasiparticle spectra from a
   nonempirical optimally tuned range-separated hybrid density functional,"
   *Phys. Rev. Lett.* **109**, 226405 (2012).
4. D. R. Richard, M. S. Marshall, O. Dolgounitcheva, J. V. Ortiz,
   J.-L. Brédas, N. Marom, C. D. Sherrill, "Accurate ionization potentials
   and electron affinities of acceptor molecules I. Reference data at the
   CCSD(T) complete basis set limit," *J. Chem. Theory Comput.* **12**, 595
   (2016).
5. L. Gallandi, N. Marom, P. Rinke, T. Körzdörfer, "Accurate ionization
   potentials and electron affinities of acceptor molecules II.
   Non-empirically tuned long-range corrected hybrid functionals,"
   *J. Chem. Theory Comput.* **12**, 605 (2016).
6. J. W. Knight *et al.*, "Accurate ionization potentials and electron
   affinities of acceptor molecules III. A benchmark of GW methods,"
   *J. Chem. Theory Comput.* **12**, 615 (2016).
7. D. Wing, G. Ohad, J. B. Haber, M. R. Filip, S. E. Gant, J. B. Neaton,
   L. Kronik, "Band gaps of crystalline solids from Wannier-localization-based
   optimal tuning of a screened range-separated hybrid functional,"
   *PNAS* **118**, e2104556118 (2021).
8. T. Körzdörfer, J. S. Sears, C. Sutton, J.-L. Brédas, "Long-range
   corrected hybrid functionals for π-conjugated systems: Dependence of the
   range-separation parameter on conjugation length," *J. Chem. Phys.*
   **135**, 204107 (2011).
9. A. Karolewski, L. Kronik, S. Kümmel, "Using optimally tuned range
   separated hybrid functionals in ground-state calculations: Consequences
   and caveats," *J. Chem. Phys.* **138**, 204115 (2013).
10. J. P. Perdew, R. G. Parr, M. Levy, J. L. Balduz, "Density-functional
    theory for fractional particle number: derivative discontinuities of
    the energy," *Phys. Rev. Lett.* **49**, 1691 (1982).
11. P. Mori-Sánchez, A. J. Cohen, W. Yang, "Localization and delocalization
    errors in density functional theory and implications for band-gap
    prediction," *Phys. Rev. Lett.* **100**, 146401 (2008).
12. M. A. Rohrdanz, K. M. Martins, J. M. Herbert, "A long-range-corrected
    density functional that performs well for both ground-state properties
    and time-dependent density functional theory excitation energies,
    including charge-transfer excited states," *J. Chem. Phys.* **130**,
    054112 (2009).
13. O. A. Vydrov, G. E. Scuseria, "Assessment of a long-range corrected
    hybrid functional," *J. Chem. Phys.* **125**, 234109 (2006).
14. C.-W. Ju, E. J. French, N. Geva, A. W. Kohn, Z. Lin, "Stacked ensemble
    machine learning for range-separation parameters," *J. Phys. Chem.
    Lett.* **12**, 9516 (2021).
15. A. Fabrizio, B. Meyer, C. Corminboeuf, "Learning the energy curvature
    versus particle number in approximate density functionals," *J. Chem.
    Phys.* (2020); [arXiv:2002.06929](https://arxiv.org/abs/2002.06929).
16. C. Duan, J. P. Janet, F. Liu, A. Nandy, H. J. Kulik, "Learning from
    failure: predicting electronic structure calculation outcomes with
    machine learning models," *J. Chem. Theory Comput.* **15**, 2331 (2019).
17. L. Dong, F. Liu, "Early detection and recovery of SCF convergence
    failures in automated quantum chemistry workflows via time-series
    learning," *J. Chem. Theory Comput.* (2026),
    doi:10.1021/acs.jctc.6c00928.
18. P. C. St. John *et al.*, "Quantum chemical calculations for over 200,000
    organic radical species and 40,000 associated closed-shell molecules,"
    *Sci. Data* **7**, 244 (2020).
19. S. Senthil, S. Chakraborty, R. Ramakrishnan, "Troubleshooting unstable
    molecules in chemical space," *Chem. Sci.* **12**, 5566 (2021).
20. Q. Sun *et al.*, "Recent developments in the PySCF program package,"
    *J. Chem. Phys.* **153**, 024109 (2020).
21. El Agente Q, [arXiv:2505.02484](https://arxiv.org/abs/2505.02484).
22. DREAMS: Density Functional Theory Based Research Engine for Agentic
    Materials Simulation, [arXiv:2507.14267](https://arxiv.org/abs/2507.14267).
23. QUASAR: A Universal Autonomous System for Atomistic Simulation and a
    Benchmark of Its Capabilities, [arXiv:2602.00185](https://arxiv.org/abs/2602.00185).
24. AutoDFT: A Closed-Loop Multi-Agent Framework for Autonomous DFT
    Calculations, [arXiv:2605.26179](https://arxiv.org/abs/2605.26179).
25. Evaluating a 4B open-weights local LLM for agentic DFT workflows: a
    literature reproducibility audit, [arXiv:2608.29665](https://arxiv.org/abs/2608.29665).
26. Can Autonomous LLM Agents Execute Multireference Quantum Chemistry
    Calculations?, [arXiv:2609.13357](https://arxiv.org/abs/2609.13357).
27. CompMat-Bench: Benchmarking AI Agents for Computational Materials
    Science, [arXiv:2610.00636](https://arxiv.org/abs/2610.00636).
28. LatticeMind: A Validation-Gated Agentic Framework for Density Functional
    Theory Workflows, [arXiv:2610.26869](https://arxiv.org/abs/2610.26869).
29. DFT-Agent Bench: Scaffold Effects and Execution Provenance in Autonomous
    DFT, [arXiv:2611.10629](https://arxiv.org/abs/2611.10629).
30. Crucible: Evaluating LLM Agents in Executable Chemistry Research
    Environments, [arXiv:2611.34254](https://arxiv.org/abs/2611.34254).
31. Keeping the Agent Out of the Hot Loop: Self-Healing DFT Workflows Across
    HPC Centers, [arXiv:2611.34958](https://arxiv.org/abs/2611.34958).
