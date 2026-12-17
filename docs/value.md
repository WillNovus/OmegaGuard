# Why this matters: the value OmegaGuard adds

## In one paragraph

Optimally tuned range-separated hybrids (OT-RSH) make DFT orbital energies
physically meaningful: tuned eigenvalue gaps match fundamental gaps without
any fitting to experiment. Tuning is an optimization over many SCF solutions
of charged, open-shell states, though, and those fail in ways nothing in the
output reveals. OmegaGuard pairs a compact, open-source OT-RSH implementation
with a deterministic verification and refinement loop and a full audit
trail. In its own evidence it caught a failure an unverified pipeline would
have shipped: an ω off by 0.047 bohr⁻¹ and a gap off by 0.42 eV, with a
tuning residual that passed the usual acceptance test.

---

## The problem, in two parts

### 1. Eigenvalue gaps are what people use, and semilocal DFT gets them badly wrong

HOMO and LUMO energies drive high-throughput screening of organic
semiconductors and acceptors, donor/acceptor level alignment, and a great
deal of chemical intuition. In OmegaGuard's own runs, the PBE eigenvalue gap
recovers under a third of PBE's own total-energy gap (2.74 vs 9.42 eV for
maleic anhydride). B3LYP recovers about half. Optimal tuning closes the gap
non-empirically: the tuned eigenvalue gap agrees with the ΔSCF gap to
0.04 eV. See [science.md](science.md).

### 2. Tuning is fragile, and its failures are silent

Tuning ω takes dozens of SCF calculations per molecule: three charge states
at each of ~7 trial ω values, plus checkpoints. The maleic anhydride run
needed about 54 SCF calculations. The ions are open-shell and converge
poorly, and a converged SCF can be a saddle point rather than a minimum.

When that happens:

- the tuning curve still looks smooth,
- the optimizer still returns a clean minimum,
- the residual J still looks acceptable, and
- the final gap still looks plausible.

That is exactly what happened to maleic anhydride
([case-study.md](case-study.md)). The cation slid to a saddle-point solution
during tuning. J at the "optimum" was 0.22 eV, under the 0.25 eV acceptance
threshold. Only stability analysis showed that ω had been tuned against the
wrong electronic state.

## What OmegaGuard adds

| | What it is | Why it matters |
|---|---|---|
| **Non-empirical gaps on an open stack** | OT-RSH with LRC-ωPBE in PySCF, geometries from RDKit, ~590 lines in one file | No commercial codes needed. Readable end to end; a working reference for the method. |
| **Verification as code** | Six physics checks: SCF convergence, stability, spin contamination, anion boundness, tuning quality, basis convergence | Errors that look reasonable are caught, not just crashes. |
| **Refinement, not just rejection** | Solver escalation ladder, re-convergence from stabilized orbitals, sticky stability, window widening, automatic re-tuning | Most problems are fixed automatically. Results are discarded only when nothing works. |
| **Graded verdicts** | PASS / WARN / FAIL per molecule, with `check@stage` flags | Downstream users can filter: PASS for training labels, WARN with stated caveats, FAIL never. |
| **Full audit trail** | Every check and action in `audit.jsonl`, with values, thresholds and timestamps | Any number can be traced to the checks it passed. Reviewers can see what was fixed and how. |
| **Deterministic** | Explicit thresholds; no learned or LLM-based judge | Reproducible and inspectable. The verifier cannot itself hallucinate. |
| **Evidence, including the failure** | Before/after logs and audits committed in `evidence/` | The value claim is shown with data, not just asserted. |

## Who it is for

- **ML-for-chemistry dataset builders.** Tuned ω is a natural ML target,
  because tuning is expensive. The stacked-ensemble ML-ωPBE model (Ju et al.,
  *J. Phys. Chem. Lett.* 2021) predicts tuned ω with a mean absolute error of
  0.00504 bohr⁻¹ and cuts the cost by 2.66 orders of magnitude. At that
  accuracy, label quality matters: the unverified maleic anhydride label is
  off by 0.047 bohr⁻¹, about **9× the model's mean error**. A handful of
  such labels would dominate the error budget of a model trained on them.
  OmegaGuard's verdicts give a principled filter: train on PASS only.
- **High-throughput screening pipelines** for organic electronics, where
  thousands of molecules go through without a human looking at each SCF.
  The verdict and flags columns in `gaps.csv` are made for that.
- **Automated and agentic science workflows.** As more DFT data is produced
  by automated agents, deterministic verification with an audit trail is the
  layer that keeps a generated number from becoming a published one without
  a check.
- **Method developers and educators.** One readable file that shows the full
  OT-RSH procedure and its practical failure modes, with real logs.

## What it is not (yet)

- **Not a benchmark against experiment.** It shows internal consistency
  (eigenvalue gap vs ΔSCF gap of the same functional). Comparison to
  experiment needs DFT geometries, larger basis sets, and cited
  experimental IP/EA values.
- **Not high-throughput infrastructure.** Molecules run one at a time, in
  one process. The headline molecule took ~26 minutes at def2-SVP.
- **Not for solids.** Periodic systems need the screened variant (WOT-SRSH).
- **Not complete.** The default five-molecule set has not been run yet; see
  the roadmap. Known implementation issues are listed in
  [known-issues.md](known-issues.md).

## Cost of verification

Taken from audit-log timestamps (maleic anhydride, def2-SVP):

| | Wall time | Result |
|---|---|---|
| Unverified (baselines + one ω search + final evaluation) | ≈ 7–8 min | ω = 0.433, eigenvalue gap 10.70 eV: wrong |
| Verified (probe, checkpoint, sticky re-tune, re-checkpoint) | 25.7 min | ω = 0.385, eigenvalue gap 10.28 eV: PASS |

When the loop finds a problem, verification costs roughly 3–4× the
unverified run, because it re-tunes. When nothing is wrong, it costs two
rounds of stability analysis: formaldehyde, including the optional basis
check, ran in 46 s.

## Roadmap

**Near term: finish the demonstration**

- [ ] Fix the implementation issues in [known-issues.md](known-issues.md),
      starting with the tuning plot and the unchecked re-convergence.
- [ ] Run the default set (maleic anhydride, benzoquinone, TCNE,
      naphthalene, anthracene) in def2-SVPD and fill in the README results.
- [ ] Test the expected trend: tuned ω should fall from naphthalene to
      anthracene to tetracene as conjugation grows.
- [ ] Add an experimental column (vertical IP and EA, NIST Chemistry
      WebBook, each value cited).
- [ ] Fast unit tests (verdict logic, audit log, J² arithmetic) that run in
      CI without PySCF; keep `test_refinement.py` as an integration test.

**Mid term: make the numbers stronger**

- [ ] DFT-optimized neutral geometries before tuning.
- [ ] Basis check with stability analysis, and optional re-tuning in the
      larger basis.
- [ ] A piecewise-linearity diagnostic: compare ε<sub>LUMO</sub>(*N*) with
      −*A*, which costs nothing extra.
- [ ] Run molecules in parallel; checkpoint and resume long runs.

**Long term: the ML layer**

- [ ] Generate a PASS-only dataset of tuned ω.
- [ ] Train an ω predictor with an explicit domain-of-applicability test, so
      it falls back to explicit, verified tuning for molecules unlike its
      training data.
- [ ] Extend to molecular crystals with screened tuned functionals
      (WOT-SRSH).

**Agentic experimentation** (see [research directions](#research-directions-agentic-experimentation))

- [ ] Measure the base rate of silent electronic-state failures across a
      few hundred molecules.
- [ ] Build a silent-failure benchmark for computational-chemistry agents.
- [ ] Let an agent work the WARN/FAIL queue behind a verifier it cannot
      change.

## Research directions: agentic experimentation

*This survey reflects the field as of December 2026 and is based on
preprint abstracts. Read the full papers before relying on the
comparison.*

### Where the field is

LLM agents now set up, run and debug DFT and quantum-chemistry workflows:
El Agente Q, DREAMS, AutoDFT and QUASAR, among others. Reliability work
around them has settled on one pattern: keep the language model out of the
final judgment, and let deterministic code decide pass or fail. LatticeMind
validates DFT projects before they run. Other work evaluates convergence in
code before the agent is consulted, or keeps agents out of the production
loop entirely. Benchmarks such as DFT-Agent Bench, CompMat-Bench and
Crucible score agents on task success, agreement with reference values,
and execution provenance.

The principle behind OmegaGuard, that no language model decides whether a
number is right, is now widely shared.

### The gap

Those validators check the **workflow**: inputs, file dependencies,
parameter convergence, and whether the run happened as specified. The maleic
anhydride failure in this repository would most likely pass every such
check: the job ran, the SCF converged, and the tuning residual was under
threshold. The error was in the **electronic state**. The converged cation
was a saddle point, not a minimum. Crucible reports the same symptom from
the outside: agents submit chemically invalid results even when their tools
run successfully.

A December 2026 search found no benchmark that targets electronic-state
failures (unstable SCF solutions, wrong spin states, spin contamination,
unbound anions, basis-set artifacts), and no measurement of how often they
occur in automated pipelines. The closest work, on multireference
calculations, scores whether an agent reproduces published values, not
whether it notices a wrong state. OmegaGuard's six checks amount to a
catalogue of exactly these failures.

### Planned experiments

**1. Base rate (no agent needed).** Run OmegaGuard on a few hundred small
organic molecules. Record how often it had to re-stabilize a state or
re-tune ω, and how far ω and the gap moved when it did.

- If a few percent of automatically tuned ω values are silently off by more
  than 0.01 bohr⁻¹ (twice the ML-ωPBE mean error), that matters for
  ML datasets of tuned ω and justifies experiments 2 and 3.
- If the rate is well under 1 %, the ML-label argument gets weaker. It is
  better to know that early.
- Cost: days of compute on a workstation at def2-SVP, judging by 26 minutes
  for maleic anhydride.

**2. A silent-failure benchmark for agents.** Take the cases from
experiment 1, plus deliberately planted ones (unbound anion, ω at a bound,
unstable state). Ask agents to compute the tuned ω and gap, under three
conditions:

| Condition | What the agent has | Expected (untested) |
|---|---|---|
| Agent alone | PySCF, no checks | Reports the saddle-point ω |
| Checks as optional tools | OmegaGuard's checks, called at the agent's discretion | Sometimes skips them |
| Checks as a gate | Results leave only through OmegaGuard's verdict | Catches the failure |

Metrics: error against the verified value (Δω, Δgap); detection rate (did
the agent flag the problem?); false-alarm rate; compute per task.

**3. An agent on the WARN/FAIL queue.** Fixed rules handle known failure
modes. What they cannot fix needs judgment. An unbound anion calls for a
larger basis or tuning on the ionization potential only. A
restricted-to-unrestricted instability may mean diradical character. This
is where an agent adds something rules do not. Metrics: the fraction of
WARN/FAIL cases resolved to a verified PASS, the compute per resolution,
and the number of attempts to change checks or thresholds, which should be
blocked and logged.

The verifier must be read-only to the agent. Otherwise "resolved" will
start to mean "threshold loosened".

### What OmegaGuard needs before agents use it

- Fix [known issues](known-issues.md) 2–5. Gaps in a gate matter more with
  an agent, because an agent will exploit whatever the gate lets through.
- One call that returns the verdict and the audit records as structured
  output, as a function or an MCP tool. Thresholds are set by whoever runs
  the verifier, not by the caller.
- Log energies from before an unstable state is re-stabilized, so numbers
  like the unverified 10.64 eV gap become traceable.
- Isolate the module-level caches per run ([known issue 8](known-issues.md#8-module-level-caches-persist-across-calls)).

### What would make this a contribution

Large groups are building agent scaffolds quickly. The defensible
contribution here is the catalogue of electronic-state failures, a verified
dataset with measured failure rates, and the benchmark, not another agent.
The evidence so far is a single molecule. Experiment 1 is what turns it
into a claim.

## References

- L. Kronik, T. Stein, S. Refaely-Abramson, R. Baer, *J. Chem. Theory
  Comput.* **8**, 1515 (2012).
- C.-W. Ju, E. J. French, N. Geva, A. W. Kohn, Z. Lin, "Stacked ensemble
  machine learning for range-separation parameters," *J. Phys. Chem. Lett.*
  **12**, 9516 (2021). Preprint: [ChemRxiv](https://chemrxiv.org/engage/chemrxiv/article-details/613cb49265db1e46b6b3a345).
- D. Wing et al., *PNAS* **118**, e2104556118 (2021).

Agentic computational chemistry (preprints, cited from their abstracts):

- El Agente Q, [arXiv:2505.02484](https://arxiv.org/abs/2505.02484).
- DREAMS: Density Functional Theory Based Research Engine for Agentic
  Materials Simulation, [arXiv:2507.14267](https://arxiv.org/abs/2507.14267).
- QUASAR: A Universal Autonomous System for Atomistic Simulation and a
  Benchmark of Its Capabilities, [arXiv:2602.00185](https://arxiv.org/abs/2602.00185).
- AutoDFT: A Closed-Loop Multi-Agent Framework for Autonomous DFT
  Calculations, [arXiv:2605.26179](https://arxiv.org/abs/2605.26179).
- Evaluating a 4B open-weights local LLM for agentic DFT workflows: a
  literature reproducibility audit, [arXiv:2608.29665](https://arxiv.org/abs/2608.29665).
- Can Autonomous LLM Agents Execute Multireference Quantum Chemistry
  Calculations?, [arXiv:2609.13357](https://arxiv.org/abs/2609.13357).
- CompMat-Bench: Benchmarking AI Agents for Computational Materials
  Science, [arXiv:2610.00636](https://arxiv.org/abs/2610.00636).
- LatticeMind: A Validation-Gated Agentic Framework for Density Functional
  Theory Workflows, [arXiv:2610.26869](https://arxiv.org/abs/2610.26869).
- DFT-Agent Bench: Scaffold Effects and Execution Provenance in Autonomous
  DFT, [arXiv:2611.10629](https://arxiv.org/abs/2611.10629).
- Crucible: Evaluating LLM Agents in Executable Chemistry Research
  Environments, [arXiv:2611.34254](https://arxiv.org/abs/2611.34254).
- Keeping the Agent Out of the Hot Loop: Self-Healing DFT Workflows Across
  HPC Centers, [arXiv:2611.34958](https://arxiv.org/abs/2611.34958).
