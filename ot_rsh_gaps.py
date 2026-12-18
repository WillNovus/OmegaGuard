"""
Optimally tuned range-separated hybrid (OT-RSH) gaps for small molecules,
with an automatic verification and refinement loop.

Science (Stein, Kronik, Baer; Kronik et al., JCTC 2012):
  * Semilocal DFT (PBE): the Kohn-Sham eigenvalue gap (LUMO - HOMO) is much
    smaller than the fundamental gap from total energies (IP - EA).
  * OT-RSH: tune the range-separation parameter omega per molecule so the HOMO
    energies obey the ionization-potential theorem for the neutral and the
    anion. The eigenvalue gap then agrees with the total-energy gap.

    J^2(omega) = [eps_HOMO(N) + IP(N)]^2 + [eps_HOMO(N+1) + IP(N+1)]^2,
    with IP(N+1) = EA(N).

Verification (every result is checked before it is trusted):
  1. SCF convergence     - escalating solver ladder; FAIL if nothing converges
  2. Stability analysis  - internal (and RKS->UKS external) instabilities;
                           unstable solutions are re-converged from the
                           stabilised orbitals (escalating the solver if that
                           re-convergence stalls), and omega is re-tuned if
                           the tuned omega rested on an unstable state
  3. Spin contamination  - <S^2> of the open-shell ions vs the exact value
  4. Anion boundness     - a positive anion HOMO means EA (and so omega) is a
                           basis-set artefact
  5. Tuning quality      - J at the optimum is small, and omega is not stuck
                           at a search bound (bounds are widened once if so,
                           after every search including a re-tune)
  6. Basis convergence   - optional: recompute at the tuned omega in a larger
                           basis, with checks 1-4, and compare gaps

Each check records PASS / WARN / FAIL, and every refinement action is written
to an audit log (results/audit.jsonl), so a result can be traced end to end.

Usage:
    python ot_rsh_gaps.py --quick
    python ot_rsh_gaps.py
    python ot_rsh_gaps.py --molecules benzene naphthalene --basis-check def2-tzvpd
"""

from __future__ import annotations

import argparse
import csv
import json
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from pyscf import gto, dft
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.optimize import minimize_scalar

HARTREE_TO_EV = 27.211386245988

# Electron acceptors and acenes. Molecules with a bound anion (positive
# electron affinity) give the cleanest demonstration; benzene and naphthalene
# have unbound anions in reality, so their EA depends strongly on the basis.
MOLECULES = {
    "formaldehyde": "C=O",                   # tiny; unbound anion (tests check 4)
    "tcne": "N#CC(C#N)=C(C#N)C#N",           # tetracyanoethylene, strong acceptor
    "benzoquinone": "O=C1C=CC(=O)C=C1",
    "maleic_anhydride": "O=C1OC(=O)C=C1",
    "benzene": "c1ccccc1",
    "naphthalene": "c1ccc2ccccc2c1",
    "anthracene": "c1ccc2cc3ccccc3cc2c1",
    "tetracene": "c1ccc2cc3cc4ccccc4cc3cc2c1",
}
DEFAULT_SET = ["maleic_anhydride", "benzoquinone", "tcne", "naphthalene", "anthracene"]
QUICK_SET = ["maleic_anhydride", "benzoquinone"]

DEFAULT_BOUNDS = (0.05, 0.6)   # omega search window, bohr^-1
WIDE_BOUNDS = (0.01, 1.2)      # used once if the optimum sits on an edge


# ------------------------------------------------------------- thresholds --
@dataclass
class Thresholds:
    s2_deviation: float = 0.10      # |<S^2> - S(S+1)| above this -> WARN
    j_warn_ev: float = 0.25         # J at optimum above this -> WARN
    j_fail_ev: float = 0.50         # J at optimum above this -> FAIL
    omega_edge: float = 0.01        # omega this close to a bound -> refine
    basis_gap_ev: float = 0.10      # gap change with larger basis -> WARN
    stability_retries: int = 2      # re-convergence attempts after instability


# -------------------------------------------------------------- audit log --
class AuditLog:
    """Structured record of every check and every refinement action."""

    def __init__(self) -> None:
        self.records: list[dict] = []

    def add(self, molecule: str, stage: str, check: str, status: str,
            value=None, threshold=None, action: str | None = None,
            detail: str | None = None) -> None:
        rec = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "molecule": molecule,
               "stage": stage, "check": check, "status": status}
        if value is not None:
            rec["value"] = round(float(value), 5)
        if threshold is not None:
            rec["threshold"] = threshold
        if action:
            rec["action"] = action
        if detail:
            rec["detail"] = detail
        self.records.append(rec)
        if status != "PASS" or action:
            msg = f"    [{status}] {stage}/{check}"
            if value is not None:
                msg += f" value={float(value):.4g}"
            if action:
                msg += f" -> {action}"
            if detail:
                msg += f" ({detail})"
            print(msg, flush=True)

    def for_molecule(self, molecule: str) -> list[dict]:
        return [r for r in self.records if r["molecule"] == molecule]

    def write(self, out: Path) -> None:
        with open(out / "audit.jsonl", "w") as f:
            for r in self.records:
                f.write(json.dumps(r) + "\n")
        flagged = [r for r in self.records
                   if r["status"] != "PASS" or r.get("action") or r.get("detail")]
        lines = ["| Molecule | Stage | Check | Status | Value | Action / detail |",
                 "|---|---|---|---|---|---|"]
        for r in flagged:
            val = "" if "value" not in r else f"{r['value']:.4g}"
            note = "; ".join(x for x in (r.get("action"), r.get("detail")) if x)
            lines.append(f"| {r['molecule']} | {r['stage']} | {r['check']} "
                         f"| {r['status']} | {val} | {note} |")
        if len(lines) == 2:
            lines.append("| – | – | – | all checks passed | – | – |")
        (out / "audit.md").write_text(
            "Checks that did not pass cleanly, and refinement actions taken.\n\n"
            + "\n".join(lines) + "\n")


class ScfFailure(RuntimeError):
    pass


# ---------------------------------------------------------------- geometry --
def geometry_from_smiles(smiles: str, seed: int = 7) -> str:
    """3D geometry from SMILES: ETKDG embedding + MMFF optimisation.

    Good enough for a demonstration. For publication-quality numbers,
    re-optimise the neutral geometry with DFT first.
    """
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=seed) != 0:
        raise RuntimeError(f"RDKit could not embed {smiles}")
    AllChem.MMFFOptimizeMolecule(mol)
    conf = mol.GetConformer()
    return "; ".join(
        f"{a.GetSymbol()} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}"
        for a, p in zip(mol.GetAtoms(), conf.GetPositions())
    )


# --------------------------------------------------------------------- SCF --
@dataclass
class ScfResult:
    energy: float                  # Hartree
    homo: float                    # Hartree (highest occupied, either spin)
    lumo: float                    # Hartree (lowest unoccupied, either spin)
    solver: str                    # which rung of the ladder converged
    s2: float | None = None        # <S^2> for open shell
    s2_exact: float | None = None
    stable: bool | None = None     # None = not checked
    notes: list[str] = field(default_factory=list)


# Last converged density matrix per (geometry, basis, charge). Reusing it as
# the starting guess for the next omega cuts SCF time by a large factor.
_DM_CACHE: dict[tuple[str, str, int], np.ndarray] = {}
# States (geometry, basis, functional, charge) found unstable at least once.
_STICKY_STABILITY: set[tuple[str, str, str, int]] = set()


def reset_caches() -> None:
    """Forget cached densities and sticky-stability flags.

    study() calls this per molecule, so results never depend on what ran
    earlier in the same process.
    """
    _DM_CACHE.clear()
    _STICKY_STABILITY.clear()


def _build(atoms: str, basis: str, xc: str, charge: int, omega: float | None):
    n_neutral = gto.M(atom=atoms, basis="sto-3g", verbose=0).nelectron
    spin = (n_neutral - charge) % 2  # doublet for odd electron counts
    mol = gto.M(atom=atoms, basis=basis, charge=charge, spin=spin, verbose=0)
    mf = dft.RKS(mol) if spin == 0 else dft.UKS(mol)
    mf.xc = xc
    if omega is not None:
        mf.omega = omega
    mf = mf.density_fit()
    mf.conv_tol = 1e-8
    mf.max_cycle = 150
    return mol, mf


def _frontier(mf, open_shell: bool) -> tuple[float, float]:
    mo_e, mo_occ = mf.mo_energy, mf.mo_occ
    if not open_shell:
        return float(mo_e[mo_occ > 0].max()), float(mo_e[mo_occ == 0].min())
    occ = np.concatenate([mo_e[s][mo_occ[s] > 0] for s in (0, 1)])
    vir = np.concatenate([mo_e[s][mo_occ[s] == 0] for s in (0, 1)])
    return float(occ.max()), float(vir.min())


# Check 1: solver ladder for a fresh SCF. Each rung runs only if the one
# before it failed. Entries: (name, attribute overrides or None for the
# second-order solver, start from the cached density?).
_LADDER = (
    ("diis", {}, True),
    ("diis_fresh_guess", {"init_guess": "atom"}, False),
    ("level_shift_damping", {"level_shift": 0.3, "damp": 0.5, "max_cycle": 300}, False),
    ("second_order", None, False),
)
# Escalation when re-converging from stabilised orbitals stalls. Both rungs
# start from the stabilised density.
_RESTAB_LADDER = (
    ("restab_level_shift_damping", {"level_shift": 0.3, "damp": 0.5, "max_cycle": 300}),
    ("restab_second_order", None),
)


def _run_rung(atoms: str, basis: str, xc: str, charge: int,
              omega: float | None, opts: dict | None, dm0):
    """Build a fresh SCF object, apply one rung's settings, and run it."""
    mol, mf = _build(atoms, basis, xc, charge, omega)
    if opts is None:              # second-order (Newton) solver
        mf = mf.newton()
    else:
        for k, v in opts.items():
            setattr(mf, k, v)
    mf.kernel(dm0=dm0)
    return mol, mf


def _reconverge(mf, dm, atoms: str, basis: str, xc: str, charge: int,
                omega: float | None, log: AuditLog, molecule: str, tag: str):
    """Re-converge from stabilised orbitals, and escalate if that stalls.

    The first attempt reuses the solver settings that converged the state in
    the first place. A result is only accepted if it converged.
    """
    mf.kernel(dm0=dm)
    if mf.converged:
        return mf
    log.add(molecule, tag, "scf_convergence", "WARN",
            action="re-convergence from stabilised orbitals stalled; escalating")
    for name, opts in _RESTAB_LADDER:
        _, mf = _run_rung(atoms, basis, xc, charge, omega, opts, dm)
        if mf.converged:
            log.add(molecule, tag, "scf_convergence", "PASS",
                    action=f"re-converged with {name}")
            return mf
        log.add(molecule, tag, "scf_convergence", "WARN",
                action=f"{name} did not converge; escalating")
    log.add(molecule, tag, "scf_convergence", "FAIL",
            detail="could not re-converge from stabilised orbitals")
    raise ScfFailure(f"{molecule} {tag}: re-convergence from stabilised orbitals failed")


def solve(atoms: str, basis: str, xc: str, charge: int, omega: float | None,
          log: AuditLog, molecule: str, stage: str,
          check_stability: bool = False,
          thr: Thresholds | None = None) -> ScfResult:
    """One charge state, with a convergence ladder and optional stability check."""
    thr = thr or Thresholds()
    key = (atoms, basis, charge)
    label = {0: "neutral", 1: "cation", -1: "anion"}[charge]
    tag = f"{stage}:{label}"

    # Check 1: convergence ladder.
    mol = mf = None
    solver = None
    for name, opts, use_cache in _LADDER:
        dm0 = _DM_CACHE.get(key) if use_cache else None
        mol, mf = _run_rung(atoms, basis, xc, charge, omega, opts, dm0)
        if mf.converged:
            solver = name
            break
        log.add(molecule, tag, "scf_convergence", "WARN",
                action=f"{name} did not converge; escalating")
    if solver is None:
        log.add(molecule, tag, "scf_convergence", "FAIL",
                detail="all solver strategies failed")
        raise ScfFailure(f"{molecule} {tag}: SCF did not converge")
    if solver != "diis":
        log.add(molecule, tag, "scf_convergence", "PASS",
                action=f"converged with {solver}")

    open_shell = mol.spin != 0
    result = ScfResult(mf.e_tot, *_frontier(mf, open_shell), solver=solver)

    # Check 2: stability analysis, with re-convergence from stabilised orbitals.
    # A state found unstable once is checked at every later omega too
    # ("sticky"), because plain SCF tends to slide back to the saddle point.
    stab_key = (atoms, basis, xc, charge)
    sticky = stab_key in _STICKY_STABILITY
    if check_stability or sticky:
        stable_int = stable_ext = False
        for attempt in range(thr.stability_retries + 1):
            if open_shell:
                mo_new, _, stable_int, _ = mf.stability(return_status=True)
                stable_ext = True
            else:
                mo_new, _, stable_int, stable_ext = mf.stability(
                    internal=True, external=True, return_status=True)
            if stable_int:
                break
            if attempt == thr.stability_retries:
                log.add(molecule, tag, "stability_internal", "FAIL",
                        detail="still unstable after re-convergence")
                break
            if stab_key not in _STICKY_STABILITY:
                _STICKY_STABILITY.add(stab_key)
                note = "re-converging; checking this state at every omega from now on"
            else:
                note = "re-converging from stabilised orbitals"
            log.add(molecule, tag, "stability_internal", "WARN", action=note)
            dm = mf.make_rdm1(mo_new, mf.mo_occ)
            mf = _reconverge(mf, dm, atoms, basis, xc, charge, omega,
                             log, molecule, tag)
            result = ScfResult(mf.e_tot, *_frontier(mf, open_shell),
                               solver=solver + "+restabilised")
        result.stable = bool(stable_int)
        if stable_int and check_stability:   # PASS records only for checkpoints
            log.add(molecule, tag, "stability_internal", "PASS")
        if not open_shell and check_stability:
            # A closed-shell -> open-shell instability means the restricted
            # picture itself is questionable (e.g. diradical character).
            log.add(molecule, tag, "stability_external",
                    "PASS" if stable_ext else "WARN",
                    detail=None if stable_ext else "RKS->UKS instability")

    # Check 3: spin contamination for open-shell states.
    if open_shell:
        s2, _ = mf.spin_square()
        s = mol.spin / 2
        result.s2, result.s2_exact = float(s2), s * (s + 1)
        dev = abs(result.s2 - result.s2_exact)
        if check_stability:  # only report on final, trusted evaluations
            log.add(molecule, tag, "spin_contamination",
                    "PASS" if dev <= thr.s2_deviation else "WARN",
                    value=dev, threshold=thr.s2_deviation)

    _DM_CACHE[key] = mf.make_rdm1()
    return result


@dataclass
class ThreeStates:
    neutral: ScfResult
    cation: ScfResult
    anion: ScfResult
    stage: str = ""                # audit-log stage these states came from

    @property
    def ip(self) -> float:  # Hartree
        return self.cation.energy - self.neutral.energy

    @property
    def ea(self) -> float:  # Hartree
        return self.neutral.energy - self.anion.energy

    @property
    def eigen_gap(self) -> float:
        return self.neutral.lumo - self.neutral.homo

    @property
    def delta_scf_gap(self) -> float:
        return self.ip - self.ea

    @property
    def j2(self) -> float:
        return (self.neutral.homo + self.ip) ** 2 + (self.anion.homo + self.ea) ** 2


def three_states(atoms: str, basis: str, xc: str, omega: float | None,
                 log: AuditLog, molecule: str, stage: str,
                 final: bool = False, thr: Thresholds | None = None) -> ThreeStates:
    states = [solve(atoms, basis, xc, q, omega, log, molecule, stage,
                    check_stability=final, thr=thr) for q in (0, 1, -1)]
    return ThreeStates(*states, stage=stage)


def _restabilised(s: ThreeStates) -> list[str]:
    """Charge states that had to be re-converged to a stable solution."""
    return [lbl for lbl, st in zip(("neutral", "cation", "anion"),
                                   (s.neutral, s.cation, s.anion))
            if "restabilised" in st.solver]


# ------------------------------------------------------------------ tuning --
@dataclass
class Tuning:
    """Every J(omega) evaluation of a tuning run, and what a re-tune replaced.

    Pass 0 is the first search (including a widened search, which evaluates
    the same states). Pass 1 exists only after a re-tune: its points come from
    re-stabilised states, so they lie on a different J(omega) curve and must
    not be mixed with pass 0.
    """
    points: list[tuple[int, float, float]] = field(default_factory=list)
    # (pass, omega in bohr^-1, J^2 in Hartree^2), in evaluation order
    retuned: bool = False
    pre_retune: dict | None = None   # the discarded optimum (energies in eV)

    @property
    def final_pass(self) -> int:
        return max((p for p, _, _ in self.points), default=0)

    def curve(self, pass_no: int | None = None) -> np.ndarray:
        """Array of (omega, J^2) sorted by omega, for one pass (default: final)."""
        if pass_no is None:
            pass_no = self.final_pass
        pts = sorted((w, j2) for p, w, j2 in self.points if p == pass_no)
        return np.array(pts, dtype=float).reshape(-1, 2)


def tune_omega(atoms: str, basis: str, log: AuditLog, molecule: str,
               thr: Thresholds, xc: str = "LRC-wPBE",
               bounds=DEFAULT_BOUNDS, tol=3e-3):
    """Minimise J^2 over omega (bohr^-1).

    After every search, an optimum on a search bound widens the window once
    (check 5a). If any state at the optimum had to be re-stabilised, omega
    was tuned against a saddle point, so it is tuned again from the stable
    states. Returns (omega, final_states, tuning) with tuning a Tuning record.
    """
    tuning = Tuning()
    evaluated: dict[float, ThreeStates] = {}
    pass_no = 0

    def objective(w: float) -> float:
        # The first evaluation is a stability probe on all three states, so
        # an unstable state is caught before tuning runs on top of it.
        probe = not tuning.points
        s = three_states(atoms, basis, xc, w, log, molecule,
                         "tuning_probe" if probe else "tuning", final=probe,
                         thr=thr)
        evaluated[w] = s
        tuning.points.append((pass_no, w, s.j2))
        print(f"    omega={w:.4f}  J={np.sqrt(s.j2) * HARTREE_TO_EV:.4f} eV", flush=True)
        return s.j2

    def search(lo: float, hi: float) -> float:
        res = minimize_scalar(objective, bounds=(lo, hi), method="bounded",
                              options={"xatol": tol})
        return float(res.x)

    def at_edge(w: float, b) -> bool:
        return min(w - b[0], b[1] - w) < thr.omega_edge

    def checked_search(b, stage: str):
        """Search, then check 5a: widen the window once if omega is on an edge."""
        w = search(*b)
        if not at_edge(w, b):
            log.add(molecule, stage, "omega_at_bound", "PASS", value=w)
            return w, b
        if tuple(b) == WIDE_BOUNDS:
            log.add(molecule, stage, "omega_at_bound", "FAIL", value=w,
                    detail=f"optimum at the edge of the widest window {WIDE_BOUNDS}")
            return w, b
        b = WIDE_BOUNDS
        log.add(molecule, stage, "omega_at_bound", "WARN", value=w,
                action=f"widening search to {b}")
        w = search(*b)
        log.add(molecule, stage, "omega_at_bound",
                "FAIL" if at_edge(w, b) else "PASS", value=w)
        return w, b

    w, bounds = checked_search(bounds, "tuning")
    final = three_states(atoms, basis, xc, w, log, molecule, "ot_final",
                         final=True, thr=thr)

    # Refinement: if any state had to be re-converged to a stable solution,
    # omega was tuned against a saddle point. The cache now holds the stable
    # densities, so tune again from them (once) and re-verify.
    restabilised = _restabilised(final)
    if restabilised:
        w_old = w
        # What an unverified pipeline would have reported: the search's own
        # evaluation at the optimum (minimize_scalar returns an evaluated point).
        before = evaluated.get(w_old) or evaluated[
            min(evaluated, key=lambda x: abs(x - w_old))]
        tuning.retuned = True
        tuning.pre_retune = {
            "omega": w_old,
            "J_eV": float(np.sqrt(before.j2) * HARTREE_TO_EV),
            "eigen_gap_eV": before.eigen_gap * HARTREE_TO_EV,
            "dscf_gap_eV": before.delta_scf_gap * HARTREE_TO_EV,
            "J_restabilised_eV": float(np.sqrt(final.j2) * HARTREE_TO_EV),
        }
        p = tuning.pre_retune
        log.add(molecule, "ot_final", "tuned_on_stable_states", "WARN",
                action="re-tuning omega from stabilised orbitals",
                detail=(f"unstable during tuning: {', '.join(restabilised)}; "
                        f"discarded optimum: omega={w_old:.4f}, "
                        f"J={p['J_eV']:.3f} eV (J={p['J_restabilised_eV']:.3f} eV "
                        f"once re-stabilised), eigen gap={p['eigen_gap_eV']:.2f} eV, "
                        f"dSCF gap={p['dscf_gap_eV']:.2f} eV"))
        pass_no = 1
        w, bounds = checked_search(bounds, "retuning")
        final = three_states(atoms, basis, xc, w, log, molecule, "ot_retuned",
                             final=True, thr=thr)
        still = _restabilised(final)
        log.add(molecule, "ot_retuned", "tuned_on_stable_states",
                "WARN" if still else "PASS", value=w,
                detail=f"omega {w_old:.4f} -> {w:.4f}"
                + (f"; still re-stabilised: {', '.join(still)}" if still else ""))
    return w, final, tuning


# ------------------------------------------------------------------- study --
def ev(x: float) -> float:
    return round(x * HARTREE_TO_EV, 3)


def verdict(records: list[dict]) -> tuple[str, int, int, str]:
    """FAIL if any check failed; WARN if any unresolved warning remains.

    A WARN that carries an action is a refinement step (escalate solver,
    widen bounds, re-converge, re-tune). Its outcome is judged by the check
    that follows it, so it does not count against the verdict by itself.
    """
    fails = [r for r in records if r["status"] == "FAIL"]
    warns = [r for r in records if r["status"] == "WARN" and not r.get("action")]
    flags = sorted({f"{r['check']}@{r['stage']}" for r in fails + warns})
    status = "FAIL" if fails else ("WARN" if warns else "PASS")
    return status, len(warns), len(fails), ";".join(flags)


def _check_anion_bound(log: AuditLog, name: str, stage: str,
                       s: ThreeStates) -> None:
    """Check 4: a positive anion HOMO means the extra electron is unbound."""
    anion_homo_ev = s.anion.homo * HARTREE_TO_EV
    log.add(name, stage, "anion_bound",
            "PASS" if anion_homo_ev < 0 else "WARN", value=anion_homo_ev,
            threshold=0.0,
            detail=None if anion_homo_ev < 0 else
            "anion HOMO > 0: EA and omega are basis-set dependent")


def study(name: str, basis: str, log: AuditLog, thr: Thresholds,
          basis_check: str | None, check_baselines: bool = False) -> dict:
    reset_caches()
    atoms = geometry_from_smiles(MOLECULES[name])
    row: dict = {"molecule": name, "basis": basis}

    # PBE and B3LYP are reference points. Stability analysis on them is
    # opt-in because it roughly doubles the run time.
    for label, xc in (("pbe", "PBE"), ("b3lyp", "B3LYP")):
        s = three_states(atoms, basis, xc, None, log, name, label,
                         final=check_baselines, thr=thr)
        row[f"{label}_eigen_gap_eV"] = ev(s.eigen_gap)
        row[f"{label}_dscf_gap_eV"] = ev(s.delta_scf_gap)
        print(f"  {xc:6s} eigen gap {ev(s.eigen_gap):6.2f} eV | "
              f"dSCF gap {ev(s.delta_scf_gap):6.2f} eV", flush=True)

    print("  tuning LRC-wPBE ...", flush=True)
    w, s, tuning = tune_omega(atoms, basis, log, name, thr)
    j_ev = float(np.sqrt(s.j2) * HARTREE_TO_EV)

    # Check 5b: how well the tuning condition is actually satisfied, logged
    # under the stage the final states came from (ot_final or ot_retuned).
    j_status = ("PASS" if j_ev <= thr.j_warn_ev
                else "WARN" if j_ev <= thr.j_fail_ev else "FAIL")
    log.add(name, s.stage, "tuning_residual_J", j_status, value=j_ev,
            threshold=thr.j_warn_ev)

    # Check 4: anion boundness at the tuned omega.
    _check_anion_bound(log, name, s.stage, s)

    pre = tuning.pre_retune or {}
    row.update({
        "omega_opt_bohr-1": round(w, 4),
        "ot_eigen_gap_eV": ev(s.eigen_gap),
        "ot_dscf_gap_eV": ev(s.delta_scf_gap),
        "ot_ip_eV": ev(s.ip),
        "ot_ea_eV": ev(s.ea),
        "ot_J_eV": round(j_ev, 4),
        # What a re-tune replaced: the optimum found on an unstable state.
        "retuned": tuning.retuned,
        "pre_retune_omega_bohr-1": round(pre["omega"], 4) if pre else "",
        "pre_retune_eigen_gap_eV": round(pre["eigen_gap_eV"], 3) if pre else "",
        "pre_retune_dscf_gap_eV": round(pre["dscf_gap_eV"], 3) if pre else "",
        "pre_retune_J_eV": round(pre["J_eV"], 4) if pre else "",
    })

    # Check 6 (optional): basis-set convergence at the tuned omega, with the
    # same stability, spin and boundness checks as the main basis.
    if basis_check:
        print(f"  basis check in {basis_check} ...", flush=True)
        b = three_states(atoms, basis_check, "LRC-wPBE", w, log, name,
                         "basis_check", final=True, thr=thr)
        d_gap = abs(ev(b.eigen_gap) - row["ot_eigen_gap_eV"])
        row[f"ot_eigen_gap_{basis_check}_eV"] = ev(b.eigen_gap)
        log.add(name, "basis_check", "basis_convergence",
                "PASS" if d_gap <= thr.basis_gap_ev else "WARN",
                value=d_gap, threshold=thr.basis_gap_ev,
                detail=f"{basis} -> {basis_check}")
        _check_anion_bound(log, name, "basis_check", b)

    # PBE/B3LYP columns are stability-checked only with --check-baselines.
    row["baselines_checked"] = check_baselines

    print(f"  OT-RSH omega={w:.3f} | eigen gap {row['ot_eigen_gap_eV']:.2f} eV | "
          f"dSCF gap {row['ot_dscf_gap_eV']:.2f} eV | J={j_ev:.3f} eV", flush=True)
    if tuning.retuned:
        print(f"  re-tuned: discarded omega={pre['omega']:.3f} with eigen gap "
              f"{pre['eigen_gap_eV']:.2f} eV, dSCF gap {pre['dscf_gap_eV']:.2f} eV",
              flush=True)
    row["_tuning"] = tuning
    return row


# -------------------------------------------------------------------- main --
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--molecules", nargs="+", choices=sorted(MOLECULES))
    ap.add_argument("--basis", default="def2-svpd",
                    help="use a basis with diffuse functions; anions need them")
    ap.add_argument("--basis-check", metavar="BASIS",
                    help="larger basis for the convergence check, e.g. def2-tzvpd")
    ap.add_argument("--check-baselines", action="store_true",
                    help="also run stability/spin checks on PBE and B3LYP (slower)")
    ap.add_argument("--quick", action="store_true",
                    help="maleic anhydride + benzoquinone in def2-svp (smoke test)")
    ap.add_argument("--out", default="results")
    args = ap.parse_args()

    names = args.molecules or (QUICK_SET if args.quick else DEFAULT_SET)
    basis = "def2-svp" if args.quick and args.basis == "def2-svpd" else args.basis
    out = Path(args.out)
    out.mkdir(exist_ok=True)
    log, thr = AuditLog(), Thresholds()

    rows = []
    for name in names:
        t0 = time.time()
        print(f"\n== {name} ({basis}) ==", flush=True)
        try:
            row = study(name, basis, log, thr, args.basis_check,
                        args.check_baselines)
        except ScfFailure as exc:
            row = {"molecule": name, "basis": basis, "error": str(exc)}
        row["verdict"], row["n_warn"], row["n_fail"], row["flags"] = verdict(
            log.for_molecule(name))
        rows.append(row)
        print(f"  verdict: {row['verdict']}  ({time.time() - t0:.0f} s)", flush=True)
        log.write(out)  # keep the audit current even if a later molecule crashes

    ok = [r for r in rows if "ot_eigen_gap_eV" in r]

    # CSV (one row per molecule, all columns)
    fields = []
    for r in rows:
        fields += [k for k in r if not k.startswith("_") and k not in fields]
    with open(out / "gaps.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows({k: r.get(k, "") for k in fields} for r in rows)

    # Markdown table for the README
    lines = [
        "| Molecule | PBE eig. gap | PBE ΔSCF gap | B3LYP eig. gap | OT ω (bohr⁻¹) "
        "| OT eig. gap | OT ΔSCF gap | Verdict |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        if r in ok:
            lines.append(
                f"| {r['molecule']} | {r['pbe_eigen_gap_eV']:.2f} "
                f"| {r['pbe_dscf_gap_eV']:.2f} | {r['b3lyp_eigen_gap_eV']:.2f} "
                f"| {r['omega_opt_bohr-1']:.3f} | {r['ot_eigen_gap_eV']:.2f} "
                f"| {r['ot_dscf_gap_eV']:.2f} | {r['verdict']} |")
        else:
            lines.append(f"| {r['molecule']} | – | – | – | – | – | – | {r['verdict']} |")
    notes = "All gaps in eV. Verdict details: audit.md / audit.jsonl.\n"
    if not args.check_baselines:
        notes += ("PBE and B3LYP states were checked for SCF convergence only; "
                  "run with --check-baselines to add stability and spin checks.\n")
    (out / "gaps.md").write_text("\n".join(lines) + "\n\n" + notes)

    # Plots
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        if ok:
            fig, ax = plt.subplots(figsize=(7, 4))
            x = np.arange(len(ok))
            width = 0.2
            series = [("pbe_eigen_gap_eV", "PBE eigenvalue gap"),
                      ("b3lyp_eigen_gap_eV", "B3LYP eigenvalue gap"),
                      ("ot_eigen_gap_eV", "OT-RSH eigenvalue gap"),
                      ("ot_dscf_gap_eV", "OT-RSH ΔSCF gap (IP − EA)")]
            for i, (key, label) in enumerate(series):
                ax.bar(x + (i - 1.5) * width, [r[key] for r in ok], width, label=label)
            ax.set_xticks(x, [f"{r['molecule']}\n[{r['verdict']}]" for r in ok])
            ax.set_ylabel("Gap (eV)")
            ax.set_title("Eigenvalue gaps vs total-energy gap")
            ax.legend(fontsize=8, frameon=False, loc="upper center",
                      bbox_to_anchor=(0.5, -0.18), ncol=2)
            fig.tight_layout()
            fig.savefig(out / "gaps.png", dpi=150)

            # One curve per molecule: the final tuning pass. A pass discarded
            # by a re-tune was computed on an unstable state, so it is drawn
            # separately (dashed) instead of being joined to the final curve.
            fig, ax = plt.subplots(figsize=(6, 4))
            for r in ok:
                tun = r["_tuning"]
                t = tun.curve()
                line, = ax.plot(t[:, 0], np.sqrt(t[:, 1]) * HARTREE_TO_EV, "o-",
                                ms=3, label=r["molecule"])
                if tun.retuned:
                    d = tun.curve(0)
                    ax.plot(d[:, 0], np.sqrt(d[:, 1]) * HARTREE_TO_EV, "o--", ms=3,
                            color=line.get_color(), alpha=0.45,
                            label=f"{r['molecule']}: discarded pass (unstable state)")
            ax.set_xlabel("ω (bohr⁻¹)")
            ax.set_ylabel("J(ω) (eV)")
            ax.set_title("Tuning curves")
            ax.legend(fontsize=8, frameon=False)
            fig.tight_layout()
            fig.savefig(out / "tuning.png", dpi=150)
    except ImportError:
        print("matplotlib not installed; skipping plots")

    print(f"\nResults written to {out.resolve()}")
    print((out / "gaps.md").read_text())
    print((out / "audit.md").read_text())


if __name__ == "__main__":
    main()
