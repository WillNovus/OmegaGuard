"""The SCF ladder and stability loop in solve(), driven by scripted fake SCF
objects, so convergence failures and instabilities can be provoked on demand."""
import numpy as np
import pytest

import ot_rsh_gaps as m

LEVEL_SHIFT = {"level_shift": 0.3, "damp": 0.5, "max_cycle": 300}


class Script:
    """Outcomes for successive SCF runs and stability analyses, in order."""

    def __init__(self, converged, stable):
        self.converged = list(converged)
        self.stable = list(stable)
        self.kernels = []  # (settings, second-order?, started from a density?)


class FakeMol:
    def __init__(self, spin):
        self.spin = spin


class FakeMF:
    def __init__(self, script, spin):
        self.script, self.spin = script, spin
        self.converged = False
        self.second_order = False
        self.e_tot = -1.0
        if spin:
            self.mo_energy = np.array([[-0.5, -0.3, 0.1], [-0.5, 0.05, 0.2]])
            self.mo_occ = np.array([[1, 1, 0], [1, 0, 0]])
        else:
            self.mo_energy = np.array([-0.5, -0.3, 0.1])
            self.mo_occ = np.array([2, 2, 0])

    def newton(self):
        self.second_order = True
        return self

    def kernel(self, dm0=None):
        settings = {k: v for k, v in vars(self).items()
                    if k in ("init_guess", "level_shift", "damp", "max_cycle")}
        self.script.kernels.append((settings, self.second_order, dm0 is not None))
        self.converged = self.script.converged.pop(0)
        return self.e_tot

    def stability(self, internal=True, external=False, return_status=False):
        return "mo_new", None, self.script.stable.pop(0), True

    def make_rdm1(self, mo=None, occ=None):
        return np.zeros((2, 2))

    def spin_square(self):
        return 0.76, 2.0  # deviation 0.01 from the doublet value 0.75


@pytest.fixture
def fake_scf(monkeypatch):
    def install(converged, stable=(), spin=0):
        script = Script(converged, stable)
        monkeypatch.setattr(m, "_build", lambda atoms, basis, xc, charge, omega:
                            (FakeMol(spin), FakeMF(script, spin)))
        return script
    return install


def solve(log, charge=0, omega=0.4, **kw):
    return m.solve("A 0 0 0", "basis", "xc", charge, omega, log, "mol", "stage", **kw)


# ----------------------------------------------------------- check 1: ladder --
def test_ladder_escalates_until_a_solver_converges(fake_scf):
    script = fake_scf(converged=[False, False, True])
    log = m.AuditLog()
    result = solve(log)
    assert result.solver == "level_shift_damping"
    assert [(r["status"], r.get("action")) for r in log.records] == [
        ("WARN", "diis did not converge; escalating"),
        ("WARN", "diis_fresh_guess did not converge; escalating"),
        ("PASS", "converged with level_shift_damping"),
    ]
    assert script.kernels[1][0] == {"init_guess": "atom"}
    assert script.kernels[2][0] == LEVEL_SHIFT


def test_ladder_fails_loudly_when_nothing_converges(fake_scf):
    script = fake_scf(converged=[False] * 4)
    log = m.AuditLog()
    with pytest.raises(m.ScfFailure):
        solve(log)
    assert log.records[-1]["status"] == "FAIL"
    assert script.kernels[-1][1] is True  # the last rung is the second-order solver


def test_converged_density_seeds_the_next_solve(fake_scf):
    script = fake_scf(converged=[True, True])
    log = m.AuditLog()
    solve(log, omega=0.40)
    solve(log, omega=0.41)
    assert [k[2] for k in script.kernels] == [False, True]


# ------------------------------------------------- check 2: re-convergence ----
def test_stalled_reconvergence_escalates_instead_of_passing(fake_scf):
    # converge -> unstable -> re-run stalls -> level shift converges -> stable
    script = fake_scf(converged=[True, False, True], stable=[False, True], spin=1)
    log = m.AuditLog()
    result = solve(log, charge=1, check_stability=True)
    assert result.solver == "diis+restabilised"
    assert result.stable is True
    assert [r["action"] for r in log.records if r.get("action")] == [
        "re-converging; checking this state at every omega from now on",
        "re-convergence from stabilised orbitals stalled; escalating",
        "re-converged with restab_level_shift_damping",
    ]
    assert script.kernels[2] == (LEVEL_SHIFT, False, True)
    assert m.verdict(log.records)[0] == "PASS"


def test_reconvergence_that_never_converges_fails(fake_scf):
    fake_scf(converged=[True, False, False, False], stable=[False], spin=1)
    log = m.AuditLog()
    with pytest.raises(m.ScfFailure):
        solve(log, charge=1, check_stability=True)
    assert log.records[-1]["status"] == "FAIL"
    assert log.records[-1]["detail"] == "could not re-converge from stabilised orbitals"


def test_unstable_state_is_rechecked_at_later_omegas(fake_scf):
    script = fake_scf(converged=[True, True, True], stable=[False, True, True], spin=1)
    log = m.AuditLog()
    solve(log, charge=1, omega=0.40, check_stability=True)   # unstable once: sticky
    solve(log, charge=1, omega=0.39, check_stability=False)  # still checked
    assert script.stable == []


def test_reset_caches_forgets_sticky_states(fake_scf):
    script = fake_scf(converged=[True, True, True], stable=[False, True])
    log = m.AuditLog()
    solve(log, charge=1, check_stability=True)
    m.reset_caches()
    solve(log, charge=1, check_stability=False)               # no stability call
    assert script.stable == []


# ------------------------------------------------ thresholds reach solve() ----
def test_custom_stability_retries_are_respected(fake_scf):
    fake_scf(converged=[True], stable=[False], spin=1)
    log = m.AuditLog()
    result = solve(log, charge=1, check_stability=True,
                   thr=m.Thresholds(stability_retries=0))
    assert result.stable is False
    assert (log.records[0]["check"], log.records[0]["status"]) == ("stability_internal", "FAIL")


def test_custom_spin_threshold_is_respected(fake_scf):
    fake_scf(converged=[True], stable=[True], spin=1)
    log = m.AuditLog()
    solve(log, charge=1, check_stability=True, thr=m.Thresholds(s2_deviation=0.001))
    spin = next(r for r in log.records if r["check"] == "spin_contamination")
    assert spin["status"] == "WARN" and spin["threshold"] == 0.001


def test_three_states_passes_thresholds_to_every_state(fake_scf):
    fake_scf(converged=[True] * 3, stable=[False, True, True])
    log = m.AuditLog()
    m.three_states("A 0 0 0", "basis", "xc", 0.4, log, "mol", "stage", final=True,
                   thr=m.Thresholds(stability_retries=0))
    assert ("stage:neutral", "stability_internal", "FAIL") in [
        (r["stage"], r["check"], r["status"]) for r in log.records]
