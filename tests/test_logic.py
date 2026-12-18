"""Pure logic: verdicts, the audit log, gap arithmetic, frontier orbitals."""
import json

import numpy as np
import pytest

import ot_rsh_gaps as m


def rec(status, check="c", stage="s", action=None):
    r = {"molecule": "x", "stage": stage, "check": check, "status": status}
    if action:
        r["action"] = action
    return r


def test_verdict_pass_when_every_warning_was_acted_on():
    records = [
        rec("WARN", "scf_convergence", "pbe:cation", action="diis did not converge; escalating"),
        rec("PASS", "scf_convergence", "pbe:cation", action="converged with level_shift_damping"),
        rec("PASS"),
    ]
    assert m.verdict(records) == ("PASS", 0, 0, "")


def test_verdict_warn_lists_unresolved_flags():
    records = [rec("WARN", "anion_bound", "ot_final"),
               rec("WARN", "basis_convergence", "basis_check"), rec("PASS")]
    assert m.verdict(records) == (
        "WARN", 2, 0, "anion_bound@ot_final;basis_convergence@basis_check")


def test_verdict_fail_dominates():
    records = [rec("WARN", "anion_bound", "ot_final"),
               rec("FAIL", "scf_convergence", "tuning:anion")]
    assert m.verdict(records) == (
        "FAIL", 1, 1, "anion_bound@ot_final;scf_convergence@tuning:anion")


def test_audit_log_writes_every_record_and_flags_only_unclean_ones(tmp_path, capsys):
    log = m.AuditLog()
    log.add("mol", "ot_final", "tuning_residual_J", "PASS", value=0.0619412345, threshold=0.25)
    log.add("mol", "ot_final:cation", "stability_internal", "WARN", action="re-converging")
    log.add("mol", "ot_final", "anion_bound", "WARN", value=1.488, threshold=0.0,
            detail="anion HOMO > 0")
    log.add("other", "tuning", "omega_at_bound", "PASS", value=0.4)
    log.write(tmp_path)

    lines = [json.loads(x) for x in (tmp_path / "audit.jsonl").read_text().splitlines()]
    assert len(lines) == 4
    assert {"time", "molecule", "stage", "check", "status"} <= lines[0].keys()
    assert lines[0]["value"] == 0.06194          # rounded to 5 decimals
    assert "action" not in lines[0]

    md = (tmp_path / "audit.md").read_text()
    assert "stability_internal" in md and "anion_bound" in md
    assert "tuning_residual_J" not in md and "omega_at_bound" not in md
    assert len(log.for_molecule("mol")) == 3

    printed = capsys.readouterr().out             # only unclean records are printed
    assert "stability_internal" in printed and "tuning_residual_J" not in printed


def test_audit_md_says_so_when_everything_passed(tmp_path):
    log = m.AuditLog()
    log.add("mol", "tuning", "omega_at_bound", "PASS", value=0.4)
    log.write(tmp_path)
    assert "all checks passed" in (tmp_path / "audit.md").read_text()


def test_three_states_gaps_and_tuning_residual(states):
    s = states(ip=0.40, ea=0.05, homo_n=-0.38, lumo_n=-0.06, homo_a=-0.02)
    assert s.ip == pytest.approx(0.40)
    assert s.ea == pytest.approx(0.05)
    assert s.eigen_gap == pytest.approx(0.32)
    assert s.delta_scf_gap == pytest.approx(0.35)
    # J^2 = [eps_HOMO(N) + IP]^2 + [eps_HOMO(N+1) + EA]^2
    assert s.j2 == pytest.approx(0.02 ** 2 + 0.03 ** 2)


class _MF:
    def __init__(self, mo_energy, mo_occ):
        self.mo_energy, self.mo_occ = mo_energy, mo_occ


def test_frontier_closed_shell():
    mf = _MF(np.array([-1.0, -0.5, 0.1, 0.4]), np.array([2, 2, 0, 0]))
    assert m._frontier(mf, open_shell=False) == (-0.5, 0.1)


def test_frontier_open_shell_uses_both_spins():
    mo_e = np.array([[-1.0, -0.6, -0.2, 0.3], [-0.9, -0.5, 0.05, 0.35]])
    mo_occ = np.array([[1, 1, 1, 0], [1, 1, 0, 0]])
    assert m._frontier(_MF(mo_e, mo_occ), open_shell=True) == (-0.2, 0.05)
