"""tune_omega() against analytic J(omega) landscapes, with three_states()
replaced by a fake, so search-bound handling and re-tuning run in milliseconds."""
import numpy as np
import pytest

import ot_rsh_gaps as m


class FakeLandscape:
    """J^2(omega) = (omega - w0)^2, in Hartree^2.

    With w_unstable set, the search first sees an unstable state with its
    optimum at w_unstable. The checkpoint at 'ot_final' then reports a
    re-stabilised cation, and from then on the optimum is at w_stable.
    """

    def __init__(self, w_stable, w_unstable=None):
        self.w_stable, self.w_unstable = w_stable, w_unstable
        self.unstable = w_unstable is not None
        self.calls = []

    def __call__(self, atoms, basis, xc, omega, log, molecule, stage,
                 final=False, thr=None):
        self.calls.append((stage, omega, final, thr))
        cation_solver = "diis"
        if self.unstable and stage == "ot_final":
            self.unstable = False
            cation_solver = "diis+restabilised"
        d = omega - (self.w_unstable if self.unstable else self.w_stable)
        neutral = m.ScfResult(0.0, -0.40 + d, -0.05 + 0.5 * d, "diis")
        cation = m.ScfResult(0.40, -0.60, -0.30, cation_solver)
        anion = m.ScfResult(-0.05, -0.05, 0.10, "diis")
        return m.ThreeStates(neutral, cation, anion, stage=stage)


@pytest.fixture
def landscape(monkeypatch):
    def install(**kw):
        fake = FakeLandscape(**kw)
        monkeypatch.setattr(m, "three_states", fake)
        return fake
    return install


def edge_records(log):
    return [(r["stage"], r["status"], r.get("action"))
            for r in log.records if r["check"] == "omega_at_bound"]


def tune(log, thr=None):
    return m.tune_omega("A 0 0 0", "basis", log, "mol", thr or m.Thresholds())


def test_clean_tuning_finds_the_minimum(landscape):
    fake = landscape(w_stable=0.30)
    log = m.AuditLog()
    w, final, tuning = tune(log)
    assert w == pytest.approx(0.30, abs=0.005)
    assert final.stage == "ot_final"
    assert not tuning.retuned and tuning.pre_retune is None
    # First evaluation is a full stability probe; the search runs without checks;
    # the checkpoint at the optimum runs them again.
    assert fake.calls[0][0] == "tuning_probe" and fake.calls[0][2] is True
    assert all(c[0] == "tuning" and c[2] is False for c in fake.calls[1:-1])
    assert fake.calls[-1][0] == "ot_final" and fake.calls[-1][2] is True
    assert edge_records(log) == [("tuning", "PASS", None)]


def test_thresholds_reach_every_scf_call(landscape):
    fake = landscape(w_stable=0.30)
    thr = m.Thresholds(s2_deviation=0.05, stability_retries=1)
    tune(m.AuditLog(), thr)
    assert all(c[3] is thr for c in fake.calls)


def test_optimum_outside_window_widens_once(landscape):
    landscape(w_stable=0.90)
    log = m.AuditLog()
    w, _, _ = tune(log)
    assert w == pytest.approx(0.90, abs=0.005)
    assert edge_records(log) == [("tuning", "WARN", "widening search to (0.01, 1.2)"),
                                 ("tuning", "PASS", None)]


def test_optimum_outside_the_widest_window_fails(landscape):
    landscape(w_stable=1.5)
    log = m.AuditLog()
    tune(log)
    assert [s for _, s, _ in edge_records(log)] == ["WARN", "FAIL"]
    assert m.verdict(log.records)[0] == "FAIL"


def test_unstable_state_at_the_optimum_triggers_a_retune(landscape):
    landscape(w_stable=0.385, w_unstable=0.433)
    log = m.AuditLog()
    w, final, tuning = tune(log)

    assert w == pytest.approx(0.385, abs=0.005)
    assert final.stage == "ot_retuned"                 # results are labelled by origin
    assert tuning.retuned

    # The discarded optimum is recorded: what an unverified run would report.
    pre = tuning.pre_retune
    assert pre["omega"] == pytest.approx(0.433, abs=0.005)
    assert pre["J_eV"] < pre["J_restabilised_eV"]      # looked fine; was not
    assert pre["eigen_gap_eV"] == pytest.approx(0.35 * m.HARTREE_TO_EV, abs=0.1)

    # The two passes are kept apart, so plots never join different curves.
    assert {p for p, _, _ in tuning.points} == {0, 1}
    final_curve, discarded = tuning.curve(), tuning.curve(0)
    assert len(final_curve) + len(discarded) == len(tuning.points)
    assert final_curve[np.argmin(final_curve[:, 1]), 0] == pytest.approx(0.385, abs=0.005)
    assert discarded[np.argmin(discarded[:, 1]), 0] == pytest.approx(0.433, abs=0.005)

    # The re-tune's own search is bound-checked, and the outcome is recorded.
    assert edge_records(log) == [("tuning", "PASS", None), ("retuning", "PASS", None)]
    warn = next(r for r in log.records if r["check"] == "tuned_on_stable_states")
    assert warn["status"] == "WARN" and "discarded optimum: omega=" in warn["detail"]
    last = log.records[-1]
    assert (last["stage"], last["check"], last["status"]) == (
        "ot_retuned", "tuned_on_stable_states", "PASS")
    assert m.verdict(log.records)[0] == "PASS"


def test_retune_also_checks_the_search_bounds(landscape):
    landscape(w_stable=0.90, w_unstable=0.40)
    log = m.AuditLog()
    w, _, _ = tune(log)
    assert w == pytest.approx(0.90, abs=0.005)
    assert [(st, s) for st, s, _ in edge_records(log)] == [
        ("tuning", "PASS"), ("retuning", "WARN"), ("retuning", "PASS")]
