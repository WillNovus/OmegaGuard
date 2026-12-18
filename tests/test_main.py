"""main() end to end with study() replaced by a fake: CSV columns, the
Markdown summary, a failed molecule, and plots for a re-tuned molecule."""
import csv
import sys

import pytest

import ot_rsh_gaps as m


def fake_row(name, retuned):
    tuning = m.Tuning(points=[(0, 0.30, 1e-3), (0, 0.43, 1e-5), (0, 0.50, 4e-4)])
    pre = {}
    if retuned:
        tuning.points += [(1, 0.30, 8e-4), (1, 0.385, 1e-6), (1, 0.45, 4e-4)]
        tuning.retuned = True
        pre = {"omega": 0.4326, "J_eV": 0.2216, "eigen_gap_eV": 10.70,
               "dscf_gap_eV": 10.64, "J_restabilised_eV": 0.319}
        tuning.pre_retune = pre
    return {
        "molecule": name, "basis": "def2-svp",
        "pbe_eigen_gap_eV": 2.74, "pbe_dscf_gap_eV": 9.42,
        "b3lyp_eigen_gap_eV": 4.90, "b3lyp_dscf_gap_eV": 9.89,
        "omega_opt_bohr-1": 0.3852, "ot_eigen_gap_eV": 10.275, "ot_dscf_gap_eV": 10.237,
        "ot_ip_eV": 11.424, "ot_ea_eV": 1.187, "ot_J_eV": 0.0619,
        "retuned": retuned,
        "pre_retune_omega_bohr-1": pre.get("omega", ""),
        "pre_retune_eigen_gap_eV": pre.get("eigen_gap_eV", ""),
        "pre_retune_dscf_gap_eV": pre.get("dscf_gap_eV", ""),
        "pre_retune_J_eV": pre.get("J_eV", ""),
        "baselines_checked": False,
        "_tuning": tuning,
    }


@pytest.fixture
def run_main(monkeypatch, tmp_path):
    def fake_study(name, basis, log, thr, basis_check, check_baselines=False):
        if name == "tcne":
            log.add(name, "pbe:anion", "scf_convergence", "FAIL",
                    detail="all solver strategies failed")
            raise m.ScfFailure("tcne pbe:anion: SCF did not converge")
        log.add(name, "tuning", "omega_at_bound", "PASS", value=0.4)
        return fake_row(name, retuned=(name == "maleic_anhydride"))

    def run(*extra):
        monkeypatch.setattr(m, "study", fake_study)
        monkeypatch.setattr(sys, "argv", ["ot_rsh_gaps.py", "--molecules",
                                          "maleic_anhydride", "benzoquinone", "tcne",
                                          "--out", str(tmp_path), *extra])
        m.main()
        with open(tmp_path / "gaps.csv") as f:
            return list(csv.DictReader(f)), tmp_path
    return run


def test_outputs_have_verdicts_retune_columns_and_no_private_fields(run_main):
    rows, out = run_main()
    by_name = {r["molecule"]: r for r in rows}
    assert by_name["maleic_anhydride"]["verdict"] == "PASS"
    assert by_name["maleic_anhydride"]["retuned"] == "True"
    assert by_name["maleic_anhydride"]["pre_retune_dscf_gap_eV"] == "10.64"
    assert by_name["benzoquinone"]["retuned"] == "False"
    assert by_name["tcne"]["verdict"] == "FAIL" and "SCF did not converge" in by_name["tcne"]["error"]
    assert not any(k.startswith("_") for k in rows[0])
    for name in ("gaps.md", "audit.md", "audit.jsonl", "gaps.png", "tuning.png"):
        assert (out / name).exists()


def test_gaps_md_says_when_baselines_were_not_stability_checked(run_main):
    _, out = run_main()
    assert "checked for SCF convergence only" in (out / "gaps.md").read_text()


def test_gaps_md_omits_the_note_with_check_baselines(run_main):
    _, out = run_main("--check-baselines")
    assert "checked for SCF convergence only" not in (out / "gaps.md").read_text()
