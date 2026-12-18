"""A few seconds of real PySCF and RDKit: checks that the calls the
verification loop relies on still behave as expected in the installed versions."""
import pytest

import ot_rsh_gaps as m


def test_geometry_from_smiles_is_deterministic():
    assert m.geometry_from_smiles("C=O") == m.geometry_from_smiles("C=O")


def test_three_states_with_all_checks_on_water():
    atoms = m.geometry_from_smiles("O")
    log = m.AuditLog()
    s = m.three_states(atoms, "sto-3g", "LRC-wPBE", 0.4, log, "water", "smoke",
                       final=True)
    assert s.stage == "smoke"
    assert all(st.stable for st in (s.neutral, s.cation, s.anion))
    assert not [r for r in log.records if r["status"] == "FAIL"]
    # stability analysis ran on all three states, spin checks on both ions
    checks = {(r["stage"], r["check"]) for r in log.records}
    for label in ("neutral", "cation", "anion"):
        assert (f"smoke:{label}", "stability_internal") in checks
    assert ("smoke:neutral", "stability_external") in checks
    assert s.cation.s2 == pytest.approx(0.75, abs=0.1)
    assert s.ip > 0 and s.eigen_gap > 0
