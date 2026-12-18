import pytest

import ot_rsh_gaps as m


@pytest.fixture(autouse=True)
def _fresh_caches():
    """Every test starts without cached densities or sticky-stability flags."""
    m.reset_caches()
    yield
    m.reset_caches()


def _make_states(ip=0.40, ea=0.05, homo_n=-0.40, lumo_n=-0.05, homo_a=-0.05,
                 cation_solver="diis", stage=""):
    """ThreeStates with chosen energies (Hartree). Neutral energy is 0."""
    neutral = m.ScfResult(energy=0.0, homo=homo_n, lumo=lumo_n, solver="diis")
    cation = m.ScfResult(energy=ip, homo=-0.60, lumo=-0.30, solver=cation_solver)
    anion = m.ScfResult(energy=-ea, homo=homo_a, lumo=0.10, solver="diis")
    return m.ThreeStates(neutral, cation, anion, stage=stage)


@pytest.fixture
def states():
    return _make_states
