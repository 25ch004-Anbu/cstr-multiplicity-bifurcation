import pytest

from cstr_bifurc.cstr import find_steady_states_and_stability, simulate_transient


def test_multiplicity_exists_at_tc_300():
    ss = find_steady_states_and_stability(tc=300.0)
    assert len(ss) == 3
    assert ss[0]["stable"] is True
    assert ss[1]["stable"] is False

def test_extinction_converges_to_lower_stable_ss():
    ss = find_steady_states_and_stability(tc=300.0)
    tr = simulate_transient(0.2, 400.0, 20.0, tc=300.0)
    assert tr["T_K"][-1] == pytest.approx(ss[0]["T_K"], abs=1.0)
