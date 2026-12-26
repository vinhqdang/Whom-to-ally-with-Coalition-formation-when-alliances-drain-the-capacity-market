"""Protocol v3 analysis on synthetic records: one case per verdict and the time-limit rule."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

from stay_analyse import DELTA, GAMMAS, analyse, load_pairs  # noqa: E402

KAPPAS = (0.25, 0.5, 1.0, 2.0, 4.0)


def _cell(A, sir, status="Optimal", S_ub=None, breakage=0.0):
    S = A * sir
    return dict(S=S, S_ub=S if S_ub is None else S_ub, status=status, breakage=breakage)


def _groups(n_pairs, stay_pattern, cap_pattern=None, sumV=1000.0, sir=100.0):
    """stay_pattern[kappa] -> {gamma: A}; cap_pattern likewise for CAP at kappa 4."""
    cap_pattern = cap_pattern or {}
    groups = {}
    for p in range(n_pairs):
        key = (0, p, p + 1)
        per = {}
        for k in KAPPAS:
            cells = {}
            for g in GAMMAS:
                a = stay_pattern[k][g]
                cells[("stay", g, DELTA)] = _cell(a, sir)
                if k == 4.0 and g in cap_pattern:
                    cells[("cap", g, DELTA)] = _cell(cap_pattern[g], sir)
                else:
                    cells[("cap", g, DELTA)] = _cell(a, sir)
                cells[("avg", g, DELTA)] = _cell(1.0, sir)
                cells[("fair", g, DELTA)] = _cell(a, sir)
            per[f"stay_k{k}"] = dict(kappa=k, sumV=sumV, S_IR=sir, IR_ok=True, cells=cells)
        groups[key] = per
    return groups


def _flat(v):
    return {g: v for g in GAMMAS}


def _ramp(g_star):
    """A(gamma) below 0.5 until g_star, then above."""
    return {g: (0.6 if g >= g_star else 0.2) for g in GAMMAS}


def test_verdict_go():
    stay = {0.25: _ramp(0.5), 0.5: _flat(0.9), 1.0: _flat(0.9), 2.0: _flat(0.9), 4.0: _ramp(8.0)}
    cap = {8.0: 0.8}
    s = analyse(_groups(40, stay, cap_pattern={g: (0.8 if g == 8.0 else 0.2) for g in GAMMAS}))
    assert s["n_counted"] == 40
    assert s["C1"]["holds"] and s["C2"]["holds"]
    assert s["verdict"] == "GO"


def test_verdict_reverse():
    stay = {0.25: _ramp(8.0), 0.5: _flat(0.9), 1.0: _flat(0.9), 2.0: _flat(0.9), 4.0: _ramp(0.5)}
    s = analyse(_groups(40, stay))
    assert s["C1_reversed"]["holds"] and not s["C1"]["holds"]
    assert s["verdict"] == "REVERSE"


def test_verdict_no_go():
    stay = {k: _ramp(0.5) for k in (0.25, 0.5, 1.0, 2.0, 4.0)}
    s = analyse(_groups(40, stay))
    assert not s["C1"]["holds"] and not s["C1_reversed"]["holds"]
    assert s["verdict"] == "NO-GO"


def test_verdict_inconclusive_with_few_counted_pairs():
    stay = {0.25: _ramp(0.5), 0.5: _flat(0.9), 1.0: _flat(0.9), 2.0: _flat(0.9), 4.0: _ramp(8.0)}
    s = analyse(_groups(10, stay, cap_pattern={g: (0.8 if g == 8.0 else 0.2) for g in GAMMAS}))
    assert s["n_counted"] == 10
    assert s["verdict"] == "INCONCLUSIVE"


def test_pairs_below_counting_limit_are_left_out():
    stay = {0.25: _ramp(0.5), 0.5: _flat(0.9), 1.0: _flat(0.9), 2.0: _flat(0.9), 4.0: _ramp(8.0)}
    g = _groups(40, stay, cap_pattern={gg: (0.8 if gg == 8.0 else 0.2) for gg in GAMMAS})
    g[(0, 0, 1)]["stay_k1.0"]["S_IR"] = 0.001 * 1000.0  # below 0.5% of sum V at kappa 1
    s = analyse(g)
    assert s["n_counted"] == 39 and s["n_left_out"] == 1


def test_time_limit_cell_with_large_gap_is_excluded_from_c1():
    stay = {0.25: _ramp(0.5), 0.5: _flat(0.9), 1.0: _flat(0.9), 2.0: _flat(0.9), 4.0: _ramp(8.0)}
    g = _groups(40, stay, cap_pattern={gg: (0.8 if gg == 8.0 else 0.2) for gg in GAMMAS})
    g[(0, 3, 4)]["stay_k4.0"]["cells"][("stay", 8.0, DELTA)] = _cell(0.6, 100.0,
                                                                   status="Time limit reached",
                                                                   S_ub=100.0)
    s = analyse(g)
    assert s["C1"]["n"] == 39
    assert s["verdict"] == "GO"


def test_no_verdict_when_data_is_missing(tmp_path):
    _, missing = load_pairs(tmp_path, range(200, 202))
    assert len(missing) == 10
    stay = {k: _ramp(0.5) for k in KAPPAS}
    assert analyse(_groups(40, stay), missing)["verdict"] == "INCOMPLETE"


def test_pair_without_one_kappa_is_left_out():
    g = _groups(40, {k: _ramp(0.5) for k in KAPPAS})
    del g[(0, 0, 1)]["stay_k0.5"]
    assert analyse(g)["n_counted"] == 39


def test_too_few_usable_pairs_for_c1_is_inconclusive():
    g = _groups(40, {k: _ramp(0.5) for k in KAPPAS})
    for p in range(15):
        g[(0, p, p + 1)]["stay_k4.0"]["cells"][("stay", 8.0, DELTA)] = _cell(
            0.6, 100.0, status="Time limit reached", S_ub=100.0)
    s = analyse(g)
    assert s["n_counted"] == 40 and s["C1"]["n"] == 25 and s["verdict"] == "INCONCLUSIVE"
