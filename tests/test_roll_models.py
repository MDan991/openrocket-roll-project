"""Hand-calculation and code-literal checks for analysis/roll_models.py.

Run: python -I -m pytest tests  (or python -I tests/test_roll_models.py)
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "analysis"))
import roll_models as rm  # noqa: E402

# Benchmark (MAPLEAF Jake1 / Niskanen) fin: 3 fins, 29 mm body.
BENCH = rm.FinSet(root=0.05, tip=0.02967, span=0.0302, body_radius=0.0145, n=3,
                  sweep=0.0302 * math.tan(math.radians(14.7127)))
QUAD = rm.FinSet(root=0.07, tip=0.035, span=0.05, body_radius=0.0205, n=4, sweep=0.03)
DELTA = math.radians(4)


def _grid(fs, k=20001):
    y = np.linspace(0, fs.span, k)
    c = fs.root + (fs.tip - fs.root) * y / fs.span
    return y, c


def test_moments_match_numerical_integration():
    for fs in (BENCH, QUAD):
        y, c = _grid(fs)
        r = fs.body_radius
        assert math.isclose(fs.area, np.trapezoid(c, y), rel_tol=1e-6)
        assert math.isclose(fs.s1, np.trapezoid(c * (r + y), y), rel_tol=1e-6)
        assert math.isclose(fs.s2, np.trapezoid(c * (r + y) ** 2, y), rel_tol=1e-6)
        assert math.isclose(fs.centroid_span, np.trapezoid(c * y, y) / np.trapezoid(c, y), rel_tol=1e-6)


def test_rocketpy_roll_geometrical_constant_is_s2():
    # RocketPy _geometry.py roll_geometrical_constant, transcribed.
    fs = QUAD
    cr, ct, s, r = fs.root, fs.tip, fs.span, fs.body_radius
    g = ((cr + 3 * ct) * s**3 + 4 * (cr + 2 * ct) * r * s**2 + 6 * (cr + ct) * s * r**2) / 12
    assert math.isclose(g, fs.s2, rel_tol=1e-12)


def test_interference_factor_ranges_from_methodology():
    # Methodology v2 Step 1.3: for tau = (s+r)/r of 3-4, k_T ~ 0.94, k_R ~ 1.10-1.27.
    for tau in (3.0, 3.5, 4.0):
        r = 0.02
        for lam in (0.0, 0.5, 1.0):
            fs = rm.FinSet(root=0.06, tip=0.06 * lam, span=r * (tau - 1), body_radius=r)
            assert 0.92 < rm.k_T(fs) < 0.96, rm.k_T(fs)
            assert 1.08 < rm.k_R(fs) < 1.30, rm.k_R(fs)
    # k_R is larger for smaller taper ratio.
    a = rm.FinSet(0.06, 0.0, 0.04, 0.02)
    b = rm.FinSet(0.06, 0.06, 0.04, 0.02)
    assert rm.k_R(a) > rm.k_R(b)


def test_k_T_limits():
    tiny_body = rm.FinSet(0.06, 0.03, 1.0, 1e-4)
    assert abs(rm.k_T(tiny_body) - 1.0) < 0.01


def test_m0_matches_hand_calculation_for_benchmark_fin():
    # Hand: tau = 14.5/(30.2+14.5) = 0.3244; A_f = 1203.5 mm^2; A_p = 0.7578;
    # K = A_p / (1 + sqrt(1 + (A_p/cosG)^2)) with cosG = 0.99727 -> 0.33573;
    # (1 + tau) K = 0.4446.
    ratio = rm.m0(BENCH, DELTA) / rm.helix(BENCH, DELTA)
    assert math.isclose(ratio, 0.4446, rel_tol=2e-3), ratio


def _openrocket_moment(fs, p, V, delta, interference):
    """FinSetCalc subsonic roll moment coefficient, code-literal (M = 0, beta = 1)."""
    ref_area, ref_len = 0.123, 0.456  # arbitrary; must cancel
    cos_g = fs.cos_gamma_c
    cna1 = 2 * math.pi * fs.span**2 / (1 + math.sqrt(1 + (fs.span**2 / (fs.area * cos_g)) ** 2)) / ref_area
    force = (fs.centroid_span + fs.body_radius) * cna1 * interference * delta / ref_len
    damp = 2 * math.pi * p * fs.s2 / (ref_area * ref_len * V)
    return force - damp


def _root(f, lo, hi):
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def test_m0_m1_equal_code_literal_equilibrium():
    V = 60.0
    for fs in (BENCH, QUAD):
        p0 = _root(lambda p: _openrocket_moment(fs, p, V, DELTA, rm.one_plus_tau(fs)), 0, 1e4)
        p1 = _root(lambda p: _openrocket_moment(fs, p, V, DELTA, rm.k_T(fs)), 0, 1e4)
        assert math.isclose(p0 / V, rm.m0(fs, DELTA), rel_tol=1e-9)
        assert math.isclose(p1 / V, rm.m1(fs, DELTA), rel_tol=1e-9)


def test_m3_equals_code_literal_rocketpy_equilibrium():
    fs, V, rho = QUAD, 60.0, 1.2
    L = 2 * fs.body_radius
    A = fs.ref_area
    cna1 = 3.3 * fs.area / A  # any slope: it must cancel
    clf = rm.k_T(fs) * fs.n * (fs.centroid_span + fs.body_radius) * cna1 / L
    cld = 2 * rm.k_R(fs) * fs.n * cna1 * math.cos(DELTA) * fs.s2 / (A * L**2)

    def m3_moment(w):
        forcing = 0.5 * rho * V**2 * A * L * clf * DELTA
        damping = 0.5 * rho * V * A * L**2 * cld * w / 2
        return forcing - damping

    w = _root(m3_moment, 0, 1e5)
    assert math.isclose(w / V, rm.m3(fs, DELTA), rel_tol=1e-9)
    # Hypothesis check (algebraic): M3 = (A_r / A_f) / cos(delta) x M2.
    assert math.isclose(rm.m3(fs, DELTA) / rm.m2(fs, DELTA),
                        fs.ref_area / fs.area / math.cos(DELTA), rel_tol=1e-12)


def test_m4_on_table_node():
    # d/b = 0.4 -> R_AD = 0.70; p/V = 2 delta / (b * 0.70).
    r = 0.02
    fs = rm.FinSet(0.06, 0.03, span=r / 0.4 - r, body_radius=r)
    assert math.isclose(fs.d_over_b, 0.4)
    assert math.isclose(rm.m4(fs, DELTA), 2 * DELTA / (2 * (r / 0.4) * 0.70), rel_tol=1e-12)


def test_m4_rejects_three_fins():
    try:
        rm.m4(BENCH, DELTA)
    except ValueError:
        return
    raise AssertionError("M4 should reject 3 fins")


def test_m4_trailing_edge_condition():
    ok = rm.FinSet(0.06, 0.03, 0.05, 0.033, n=4, sweep=0.06)    # root TE level with tip LE
    bad = rm.FinSet(0.06, 0.03, 0.05, 0.033, n=4, sweep=0.061)  # root TE ahead of tip LE
    assert rm.trailing_edge_ok(ok) and not rm.trailing_edge_ok(bad)
    rm.m4(ok, DELTA)
    try:
        rm.m4(bad, DELTA)
    except ValueError:
        pass
    else:
        raise AssertionError("M4 should reject a fin violating the trailing-edge condition")
    # d/b above 0.3 is allowed (0.3 is a result in NACA Rep. 1088, not a limit).
    assert rm.FinSet(0.06, 0.03, 0.0495, 0.033).d_over_b > 0.3
    assert math.isfinite(rm.m4(rm.FinSet(0.06, 0.03, 0.0495, 0.033), DELTA))


def test_applicability_flags():
    a = rm.applicability(rm.FinSet(0.06, 0.03, 0.0495, 0.033))  # d/b = 0.40
    assert a["M5_inside_eastman_fit"] and a["M4_table_range"] and a["M4_cruciform"]
    b = rm.applicability(rm.FinSet(0.06, 0.03, 0.12, 0.033))    # d/b = 0.216
    assert not b["M5_inside_eastman_fit"]


def test_m5_m6_hand_values():
    fs = QUAD
    assert math.isclose(rm.m5(fs, DELTA), 0.930233 * DELTA / fs.y_c, rel_tol=1e-5)
    assert math.isclose(rm.m6(fs, DELTA), math.tan(DELTA) / (fs.body_radius + fs.span), rel_tol=1e-12)


def test_helix_by_strip_time_integration():
    # Strip theory with uniform slope a: dp/dt ~ a (delta S1 - (p/V) S2): steady state is delta/r_eff.
    fs, V, p, a = QUAD, 50.0, 0.0, 3.0
    inertia_gain = 0.05 * V / (a * fs.s2)  # explicit Euler step sized for stability
    for _ in range(2000):
        p += inertia_gain * a * (DELTA * fs.s1 - p / V * fs.s2)
    assert math.isclose(p / V, rm.helix(fs, DELTA), rel_tol=1e-6)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
