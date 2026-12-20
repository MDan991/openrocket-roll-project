"""Closed-form equilibrium roll rate per unit speed (p/V) for roll models M0-M6.

Methodology v2, Step 1.4. Every model is written for a trapezoidal fin set at zero
angle of attack, so that steady roll means forcing = damping. Units are SI;
p/V is in rad/m (equivalently rad/s per m/s).

Sources for each formula are given in the function docstrings:
- M0, M1: OpenRocket FinSetCalc.java, read at the pinned commits (see PINS).
- M2: Barrowman (1967) as defined in Methodology v2, Step 1.3, using the k_T(B) and
  k_R(B) formulas as implemented in RocketPy v1.13.0 (_geometry.py), which the
  methodology identifies with Barrowman eqs. 3-105 and 3-122/3-123.
- M3: RocketPy v1.13.0 TrapezoidalFins, read from source (not yet run).
- M4: Adams & Dugan slender-body theory, ratio from Morote et al. (2018) Table 1.
- M5: Eastman (1986) correlation C_lp/C_ldelta = -2.15 y_c/d.
- M6: Cipolla (2002) blade-element formula.
- Helix bound: zero-slip strip theory, p = delta V / r_eff.

All models assume small cant angles and no stall. None of this has been checked
against flight data; it is the desk-study prediction set.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

PINS = {
    "M0": "OpenRocket release-24.12 (tag object 133b558de556f0282f51c3f53f3b3fc633b4310a)",
    "M1": "OpenRocket release-26.11.beta.01 (710b7434d09a8985d18d23df298c28af356e135e); "
          "FinSetCalc roll physics identical to PR #3263 merge 8438b9a602ca6aa33448df7e0b6806c22f05f69d "
          "and unstable head e91a3a29f004c9a56726038ccfac1aec56df2885 (only a zero-velocity guard differs)",
    "M3": "RocketPy v1.13.0 (9bd6ad3af8f97bafa3201d4e70eba2877e66e040), TrapezoidalFins path",
}


@dataclass(frozen=True)
class FinSet:
    """Trapezoidal fin set on a cylindrical body.

    root: root chord c_r [m]; tip: tip chord c_t [m]; span: exposed semispan s [m];
    body_radius: r [m]; n: number of fins; sweep: leading-edge sweep length [m]
    (axial distance from root leading edge to tip leading edge).
    """

    root: float
    tip: float
    span: float
    body_radius: float
    n: int = 4
    sweep: float = 0.0

    # ---- geometry -------------------------------------------------------------
    @property
    def area(self) -> float:
        """Exposed area of one fin, A_f."""
        return 0.5 * (self.root + self.tip) * self.span

    @property
    def s1(self) -> float:
        """First moment about the body axis, S1 = integral of c(y) (r + y) dy."""
        cr, ct, s, r = self.root, self.tip, self.span, self.body_radius
        return r * s * (cr + ct) / 2 + s**2 * (cr + 2 * ct) / 6

    @property
    def s2(self) -> float:
        """Second moment about the body axis, S2 = integral of c(y) (r + y)^2 dy."""
        cr, ct, s, r = self.root, self.tip, self.span, self.body_radius
        return (6 * r**2 * s * (cr + ct) + 4 * r * s**2 * (cr + 2 * ct) + s**3 * (cr + 3 * ct)) / 12

    @property
    def centroid_span(self) -> float:
        """Spanwise position of the fin-area centroid, measured from the root.

        Equals OpenRocket's macSpan (FinSetCalc: macSpan = sum(y c) / sum(c)) and
        RocketPy's Yma for a trapezoid.
        """
        return self.span * (self.root + 2 * self.tip) / (3 * (self.root + self.tip))

    @property
    def y_c(self) -> float:
        """Radial distance from the body axis to the fin-area centroid (Eastman's y_c)."""
        return self.body_radius + self.centroid_span

    @property
    def r_eff(self) -> float:
        """Effective strip-theory radius S2 / S1."""
        return self.s2 / self.s1

    @property
    def r_tip(self) -> float:
        return self.body_radius + self.span

    @property
    def panel_aspect_ratio(self) -> float:
        """Single-panel aspect ratio A_p = s^2 / A_f (OpenRocket's span^2/finArea)."""
        return self.span**2 / self.area

    @property
    def cos_gamma_c(self) -> float:
        """Cosine of the mid-chord sweep angle."""
        dx = self.sweep + 0.5 * self.tip - 0.5 * self.root
        return self.span / math.hypot(dx, self.span)

    @property
    def taper(self) -> float:
        return self.tip / self.root

    @property
    def ref_area(self) -> float:
        """Body cross-section A_r = pi r^2 (reference area in OpenRocket and RocketPy)."""
        return math.pi * self.body_radius**2

    @property
    def d_over_b(self) -> float:
        """Body diameter over inclusive span (tip to tip)."""
        return self.body_radius / (self.body_radius + self.span)


# ---- interference factors ---------------------------------------------------------

def k_T(fs: FinSet) -> float:
    """Fin-body interference for fin incidence (cant), k_T(B).

    NACA Report 1307 eq. 19 as coded in OpenRocket's
    NACA1307FinBodyInterference.calculateWingIncidenceFactor(r/(s+r)) and in
    RocketPy's roll_forcing_interference_factor (identical expression), with
    tau = (s + r) / r.
    """
    ratio = fs.body_radius / (fs.span + fs.body_radius)
    if ratio <= 1e-9 or ratio >= 1.0:
        return 1.0
    t = 1.0 / ratio
    t2 = t * t
    ang = math.asin((t2 - 1) / (t2 + 1))
    common = (t2 + 1) ** 2 / (t2 * (t - 1) ** 2)
    braces = (math.pi**2 * (t + 1) ** 2 / (4 * t2)
              + math.pi * common * ang
              - 2 * math.pi * (t + 1) / (t * (t - 1))
              + common * ang**2
              - 4 * (t + 1) * ang / (t * (t - 1))
              + 8 / (t - 1) ** 2 * math.log((t2 + 1) / (2 * t)))
    return braces / math.pi**2


def k_R(fs: FinSet) -> float:
    """Fin-body interference for roll damping, k_R(B).

    As coded in RocketPy v1.13.0 (roll_damping_interference_factor), with
    tau = (s + r) / r and taper lambda = c_t / c_r.
    """
    t = (fs.span + fs.body_radius) / fs.body_radius
    lam = fs.taper
    num = (t - lam) / t - (1 - lam) / (t - 1) * math.log(t)
    den = (t + 1) * (t - lam) / 2 - (1 - lam) * (t**3 - 1) / (3 * (t - 1))
    return 1 + num / den


def one_plus_tau(fs: FinSet) -> float:
    """OpenRocket 24.12 classical Barrowman factor 1 + r/(s + r)."""
    return 1 + fs.body_radius / (fs.span + fs.body_radius)


# ---- models -------------------------------------------------------------------

def _openrocket_slope_ratio(fs: FinSet, mach: float) -> float:
    """Ratio of OpenRocket's forcing lift slope per fin area to its damping 2-D slope.

    Forcing: cna1 * A_ref / A_f = 2 pi A_p / (1 + sqrt(1 + beta^2 (A_p/cos G)^2)).
    Damping: 2 pi / beta. Ratio = beta A_p / (1 + sqrt(1 + beta^2 (A_p/cos G)^2)).
    Subsonic branch only (FinSetCalc: mach <= CNA_SUBSONIC).
    """
    beta = math.sqrt(max(1 - mach**2, 1e-12))
    ap = fs.panel_aspect_ratio
    return beta * ap / (1 + math.sqrt(1 + beta**2 * (ap / fs.cos_gamma_c) ** 2))


def helix(fs: FinSet, delta: float) -> float:
    """Zero-slip helix bound p/V = delta / r_eff (reference, not a competing model)."""
    return delta / fs.r_eff


def m0(fs: FinSet, delta: float, mach: float = 0.0) -> float:
    """OpenRocket 24.12, subsonic, normal-damping branch.

    FinSetCalc (24.12): CrollForce = (macSpan + r) cna1 (1 + tau) delta / L;
    CrollDamp = 2 pi p rollSum / (A_ref L V beta), rollSum = S2.
    Equilibrium: p/V = (1 + tau) * slope_ratio * delta / r_eff.
    """
    return one_plus_tau(fs) * _openrocket_slope_ratio(fs, mach) * delta / fs.r_eff


def m1(fs: FinSet, delta: float, mach: float = 0.0) -> float:
    """OpenRocket after PR #3263, subsonic: (1 + tau) replaced by NACA 1307 eq. 19.

    Damping code unchanged from 24.12. The chart-3 branch applies only to
    rectangular fins above Mach 1, so it is not used here.
    """
    if mach > 1.0:
        raise ValueError("m1 implements the subsonic branch only")
    return k_T(fs) * _openrocket_slope_ratio(fs, mach) * delta / fs.r_eff


def m2(fs: FinSet, delta: float) -> float:
    """Barrowman (1967) forcing and damping, each with its interference factor.

    The fin's own lift slope cancels: p/V = (k_T / k_R) delta / r_eff.
    """
    return k_T(fs) / k_R(fs) * delta / fs.r_eff


def m3(fs: FinSet, delta: float) -> float:
    """RocketPy v1.13.0 TrapezoidalFins, as coded.

    clf_delta = K_f n (Yma + r) Cna1 / L;
    cld_omega = 2 K_d n Cna1 cos(delta) S2 / (A_r L^2);
    M3 = q A_r L clf delta - (rho V / 2) A_r L^2 cld omega / 2.
    Setting M3 = 0 and using (Yma + r) A_f = S1 gives
    p/V = (K_f / K_d) (A_r / A_f) delta / (r_eff cos delta).
    """
    return k_T(fs) / k_R(fs) * (fs.ref_area / fs.area) * delta / (fs.r_eff * math.cos(delta))


# Morote, Liano & Jimenez (2018) Table 1, via model_summaries_v2.md: R_AD vs d/b.
_M4_DB = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
_M4_RAD = np.array([0.60, 0.62, 0.65, 0.70, 0.73, 0.78, 0.83, 0.88, 0.96])


def trailing_edge_ok(fs: FinSet) -> bool:
    """Adams & Dugan (NACA Rep. 1088, p. 3): no point of the trailing edge may lie ahead
    of the most forward point of maximum span.

    For a trapezoid the maximum span is the tip chord, whose most forward point is the
    tip leading edge at x = sweep. The trailing edge runs from x = c_r (root) to
    x = sweep + c_t (tip), so the condition reduces to c_r >= sweep.
    """
    return fs.root >= fs.sweep


def m4(fs: FinSet, delta: float) -> float:
    """Adams & Dugan slender-body theory (cruciform only): p/V = 2 delta / (b R_AD(d/b)).

    b is the inclusive span 2 (r + s). R_AD is interpolated linearly in Morote 2018
    Table 1 (two-figure values). Raises for n != 4, outside d/b = 0.1-0.9 (table range,
    not a limit of the theory), or if the trailing-edge condition fails.

    Note: NACA Rep. 1088's "up to a body-diameter/maximum-span ratio of 0.3" is a result
    (damping and forcing are practically independent of d/b up to 0.3 in A&D's own
    normalization), not a validity limit. The theory's real condition, slenderness, has
    no numerical threshold in the report and is not checked here.
    """
    if fs.n != 4:
        raise ValueError("M4 (Adams & Dugan) covers cruciform (4-fin) configurations only")
    db = fs.d_over_b
    if not 0.1 <= db <= 0.9:
        raise ValueError(f"d/b = {db:.3f} is outside the tabulated range 0.1-0.9")
    if not trailing_edge_ok(fs):
        raise ValueError("trailing edge lies ahead of the tip leading edge (sweep > root chord)")
    rad = float(np.interp(db, _M4_DB, _M4_RAD))
    b = 2 * (fs.body_radius + fs.span)
    return 2 * delta / (b * rad)


EASTMAN_E = 2.15


def m5(fs: FinSet, delta: float) -> float:
    """Eastman-Mikhail: C_lp / C_ldelta = -2.15 y_c / d, so p/V = (2 / 2.15) delta / y_c."""
    return 2 / EASTMAN_E * delta / fs.y_c


def m6(fs: FinSet, delta: float) -> float:
    """Cipolla (2002): N_x = V / (2 pi R_tip tan(90 deg - delta)), so p/V = tan(delta) / R_tip."""
    return math.tan(delta) / fs.r_tip


MODELS = {
    "helix": helix,
    "M0": m0,
    "M1": m1,
    "M2": m2,
    "M3": m3,
    "M4": m4,
    "M5": m5,
    "M6": m6,
}


EASTMAN_DB_RANGE = (0.333, 0.49)  # Sigal 1999: Eastman's ten configurations, folding-fin rocket excluded


def applicability(fs: FinSet) -> dict:
    """Range checks that do not stop a model from being evaluated, for reporting."""
    db = fs.d_over_b
    return {
        "d_over_b": db,
        "M4_table_range": 0.1 <= db <= 0.9,
        "M4_trailing_edge_ok": trailing_edge_ok(fs),
        "M4_cruciform": fs.n == 4,
        "M5_inside_eastman_fit": EASTMAN_DB_RANGE[0] <= db <= EASTMAN_DB_RANGE[1],
        "panel_aspect_ratio": fs.panel_aspect_ratio,  # slenderness: no sourced threshold
    }


def all_models(fs: FinSet, delta: float) -> dict[str, float]:
    """p/V for every model; a model that does not apply returns NaN."""
    out = {}
    for name, fn in MODELS.items():
        try:
            out[name] = fn(fs, delta)
        except ValueError:
            out[name] = float("nan")
    return out
