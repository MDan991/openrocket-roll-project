"""Speed range and roll rates for the BT-80 study rocket on an AeroTech F32-8T (Steps 1.6-1.7).

[Estimate] throughout: a 1-DOF vertical flight, no wind, sea-level ISA density.
Inputs that are [Assumption] until the rocket is built and weighed:
- dry mass (without motor) 0.35 / 0.50 / 0.65 kg;
- C_D 0.45 / 0.60 / 0.75 on the body cross-section;
- 1.5 m launch rail;
- roll inertia 2e-4 / 4e-4 kg m^2 (time-constant estimate only).
Motor: F32T thrust curve from ThrustCurve.org (certification data, motor id
5f4294d20002310000000251): 56.9 N s, 1.83 s burn, 64 g loaded, 31 g propellant.
The curve is not committed; download it and pass the JSON sample list as the argument.

Usage: python -I analysis/motor_speed_study.py <f32t_cert.json>
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import roll_models as rm  # noqa: E402
from planform_study import BODY_D, NAMES, fins_for  # noqa: E402

samples = json.load(open(sys.argv[1]))
T = np.array([p["time"] for p in samples])
F = np.array([p["thrust"] for p in samples])
IMPULSE = np.trapezoid(F, T)
M_MOTOR, M_PROP = 0.064, 0.031
A_REF = math.pi * (BODY_D / 2) ** 2
RHO, G = 1.225, 9.81


def fly(m_dry, cd, rail=1.5, dt=1e-3):
    t = h = v = 0.0
    burned = 0.0
    rail_v = None
    out = []
    while True:
        thrust = float(np.interp(t, T, F, right=0.0))
        burned += thrust * dt / IMPULSE * M_PROP
        m = m_dry + M_MOTOR - min(burned, M_PROP)
        drag = 0.5 * RHO * v * abs(v) * cd * A_REF
        a = (thrust - drag) / m - G
        if h <= 0 and a < 0 and t < T[-1]:
            a = 0.0
        v += a * dt
        h += v * dt
        t += dt
        if rail_v is None and h >= rail:
            rail_v = v
        out.append((t, h, v))
        if t > T[-1] + 9 or (t > T[-1] and h < 0):
            break
    arr = np.array(out)
    return rail_v, arr


def ejection(arr, delay):
    """AeroTech delays count from the end of thrust [Assumption: burnout = end of the curve]."""
    t_ej = T[-1] + delay
    t_ap = arr[np.argmax(arr[:, 1]), 0]
    j = min(int(np.searchsorted(arr[:, 0], t_ej)), len(arr) - 1)
    v = arr[j, 2] if arr[-1, 0] >= t_ej else float("nan")
    return f"{t_ej - t_ap:+5.1f}/{abs(v):4.1f}"


print(f"F32T: impulse {IMPULSE:.1f} N s, burn {T[-1]:.2f} s, peak {F.max():.1f} N; BT-80 d = {BODY_D * 1000:.1f} mm")
print("\n m_dry  C_D  T/W(avg) rail-exit V  V_max   t(V_max)  apogee  t_apogee  time V>20 m/s"
      "  ejection vs apogee [s] / descent speed [m/s] for delay 4, 6, 8")
vmax_all = []
for m_dry in (0.35, 0.50, 0.65):
    for cd in (0.45, 0.60, 0.75):
        rv, arr = fly(m_dry, cd)
        i = int(np.argmax(arr[:, 2]))
        vmax_all.append(arr[i, 2])
        above = arr[arr[:, 2] > 20]
        span20 = (above[-1, 0] - above[0, 0]) if len(above) else 0.0
        tw = (IMPULSE / T[-1]) / ((m_dry + M_MOTOR) * G)
        print(f"  {m_dry:.2f}  {cd:.2f}   {tw:4.1f}      {rv:5.1f}     {arr[i, 2]:5.1f}   {arr[i, 0]:5.2f}   "
              f"{arr[:, 1].max():6.0f}   {arr[np.argmax(arr[:, 1]), 0]:5.2f}     {span20:4.2f} s  "
              + "  ".join(ejection(arr, d) for d in (4, 6, 8)))
V_HI, V_LO = max(vmax_all), min(vmax_all)
print(f"\nV_max range over these assumptions: {V_LO:.0f}-{V_HI:.0f} m/s")

print(f"\nEquilibrium roll rate at V_max = {V_HI:.0f} m/s (upper bound; rev/s)")
print("  d/b    A_p  cant " + " ".join(f"{k:>6s}" for k in NAMES))
worst = worst_no_m3 = 0.0
for db in (0.333, 0.40, 0.49):
    for ap in (0.5, 1.0, 2.0):
        fs = fins_for(db, ap)
        for cant in (2, 6):
            v = rm.all_models(fs, math.radians(cant))
            revs = {k: v[k] * V_HI / (2 * math.pi) for k in NAMES}
            if cant == 6:
                worst = max(worst, max(revs.values()))
                worst_no_m3 = max(worst_no_m3, max(x for k, x in revs.items() if k != "M3"))
            if ap == 1.0 or cant == 6:
                print(f"  {db:.3f}  {ap:3.1f}  {cant}   " + " ".join(f"{revs[k]:6.1f}" for k in NAMES))
print(f"  worst case at 6 deg: {worst:.0f} rev/s (all models), {worst_no_m3:.0f} rev/s (excluding M3)")

print("\nRoll time constant tau = I_x / (0.5 rho V N a S2), strip damping [Estimate]")
print("  (a = fin's own 3-D slope, as in the helix bound; OpenRocket's 2pi damping gives a shorter tau)")
for db, ap in ((0.333, 0.5), (0.40, 1.0), (0.49, 2.0)):
    fs = fins_for(db, ap)
    a3d = 2 * math.pi * fs.panel_aspect_ratio / (1 + math.sqrt(1 + fs.panel_aspect_ratio**2))
    for ix in (2e-4, 4e-4):
        for V in (20, V_HI):
            tau = ix / (0.5 * RHO * V * fs.n * a3d * fs.s2)
            print(f"  d/b {db:.3f}, A_p {ap:3.1f}, I_x {ix:.0e}, V {V:4.0f} m/s: tau = {tau:5.3f} s")
