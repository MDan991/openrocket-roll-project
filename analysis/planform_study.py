"""Parametric fin-planform and roll-rate study (Methodology v2, Steps 1.6-1.7).

The body diameter and motor are still open decisions, so this is parametric:
- body diameters 29, 41 and 54 mm [Assumption: common tube sizes];
- 4 fins, span s = 1.5 r, giving d/b = 0.40, inside Eastman's 0.333-0.49 range
  and Morote's table [Assumption];
- taper 0.5, no sweep. Only the chord scale changes between fins, which gives
  panel aspect ratios A_p of 0.5, 1 and 2 at identical r_eff (the Step 1.6 design);
- an equal-span comparison: rectangular vs delta fin (the Step 1.6 [Decide] item);
- roll rates at 30/60/90 m/s for 2/4/6 deg cant [Assumption: speed range].

Usage: python -I analysis/planform_study.py
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
import roll_models as rm  # noqa: E402

NAMES = ["helix", "M0", "M1", "M2", "M3", "M4", "M5", "M6"]


def fins_for(body_d, ap, taper=0.5, span_ratio=1.5, sweep=0.0):
    r = body_d / 2
    s = span_ratio * r
    area = s**2 / ap
    root = 2 * area / (s * (1 + taper))
    return rm.FinSet(root=root, tip=taper * root, span=s, body_radius=r, n=4, sweep=sweep)


def row(fs, delta):
    v = rm.all_models(fs, delta)
    return " ".join(f"{v[k]:6.3f}" for k in NAMES)


delta = math.radians(4)
print("p/V [rad/m] at 4 deg cant, M = 0 (multiply by V for rad/s)")
for body_d in (0.029, 0.041, 0.054):
    print(f"\nBody {body_d * 1000:.0f} mm, span {0.75 * body_d * 1000:.1f} mm, d/b = 0.40")
    print("  A_p   root  tip   A_r/A_f r_eff  |" + " ".join(f"{k:>6s}" for k in NAMES))
    vals = {}
    for ap in (0.5, 1.0, 2.0):
        fs = fins_for(body_d, ap)
        vals[ap] = rm.all_models(fs, delta)
        print(f"  {ap:3.1f} {fs.root * 1000:5.1f} {fs.tip * 1000:5.1f}  {fs.ref_area / fs.area:6.2f} "
              f"{fs.r_eff * 1000:5.1f}mm |" + row(fs, delta))
    print("  spread A_p 2 vs 0.5 (ratio): " + " ".join(
        f"{k} {vals[2.0][k] / vals[0.5][k]:.2f}" for k in NAMES))

print("\nEqual span, different shape (41 mm body, span 30.75 mm, equal area):")
for name, taper in (("rectangular", 1.0), ("delta", 0.0)):
    fs = fins_for(0.041, 1.0, taper=taper)
    v = rm.all_models(fs, delta)
    print(f"  {name:11s} r_eff {fs.r_eff * 1000:5.1f} mm |" + row(fs, delta))
a = rm.all_models(fins_for(0.041, 1.0, taper=0.0), delta)
b = rm.all_models(fins_for(0.041, 1.0, taper=1.0), delta)
print("  delta/rectangular: " + " ".join(f"{k} {a[k] / b[k]:.2f}" for k in NAMES))

print("\nRoll rates for the 41 mm, A_p = 1 fin (rev/s); max over models in brackets")
fs = fins_for(0.041, 1.0)
print("  cant  V[m/s] " + " ".join(f"{k:>6s}" for k in NAMES) + "   max")
for cant in (2, 4, 6):
    for V in (30, 60, 90):
        v = rm.all_models(fs, math.radians(cant))
        revs = {k: v[k] * V / (2 * math.pi) for k in NAMES}
        print(f"  {cant:3d}   {V:4d}  " + " ".join(f"{revs[k]:6.1f}" for k in NAMES)
              + f"  [{max(revs.values()):5.1f}]")
