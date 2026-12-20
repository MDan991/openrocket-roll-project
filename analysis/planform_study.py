"""Parametric fin-planform and roll-rate study for a BT-80 body (Methodology v2, Steps 1.6-1.7).

Fixed by the user (19 Dec 2026): BT-80 body tube.
[Assumption] BT-80 outside diameter 66.0 mm (Estes nominal 2.600 in, from memory; measure
the actual tube). Everything below scales with it.

Other inputs are placeholders until decided:
- 4 fins; d/b = 0.333, 0.40, 0.49 (the range of Eastman's M5 fit, Sigal 1999) [Assumption];
- taper 0.5, no sweep; A_p = 0.5, 1, 2 by scaling only the chord, so r_eff is the same
  for all three fins at a given span (the Step 1.6 design) [Assumption];
- an equal-span rectangle/delta pair (the open Step 1.6 [Decide] item);
- roll rates at 30/60/90 m/s for 2/4/6 deg cant; the motor sets the real speeds [Assumption].

Usage: python -I analysis/planform_study.py
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
import roll_models as rm  # noqa: E402

BODY_D = 0.0660
R = BODY_D / 2
NAMES = ["helix", "M0", "M1", "M2", "M3", "M4", "M5", "M6"]
DB_VALUES = (0.333, 0.40, 0.49)
AP_VALUES = (0.5, 1.0, 2.0)


def span_for(db):
    return R * (1 / db - 1)


def fins_for(db, ap, taper=0.5, sweep=0.0):
    s = span_for(db)
    area = s**2 / ap
    root = 2 * area / (s * (1 + taper))
    return rm.FinSet(root=root, tip=taper * root, span=s, body_radius=R, n=4, sweep=sweep)


def row(v):
    return " ".join(f"{v[k]:6.3f}" for k in NAMES)


def main():
    delta = math.radians(4)
    print(f"BT-80 body, d = {BODY_D * 1000:.1f} mm [Assumption: nominal OD]")
    print("p/V [rad/m] at 4 deg cant, M = 0 (multiply by V for rad/s)")
    for db in DB_VALUES:
        s = span_for(db)
        print(f"\nd/b = {db:.3f}: span {s * 1000:.1f} mm, tip-to-tip {2 * (R + s) * 1000:.0f} mm")
        print("  A_p   root   tip  A_r/A_f r_eff  |" + " ".join(f"{k:>6s}" for k in NAMES))
        vals = {}
        for ap in AP_VALUES:
            fs = fins_for(db, ap)
            vals[ap] = rm.all_models(fs, delta)
            print(f"  {ap:3.1f} {fs.root * 1000:6.1f} {fs.tip * 1000:5.1f}  {fs.ref_area / fs.area:6.2f} "
                  f"{fs.r_eff * 1000:5.1f}mm |" + row(vals[ap]))
        print("  ratio A_p 2 / A_p 0.5: " + " ".join(f"{k} {vals[2.0][k] / vals[0.5][k]:.2f}" for k in NAMES))
        a = rm.applicability(fins_for(db, 1.0))
        print(f"  M5 inside Eastman fit: {a['M5_inside_eastman_fit']}; M4 table range: {a['M4_table_range']}; "
              f"trailing-edge condition: {a['M4_trailing_edge_ok']}")

    print("\nEqual span, equal area, different shape (d/b = 0.40, A_p = 1):")
    rect = rm.all_models(fins_for(0.40, 1.0, taper=1.0), delta)
    tri = rm.all_models(fins_for(0.40, 1.0, taper=0.0), delta)
    for name, taper, v in (("rectangular", 1.0, rect), ("delta", 0.0, tri)):
        fs = fins_for(0.40, 1.0, taper=taper)
        print(f"  {name:11s} root {fs.root * 1000:5.1f} mm, r_eff {fs.r_eff * 1000:5.1f} mm |" + row(v))
    print("  delta/rectangular: " + " ".join(f"{k} {tri[k] / rect[k]:.2f}" for k in NAMES))

    print("\nRoll rates, d/b = 0.40, A_p = 1 fin (rev/s)")
    fs = fins_for(0.40, 1.0)
    print("  cant  V[m/s] " + " ".join(f"{k:>6s}" for k in NAMES) + "   max")
    for cant in (2, 4, 6):
        for V in (30, 60, 90):
            v = rm.all_models(fs, math.radians(cant))
            revs = {k: v[k] * V / (2 * math.pi) for k in NAMES}
            print(f"  {cant:3d}   {V:4d}  " + " ".join(f"{revs[k]:6.1f}" for k in NAMES)
                  + f"  [{max(revs.values()):5.1f}]")

    print("\nWorst case for sensor sampling: 6 deg, 90 m/s, over all d/b and A_p above")
    worst_all = worst_no_m3 = (0.0, None)
    for db in DB_VALUES:
        for ap in AP_VALUES:
            v = rm.all_models(fins_for(db, ap), math.radians(6))
            revs = {k: v[k] * 90 / (2 * math.pi) for k in NAMES}
            top = max(revs, key=revs.get)
            if revs[top] > worst_all[0]:
                worst_all = (revs[top], (db, ap, top))
            rest = {k: x for k, x in revs.items() if k != "M3"}
            top2 = max(rest, key=rest.get)
            if rest[top2] > worst_no_m3[0]:
                worst_no_m3 = (rest[top2], (db, ap, top2))
    print(f"  all models: {worst_all[0]:.0f} rev/s at d/b, A_p, model = {worst_all[1]}")
    print(f"  excluding M3: {worst_no_m3[0]:.0f} rev/s at {worst_no_m3[1]}")


if __name__ == "__main__":
    main()
