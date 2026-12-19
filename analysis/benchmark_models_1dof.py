"""Run the roll models through a 1-DOF trajectory of the MAPLEAF/Niskanen benchmark flight.

Methodology v2, Step 1.5 (and a preview of Step 1.9). [Estimate] throughout:
- no speed was measured, so speed comes from a 1-DOF vertical simulation with a
  swept drag coefficient (C_D = 0.4, 0.6, 0.8);
- dry mass and roll inertia are summed by hand from Jake1.mapleaf;
- C6-3 thrust curve with MAPLEAF's burn-time stretch of 1.15; 1 m rail; sea-level air.

Each model is run in the form dp/dt = (N q F S1 / I_x) * (delta - (p/V) * delta / k),
where F is the model's forcing lift slope per fin area and k its equilibrium p/V
(roll_models.py). This is exact for M0-M3 and the helix bound (damping linear in p/V)
and is how M5 is defined (M1 forcing, Eastman damping). M6 has no dynamics: p = k V.
M4 is not run: the benchmark has 3 fins.

Usage: python -I analysis/benchmark_models_1dof.py <dir with C6-3.txt, RollingExpData.csv,
       RollingOriginalOR.csv, RollingReplicatedOR.csv>
"""
import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import roll_models as rm  # noqa: E402

d = sys.argv[1]
FS = rm.FinSet(root=0.05, tip=0.02967, span=0.0302, body_radius=0.0145, n=3,
               sweep=0.0302 * math.tan(math.radians(14.7127)))
DELTA = math.radians(5)

# Motor (C6-3.txt: time, thrust, ..., mass flow), stretched by 1.15 as in MAPLEAF.
T, F, MD = [], [], []
for line in open(os.path.join(d, "C6-3.txt")):
    s = line.split()
    if len(s) >= 4 and s[0][0].isdigit():
        T.append(float(s[0])); F.append(float(s[1])); MD.append(float(s[3]))
T, F, MD = map(np.array, (T, F, MD))
K = 1.15
TS, FSs, MDs = T * K, F / K, MD / K
MPROP = np.trapezoid(MD, T)
MDRY = 0.007506 + 0.00952 + 0.03 + 0.0531 + 0.00245      # [Assumption] from Jake1.mapleaf
IX = 9.44e-7 + 3.86e-7 + 1.1838e-5 + 2.151e-6 + 5.0e-7  # [Assumption] from Jake1.mapleaf
A_BODY = math.pi * FS.body_radius**2

# Forcing lift slope per fin area (all codes use the same Diederich/Helmbold form here).
AP = FS.panel_aspect_ratio
A3D = 2 * math.pi * AP / (1 + math.sqrt(1 + (AP / FS.cos_gamma_c) ** 2))
FORCING = {
    "helix": A3D,
    "M0": rm.one_plus_tau(FS) * A3D,
    "M1": rm.k_T(FS) * A3D,
    "M2": rm.k_T(FS) * A3D,
    "M3": rm.k_T(FS) * A3D,
    "M5": rm.k_T(FS) * A3D,
}
EQ = {name: fn(FS, DELTA) for name, fn in rm.MODELS.items() if name != "M4"}


def load(name):
    rows = [x for x in list(csv.reader(open(os.path.join(d, name))))[1:] if len(x) > 1 and x[1]]
    # Files differ in sign convention; compare magnitudes.
    return np.array([float(x[0]) for x in rows]), np.abs([float(x[1]) for x in rows])


TE, PE = load("RollingExpData.csv")
TO, PO = load("RollingOriginalOR.csv")
TR, PR = load("RollingReplicatedOR.csv")


def run(cd, dt=1e-3, rail=1.0, t_end=4.0):
    t = h = v = 0.0
    m = MDRY + MPROP
    p = {k: 0.0 for k in FORCING}
    out = []
    while t < t_end:
        thrust = np.interp(t, TS, FSs, right=0); md = np.interp(t, TS, MDs, right=0)
        q = 0.5 * 1.2 * v * v
        acc = (thrust - q * cd * A_BODY) / m - 9.81
        if h < 0.01 and acc < 0:
            acc = 0
        if h > rail and v > 1:
            for k in p:
                p[k] += FS.n * q * FORCING[k] * FS.s1 * (DELTA - p[k] / v * DELTA / EQ[k]) / IX * dt
        v += acc * dt; h += v * dt; m -= md * dt; t += dt
        row = {"t": t, "v": v, **p, "M6": EQ["M6"] * v if h > rail else 0.0}
        out.append(row)
    return out


def at(tt, tv, pv):
    return pv[np.argmin(abs(tv - tt))]


print("Equilibrium p/V [rad/m] and ratio to helix bound:")
for k, val in EQ.items():
    print(f"  {k:5s} {val:7.3f}  {val / EQ['helix']:.3f}")
print(f"  (1+tau) = {rm.one_plus_tau(FS):.3f}, k_T = {rm.k_T(FS):.3f}, k_R = {rm.k_R(FS):.3f}, "
      f"A_p = {AP:.3f}, A_r/A_f = {FS.ref_area / FS.area:.3f}")
print(f"Flight peak {PE.max():.0f} rad/s at {TE[np.argmax(PE)]:.2f} s; "
      f"OR v0.9 peak {PO.max():.0f}; OR v15.03 peak {PR.max():.0f}")
names = ["helix", "M0", "M1", "M2", "M3", "M5", "M6"]
for cd in (0.4, 0.6, 0.8):
    out = run(cd)
    tv = np.array([r["t"] for r in out])
    print(f"\nC_D = {cd}: V_max = {max(r['v'] for r in out):.1f} m/s")
    print("  peak p [rad/s]: " + ", ".join(f"{k} {max(r[k] for r in out):.0f}" for k in names))
    print("   t   V    " + " ".join(f"{k:>6s}" for k in names) + "  flight  ORv0.9  OR15.03")
    for tt in (0.6, 1.0, 1.5, 2.0, 2.3, 3.0, 3.9):
        r = out[int(np.argmin(abs(tv - tt)))]
        print(f"  {tt:3.1f} {r['v']:5.1f} " + " ".join(f"{r[k]:6.1f}" for k in names)
              + f"  {at(tt, TE, PE):6.1f}  {at(tt, TO, PO):6.1f}  {at(tt, TR, PR):6.1f}")
