"""Run RocketPy v1.13.0 itself and compare with roll_models.m3 (Methodology v2, Step 1.8, M3 check).

Needs: pip install rocketpy==1.13.0 (use a separate venv).
Usage: python -I tests/rocketpy_check.py analysis
"""
import math, sys, importlib.metadata as md
sys.path.insert(0, sys.argv[1])
import roll_models as rm
from rocketpy.rocket.aero_surface.fins import TrapezoidalFins
print("rocketpy", md.version("rocketpy"))
for fs in (rm.FinSet(0.07,0.035,0.05,0.0205,4,0.03), rm.FinSet(0.041,0.0205,0.03075,0.0205,4,0.0)):
  for cant in (2,4,6):
    f = TrapezoidalFins(n=fs.n, root_chord=fs.root, tip_chord=fs.tip, span=fs.span,
                        rocket_radius=fs.body_radius, cant_angle=cant, sweep_length=fs.sweep)
    clf, cld, crad = f.roll_parameters
    a, b = clf.get_value_opt(0.0), cld.get_value_opt(0.0)
    L = 2*fs.body_radius
    pv_rp = 2*a*crad/(L*b)          # from M3 = q A L clf d - (rho V/2) A L^2 cld w/2 = 0
    pv_mine = rm.m3(fs, math.radians(cant))
    # strip-theory C_lp with the fin's own slope a_f = Cna1 * A_r / A_f, per (w L / 2V):
    cna1 = f.clalpha_single_fin.get_value_opt(0.0)
    a_f = cna1*fs.ref_area/fs.area
    clp_strip = 2*rm.k_R(fs)*fs.n*a_f*math.cos(crad)*fs.s2/(fs.ref_area*L**2)
    print(f"cant {cant}: p/V RocketPy-run {pv_rp:.4f}  roll_models.m3 {pv_mine:.4f}  "
          f"cld_RocketPy/cld_strip {b/clp_strip:.4f}  A_f/A_r {fs.area/fs.ref_area:.4f}")
