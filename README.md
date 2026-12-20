# OpenRocket roll project: code

Scripts written during the desk-study phase of a project that tests OpenRocket's fin roll models (M0–M6 and the helix bound) against flight data and OpenFOAM CFD. The methodology and literature notes are kept separately; this repository holds only code.

All scripts are small, single-purpose and written for Python 3.12 with the standard library (plus NumPy for the analysis script). Run them with `python -I <script> ...`.

## analysis/

- **`mapleaf_benchmark_1dof.py`**: a 1-DOF (vertical) roll check of the MAPLEAF/Niskanen benchmark flight (3 fins, 5° cant, C6-3 motor). It integrates roll with strip-theory forcing and damping and compares the result with the measured roll rate and with the original OpenRocket prediction.
  - Usage: `python -I analysis/mapleaf_benchmark_1dof.py <data_dir>`. `<data_dir>` must contain `C6-3.txt`, `RollingExpData.csv` and `RollingOriginalOR.csv` from the [MAPLEAF repository](https://github.com/henrystoldt/MAPLEAF). Those data files are not included here.
  - **Status: [Estimate].** It uses no measured speed (drag coefficient swept over 0.4/0.6/0.8), a hand-entered mass and roll inertia, a 1.15× motor time-stretch, and a Helmbold-type fin lift slope. Treat its output as a rough check only.

- **`roll_models.py`**: closed-form equilibrium roll rate per unit speed (p/V) for models M0–M6 and the helix bound, for trapezoidal fin sets (Methodology v2, Step 1.4). Version pins and the source of each formula are in the docstrings.
- **`benchmark_models_1dof.py`**: runs those models through a 1-DOF trajectory of the MAPLEAF benchmark flight (Step 1.5). It needs the same MAPLEAF files as above plus `RollingReplicatedOR.csv`. **[Estimate]:** the speed is simulated, not measured.
- **`planform_study.py`**: a parametric fin-shape and roll-rate study for the BT-80 body (Steps 1.6–1.7). The 66.0 mm diameter is a nominal value to be measured; span ratio and speeds are **[Assumption]** placeholders.

- **`motor_speed_study.py`**: 1-DOF vertical flight of the BT-80 rocket on an AeroTech F32T, giving the speed range, ejection timing for each delay, roll rates at peak speed and the roll spin-up time constant. Pass the ThrustCurve certification sample list (JSON) as the argument; it is not committed. Mass, C_D, rail length and roll inertia are **[Assumption]** placeholders.

## tests/

- **`test_roll_models.py`**: hand-calculation checks, plus checks that solve OpenRocket's and RocketPy's roll-moment code for zero moment. Run `python -I tests/test_roll_models.py`.
- **`rocketpy_check.py`**: runs RocketPy 1.13.0 itself and compares it with `roll_models.m3`. Needs `pip install rocketpy==1.13.0`, ideally in a separate virtual environment.

## tools/

Literature and document helpers:

- **`xref.py`**: looks up one or more DOIs on Crossref and prints title, authors, journal, volume, issue, pages and date.
- **`xsearch.py`**: Crossref bibliographic search; prints the top 3 matches for each query string.
- **`s2search.py`**: Semantic Scholar search, filtered to roll/spin/cant/OpenRocket papers, with retry and rate-limit back-off.
- **`h2t.py`**: converts a saved HTML page to plain text (`h2t.py in.html out.txt`).
- **`upd.py`**: a one-off script that applied the 19 Dec 2026 "L1/L2 is exploratory" edits to two Markdown literature-review files. Kept for the record; it will not run against other files.

The Crossref and Semantic Scholar scripts call public APIs without keys. Set `PYTHONIOENCODING=utf-8` on Windows to avoid console encoding errors.
