"""
Configuration for the Balearic Sea plastic-dispersion demo.

Mirrors the role of LOCATE's `UPC_config.py`: one place where domain,
release, physics and output settings live, so the run scripts stay clean.
"""

from datetime import datetime, timedelta
from pathlib import Path

ROOT = Path(__file__).parent
FIGDIR = ROOT / "figures"
OUTDIR = ROOT / "output"

# ---------------------------------------------------------------- domain ----
# Ibiza Channel / south Mallorca box (the "coastal" domain in LOCATE terms)
LON_MIN, LON_MAX = 0.60, 2.80
LAT_MIN, LAT_MAX = 38.30, 39.70

# ---------------------------------------------------------------- release ---
# Release points: harbour / beach outfalls acting as litter sources.
# LOCATE reads these from an Excel workbook (one sheet per release point);
# here the same information sits in a single CSV for portability.
RELEASE_CSV = ROOT / "release_points.csv"

START_TIME = datetime(2023, 8, 1)      # August = observed Balearic litter peak
RUNTIME = timedelta(days=4)
RELEASE_EVERY = timedelta(hours=3)     # LOCATE default: hourly release
PARTICLES_PER_RELEASE = 10

# ---------------------------------------------------------------- physics ---
DT = timedelta(minutes=10)
OUTPUT_DT = timedelta(hours=1)

KH = 10.0              # horizontal diffusivity [m2/s] for the random-walk kernel
STOKES_ON = True       # include Stokes drift kernel
WIND_DRIFT_FACTOR = 0.0  # windage; 0 for submerged microplastic, ~0.01-0.03 for macro

BEACHING = "velocity"  # "velocity" | "none"  (LOCATE also offers "distance")
BEACH_VEL_THRESHOLD = 0.02  # m/s; below this a particle is treated as beached

# ---------------------------------------------------------------- runtime ---
MODE = "scipy"         # "scipy" (no compiler needed) or "jit" (faster)
REWRITE = True         # LOCATE convention: False re-uses the existing zarr
ZARR_OUT = OUTDIR / "balearic_demo.zarr"

# ---------------------------------------------------------------- CMEMS -----
# Only needed by run_cmems.py. Credentials come from the environment.
CMEMS_PHY = "cmems_mod_med_phy-cur_anfc_4.2km_PT1H-m"
CMEMS_WAV = "cmems_mod_med_wav_anfc_4.2km_PT1H-i"
