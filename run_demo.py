"""
Run the Balearic plastic-dispersion demo on the idealised fieldset.

This mirrors the structure of LOCATE's `UPC_main_simulation.py`:
read release points -> build the particle class -> concatenate kernels ->
execute -> write zarr -> plot.

    python run_demo.py
"""

import shutil
from datetime import timedelta

import numpy as np
import pandas as pd
import parcels

import config
import locate_kernels as lk
from synthetic_fieldset import build_fieldset


def main():
    config.OUTDIR.mkdir(exist_ok=True)
    config.FIGDIR.mkdir(exist_ok=True)

    if config.ZARR_OUT.exists():
        if not config.REWRITE:
            print(f"REWRITE is False and {config.ZARR_OUT} exists -- nothing to do.")
            return
        shutil.rmtree(config.ZARR_OUT)

    hours = int(config.RUNTIME.total_seconds() / 3600) + 1
    fieldset = build_fieldset(nt=hours + 1)

    # ------------------------------------------------------------- release --
    sources = pd.read_csv(config.RELEASE_CSV)
    lons, lats, sids = [], [], []
    for _, row in sources.iterrows():
        n = int(row.particles_per_release)
        # small jitter so co-located particles do not follow identical paths
        lons += list(row.lon + np.random.normal(0, 0.004, n))
        lats += list(row.lat + np.random.normal(0, 0.004, n))
        sids += [int(row.source_id)] * n

    pclass = lk.PlasticParticle
    if config.MODE == "jit":
        pclass = pclass  # see README: JIT needs a working C compiler

    pset = parcels.ParticleSet(
        fieldset=fieldset,
        pclass=pclass,
        lon=lons,
        lat=lats,
        source_id=sids,
        prev_lon=lons,
        prev_lat=lats,
        repeatdt=config.RELEASE_EVERY,
    )
    print(f"{len(sources)} sources, {len(lons)} particles per release, "
          f"every {config.RELEASE_EVERY}")

    # ------------------------------------------------------------- kernels --
    # LOCATE concatenates its kernels in one list; order matters, because
    # beaching must be evaluated after the particle has been displaced.
    kernels = [lk.AdvectionRK4_beachaware]
    if config.STOKES_ON:
        kernels.append(lk.StokesDrift)
    kernels.append(lk.BrownianDiffusion)
    if config.BEACHING == "velocity":
        kernels.append(lk.BeachingVelocity)
    kernels.append(lk.ParticleAge)
    # Parcels v2 (what LOCATE targets) passed error handlers via
    # `pset.execute(..., recovery={...})`. In v3 that argument is gone: the
    # handler is just another kernel appended to the chain.
    kernels.append(lk.DeleteOutOfBounds)
    print("kernels:", " + ".join(k.__name__ for k in kernels))

    outfile = pset.ParticleFile(name=str(config.ZARR_OUT), outputdt=config.OUTPUT_DT)

    pset.execute(
        kernels,
        runtime=config.RUNTIME,
        dt=config.DT,
        output_file=outfile,
        verbose_progress=False,
    )

    print(f"\nwrote {config.ZARR_OUT}")


if __name__ == "__main__":
    np.random.seed(42)
    main()
