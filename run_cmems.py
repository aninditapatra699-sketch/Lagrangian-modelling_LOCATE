"""
Same kernels, real forcing.

`run_demo.py` uses an idealised fieldset so the repository is runnable with
no credentials. This script is the drop-in replacement that reads Copernicus
Marine Mediterranean fields instead, which is the configuration LOCATE itself
uses (LOCATE downloads CMEMS plus an OPeNDAP harbour-resolution nest for
Barcelona; here the equivalent nest would be SOCIB WMOP over the Balearics).

Requires:
    pip install copernicusmarine
    export COPERNICUSMARINE_SERVICE_USERNAME=...
    export COPERNICUSMARINE_SERVICE_PASSWORD=...

    python run_cmems.py
"""

from datetime import timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import parcels

import config
import locate_kernels as lk

DATA = Path(__file__).parent / "data"


def download():
    """Subset the Mediterranean analysis products over the Balearic box."""
    import copernicusmarine as cm

    DATA.mkdir(exist_ok=True)
    end = config.START_TIME + config.RUNTIME + timedelta(days=1)

    cm.subset(
        dataset_id=config.CMEMS_PHY,
        variables=["uo", "vo"],
        minimum_longitude=config.LON_MIN,
        maximum_longitude=config.LON_MAX,
        minimum_latitude=config.LAT_MIN,
        maximum_latitude=config.LAT_MAX,
        minimum_depth=0,
        maximum_depth=2,
        start_datetime=config.START_TIME,
        end_datetime=end,
        output_filename="med_phy.nc",
        output_directory=str(DATA),
    )

    cm.subset(
        dataset_id=config.CMEMS_WAV,
        variables=["VSDX", "VSDY"],  # Stokes drift components
        minimum_longitude=config.LON_MIN,
        maximum_longitude=config.LON_MAX,
        minimum_latitude=config.LAT_MIN,
        maximum_latitude=config.LAT_MAX,
        start_datetime=config.START_TIME,
        end_datetime=end,
        output_filename="med_wav.nc",
        output_directory=str(DATA),
    )


def build_fieldset():
    """Wrap the downloaded NetCDF into a Parcels FieldSet."""
    from parcels import Field, FieldSet, Geographic, GeographicPolar, VectorField

    dims = {"lon": "longitude", "lat": "latitude", "time": "time"}

    fieldset = FieldSet.from_netcdf(
        filenames={
            "U": str(DATA / "med_phy.nc"),
            "V": str(DATA / "med_phy.nc"),
        },
        variables={"U": "uo", "V": "vo"},
        dimensions={**dims, "depth": "depth"},
        allow_time_extrapolation=True,
    )

    if config.STOKES_ON:
        fu = Field.from_netcdf(str(DATA / "med_wav.nc"), ("Ust", "VSDX"), dims,
                               mesh="spherical", allow_time_extrapolation=True)
        fv = Field.from_netcdf(str(DATA / "med_wav.nc"), ("Vst", "VSDY"), dims,
                               mesh="spherical", allow_time_extrapolation=True)
        fu.units = GeographicPolar()
        fv.units = Geographic()
        fieldset.add_field(fu)
        fieldset.add_field(fv)
        fieldset.add_vector_field(VectorField("UVst", fu, fv))

    fieldset.add_constant("Kh", config.KH)
    fieldset.add_constant("beach_threshold", config.BEACH_VEL_THRESHOLD)
    return fieldset


def main():
    if not (DATA / "med_phy.nc").exists():
        print("no local data found -- downloading from Copernicus Marine")
        download()

    fieldset = build_fieldset()
    sources = pd.read_csv(config.RELEASE_CSV)

    lons, lats, sids = [], [], []
    for _, row in sources.iterrows():
        n = int(row.particles_per_release)
        lons += list(row.lon + np.random.normal(0, 0.004, n))
        lats += list(row.lat + np.random.normal(0, 0.004, n))
        sids += [int(row.source_id)] * n

    pset = parcels.ParticleSet(
        fieldset=fieldset,
        pclass=lk.PlasticParticle,
        lon=lons,
        lat=lats,
        source_id=sids,
        prev_lon=lons,
        prev_lat=lats,
        time=config.START_TIME,
        repeatdt=config.RELEASE_EVERY,
    )

    kernels = [lk.AdvectionRK4_beachaware]
    if config.STOKES_ON:
        kernels.append(lk.StokesDrift)
    kernels += [lk.BrownianDiffusion, lk.BeachingVelocity,
                lk.ParticleAge, lk.DeleteOutOfBounds]

    out = config.OUTDIR / "balearic_cmems.zarr"
    config.OUTDIR.mkdir(exist_ok=True)
    pset.execute(
        kernels,
        runtime=config.RUNTIME,
        dt=config.DT,
        output_file=pset.ParticleFile(name=str(out), outputdt=config.OUTPUT_DT),
    )
    print("wrote", out)


if __name__ == "__main__":
    np.random.seed(42)
    main()
