"""
An idealised Ibiza Channel fieldset.

The point of this module is that the demo runs end-to-end with no CMEMS
credentials and no downloads -- clone, `pip install -r requirements.txt`,
`python run_demo.py`, done. The flow is a caricature, not a simulation: a
southwestward Northern Current along the northern edge, an anticyclonic
recirculation in the channel, and velocities tapered to zero over land so
that the velocity-based beaching kernel has something to bite on.

Swap this for `run_cmems.py` to drive the same kernels with real
Copernicus Marine fields.
"""

import numpy as np
from parcels import Field, FieldSet, Geographic, GeographicPolar, VectorField

import config

# Island footprints: (centre lon, centre lat, lon radius, lat radius)
ISLANDS = [
    (1.43, 38.92, 0.21, 0.25),   # Ibiza
    (1.45, 38.69, 0.08, 0.04),   # Formentera
    (2.75, 39.60, 0.35, 0.25),   # SW Mallorca
]


def _land_mask(lon2d, lat2d):
    """1 over water, tapering to 0 inside island footprints."""
    mask = np.ones_like(lon2d)
    for clon, clat, rlon, rlat in ISLANDS:
        r = np.sqrt(((lon2d - clon) / rlon) ** 2 + ((lat2d - clat) / rlat) ** 2)
        mask = np.minimum(mask, np.clip((r - 1.0) / 0.3, 0.0, 1.0))
    return mask


def build_fieldset(nt=241, dt_hours=1.0):
    """Return a Parcels FieldSet with UV (currents) and UVst (Stokes drift)."""
    lon = np.arange(config.LON_MIN, config.LON_MAX + 1e-9, 0.02, dtype=np.float32)
    lat = np.arange(config.LAT_MIN, config.LAT_MAX + 1e-9, 0.02, dtype=np.float32)
    time = np.arange(nt, dtype=np.float64) * dt_hours * 3600.0

    lon2d, lat2d = np.meshgrid(lon, lat)
    mask = _land_mask(lon2d, lat2d)

    U = np.zeros((nt, lat.size, lon.size), dtype=np.float32)
    V = np.zeros_like(U)
    Ust = np.zeros_like(U)
    Vst = np.zeros_like(U)

    # Northern Current: southwestward, strongest along the northern boundary
    jet = np.exp(-((lat2d - 39.45) / 0.18) ** 2)
    # Anticyclonic recirculation east of Ibiza
    ex, ey = 2.00, 39.05
    rx, ry = (lon2d - ex) / 0.35, (lat2d - ey) / 0.28
    gauss = np.exp(-(rx**2 + ry**2))

    for it in range(nt):
        # gentle inertial-ish modulation so the flow is not steady
        phase = np.sin(2 * np.pi * it * dt_hours / 34.0)
        # background channel flow + Northern Current jet + recirculation
        u = -0.06 - 0.45 * jet - 0.30 * gauss * ry + 0.03 * phase
        v = -0.04 - 0.22 * jet + 0.30 * gauss * rx - 0.02 * phase
        U[it] = (u * mask).astype(np.float32)
        V[it] = (v * mask).astype(np.float32)

        # Stokes drift from a persistent NE (Tramuntana-like) wave field
        Ust[it] = (-0.035 * mask).astype(np.float32)
        Vst[it] = (-0.020 * mask).astype(np.float32)

    fieldset = FieldSet.from_data(
        {"U": U, "V": V},
        {"lon": lon, "lat": lat, "time": time},
        mesh="spherical",
    )

    fu = Field("Ust", Ust, lon=lon, lat=lat, time=time, mesh="spherical")
    fv = Field("Vst", Vst, lon=lon, lat=lat, time=time, mesh="spherical")
    fu.units = GeographicPolar()
    fv.units = Geographic()
    fieldset.add_field(fu)
    fieldset.add_field(fv)
    fieldset.add_vector_field(VectorField("UVst", fu, fv))

    fieldset.add_constant("Kh", config.KH)
    fieldset.add_constant("beach_threshold", config.BEACH_VEL_THRESHOLD)
    return fieldset
