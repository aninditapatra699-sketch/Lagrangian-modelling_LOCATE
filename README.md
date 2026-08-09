# LOCATE applied to the Ibiza Channel

A small, self-contained application of the **LOCATE** toolchain
([UPC-LOCATE/LOCATE](https://github.com/UPC-LOCATE/LOCATE)) — the ESA-funded,
[OceanParcels](https://oceanparcels.org)-based set of tools for simulating
floating-plastic dispersion in nearshore waters — moved from its native
Barcelona configuration to the **Balearic Sea / Ibiza Channel**.

The repository runs end to end with **no credentials and no downloads**: an
idealised fieldset stands in for the operational forcing, so anyone can clone
it and reproduce the figures in a few minutes. A second entry point
(`run_cmems.py`) drives exactly the same kernel chain with real Copernicus
Marine fields.

![Trajectories](figures/trajectories.png)

---

## Result

Four coastal litter sources, released three-hourly over four days
(1,280 particles), advected by currents + Stokes drift + a turbulent random
walk, with velocity-based beaching:

| Source | Beached % | Median distance (km) |
|---|---|---|
| Ibiza east (harbour approach) | 9.1 | 41.9 |
| Sant Antoni offshore | 0.0 | 43.2 |
| Es Freus channel | 0.0 | 44.7 |
| Palma Bay outer | 6.2 | 72.3 |

Sources released east of Ibiza strand on the island's eastern shore within the
run; sources to the west and south advect offshore to the southwest and do not
beach at all over four days. The asymmetry comes from the interaction between
the along-channel flow and the recirculation east of Ibiza, and it is the sort
of source-to-shore signal that a coastal-resolution nest is needed to resolve.

![Concentration](figures/concentration.png)

**These numbers describe the idealised fieldset, not the real Ibiza Channel.**
The flow here is a caricature built to exercise the toolchain. Run
`run_cmems.py` for physically meaningful results.

---

## Layout

| File | Role | LOCATE equivalent |
|---|---|---|
| `config.py` | domain, release, physics and output settings | `UPC_config.py` |
| `locate_kernels.py` | advection, Stokes drift, diffusion, age, beaching | `UPC_Parcels_kernels.py` |
| `synthetic_fieldset.py` | idealised Ibiza Channel forcing (no credentials needed) | — |
| `run_demo.py` | main simulation driver | `UPC_main_simulation.py` |
| `run_cmems.py` | same kernels, real Copernicus Marine forcing | `Download_data.py` + main |
| `plots.py` | trajectory map, concentration heatmap, beaching table | `plot_*` config options |
| `release_points.csv` | litter sources | `Data_sampler/*.xlsx` |

## Run it

```bash
python -m venv venv && source venv/bin/activate
pip install -r requirements.txt

python run_demo.py     # ~5 min, writes output/balearic_demo.zarr
python plots.py        # writes figures/ and output/beaching_summary.csv
```

For real forcing:

```bash
pip install copernicusmarine
export COPERNICUSMARINE_SERVICE_USERNAME=...
export COPERNICUSMARINE_SERVICE_PASSWORD=...
python run_cmems.py
```

---

## Porting notes: LOCATE (Parcels v2) → Parcels v3

LOCATE targets Python 3.8 and Parcels v2. This repository runs on
**Parcels 3.1.4**, and the migration is not cosmetic. Four things broke, three
of them silently — recorded here because they are the parts worth knowing
before anyone else attempts the same port.

**1. Displacements must go through `particle_dlon` / `particle_dlat`.**
Parcels v2 kernels wrote `particle.lon += dlon` directly. In v3 that assignment
is discarded: displacements accumulate in reserved variables that the
integrator applies after the kernel chain. Ported naively, the run completes
normally and the particles never move.

**2. `recovery=` is gone from `pset.execute()`.**
v2 passed error handlers as a `{StatusCode: kernel}` mapping. In v3 the handler
is simply another kernel appended to the chain.

**3. A kernel must not `return` a status code.**
Leaving `return StatusCode.Success` in the out-of-bounds handler terminates
execution after a single timestep. The symptom is a valid-looking zarr file
containing every particle with exactly one output record — easy to miss if you
only check that the file exists.

**4. `fieldset.UV` returns degrees/second on a spherical mesh.**
Not m/s. Comparing that value against a beaching threshold expressed in m/s
flags 100% of particles as beached on the first timestep. `BeachingVelocity`
now converts back explicitly before the comparison.

Minor: particle variables need numpy dtypes (`np.float32`, not `"float32"`),
and kernels are re-parsed by Parcels so they cannot see module-level constants
— those must be written inline inside each kernel body.

---

## Scientific caveats

- **Beaching by velocity threshold** is LOCATE's simplest criterion: near-zero
  local speed as a proxy for having reached the shore. It cannot represent
  resuspension, so beaching is permanent and beached fractions are upper
  bounds. LOCATE also ships a distance-to-shore criterion, which needs
  high-resolution shoreline pre-processing; that is the natural next step here.
- **No windage.** `WIND_DRIFT_FACTOR` is 0, appropriate for well-mixed
  microplastic. Floating macroplastic needs roughly 1–3%, and the result is
  sensitive to it.
- **No submergence, fouling or fragmentation.** Particles stay at the surface
  with fixed properties.
- **Surface-only, 2D advection.**

## Next steps

- Swap the idealised fieldset for a SOCIB WMOP (~2 km ROMS) nest inside the
  Copernicus Marine Mediterranean product, and compare source attribution
  between the two resolutions.
- Validate the drift physics against real surface drifters before interpreting
  any beaching result.
- Replace threshold beaching with the distance-to-shore kernel plus a
  resuspension timescale.

## Credit and licence

The kernel design, configuration pattern and workflow follow
[UPC-LOCATE/LOCATE](https://github.com/UPC-LOCATE/LOCATE), developed within the
ESA-funded LOCATE project at UPC, and are reimplemented here against the
Parcels v3 API. LOCATE is released under GPL-3.0; this repository is
distributed under the same licence. Built on
[OceanParcels](https://oceanparcels.org).
