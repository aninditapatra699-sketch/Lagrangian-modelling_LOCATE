"""
Kernels for the Balearic plastic demo.

These follow the kernel set that LOCATE concatenates in its main simulation
script -- advection, turbulent diffusion, Stokes drift, particle age and
beaching -- but they are written against the **Parcels v3 API**.

The important porting difference from LOCATE (written for Parcels v2):

    Parcels v2:  particle.lon += dlon
    Parcels v3:  particle_dlon += dlon

In v3 a kernel must not write to ``particle.lon`` / ``particle.lat`` directly.
Displacements are accumulated in the reserved ``particle_dlon`` /
``particle_dlat`` variables and applied by the integrator. Porting LOCATE's
kernels without this change gives a run that completes but never moves the
particles, which is silent and easy to miss.
"""

import math

import numpy as np
import parcels
from parcels import Variable

# NOTE: kernels are re-parsed by Parcels and do NOT see module-level names,
# so constants must be written inline inside each kernel (1852.0 * 60.0 is
# metres per degree of latitude). Another small gotcha when porting LOCATE.
M_PER_DEG = 1852.0 * 60.0  # for use outside kernels (plots, diagnostics)


class PlasticParticle(parcels.ScipyParticle):
    """Particle type carrying the LOCATE-style state variables."""


PlasticParticle = PlasticParticle.add_variables(
    [
        Variable("age", initial=0.0, dtype=np.float32),        # seconds afloat
        Variable("beached", initial=0, dtype=np.int32),        # 0 afloat, 1 beached
        Variable("distance", initial=0.0, dtype=np.float32),   # km travelled
        Variable("prev_lon", initial=0.0, dtype=np.float32),
        Variable("prev_lat", initial=0.0, dtype=np.float32),
        Variable("source_id", initial=0, dtype=np.int32),
    ]
)


def AdvectionRK4_beachaware(particle, fieldset, time):
    """RK4 advection that skips particles already flagged as beached."""
    if particle.beached == 0:
        (u1, v1) = fieldset.UV[particle]
        lon1 = particle.lon + u1 * 0.5 * particle.dt
        lat1 = particle.lat + v1 * 0.5 * particle.dt

        (u2, v2) = fieldset.UV[time + 0.5 * particle.dt, particle.depth, lat1, lon1, particle]
        lon2 = particle.lon + u2 * 0.5 * particle.dt
        lat2 = particle.lat + v2 * 0.5 * particle.dt

        (u3, v3) = fieldset.UV[time + 0.5 * particle.dt, particle.depth, lat2, lon2, particle]
        lon3 = particle.lon + u3 * particle.dt
        lat3 = particle.lat + v3 * particle.dt

        (u4, v4) = fieldset.UV[time + particle.dt, particle.depth, lat3, lon3, particle]

        particle_dlon += (u1 + 2 * u2 + 2 * u3 + u4) / 6.0 * particle.dt  # noqa: F821
        particle_dlat += (v1 + 2 * v2 + 2 * v3 + v4) / 6.0 * particle.dt  # noqa: F821


def StokesDrift(particle, fieldset, time):
    """Add surface Stokes drift from the wave forcing (LOCATE `Stokes` kernel)."""
    if particle.beached == 0:
        (us, vs) = fieldset.UVst[particle]
        particle_dlon += us * particle.dt  # noqa: F821
        particle_dlat += vs * particle.dt  # noqa: F821


def BrownianDiffusion(particle, fieldset, time):
    """Isotropic random walk representing unresolved turbulent dispersion."""
    if particle.beached == 0:
        kh = fieldset.Kh
        r = math.sqrt(2 * kh * math.fabs(particle.dt))
        dx = ParcelsRandom.normalvariate(0, 1) * r  # noqa: F821
        dy = ParcelsRandom.normalvariate(0, 1) * r  # noqa: F821
        particle_dlat += dy / (1852.0 * 60.0)  # noqa: F821
        particle_dlon += dx / (1852.0 * 60.0 * math.cos(particle.lat * math.pi / 180))  # noqa: F821


def BeachingVelocity(particle, fieldset, time):
    """
    Beach a particle when the local current speed drops below a threshold.

    This is LOCATE's velocity-based beaching criterion: near the coastline the
    model velocities tend to zero, so a near-zero speed is used as a proxy for
    a particle having reached the shore. It is crude -- it cannot represent
    resuspension -- but it needs no extra input data, which is why LOCATE also
    ships a distance-to-shore alternative.
    """
    if particle.beached == 0:
        (u, v) = fieldset.UV[particle]
        # IMPORTANT: on a spherical mesh, fieldset.UV returns velocities already
        # converted to degrees/second. Comparing that number against a threshold
        # in m/s beaches every particle on the first timestep. Convert back.
        u_ms = u * 1852.0 * 60.0 * math.cos(particle.lat * math.pi / 180)
        v_ms = v * 1852.0 * 60.0
        speed = math.sqrt(u_ms * u_ms + v_ms * v_ms)
        if speed < fieldset.beach_threshold:
            particle.beached = 1


def ParticleAge(particle, fieldset, time):
    """Track time afloat and cumulative distance travelled."""
    if particle.beached == 0:
        particle.age += math.fabs(particle.dt)
        dlat = (particle.lat - particle.prev_lat) * 1852.0 * 60.0
        dlon = (
            (particle.lon - particle.prev_lon)
            * 1852.0 * 60.0
            * math.cos(particle.lat * math.pi / 180)
        )
        particle.distance += math.sqrt(dlat * dlat + dlon * dlon) / 1000.0
    particle.prev_lon = particle.lon
    particle.prev_lat = particle.lat


def DeleteOutOfBounds(particle, fieldset, time):
    """Remove particles that leave the domain instead of crashing the run."""
    if particle.state >= 50:
        particle.delete()
