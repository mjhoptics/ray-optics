""" Package for optical ray tracing and calculations

    The :mod:`~.raytr` subpackage provides core classes and functions
    for optical ray tracing and analyses. These include:

        - Base level ray tracing, :mod:`~.raytrace`
        - Calculation of wavefront aberration, :mod:`~.waveabr`
        - Specification of aperture, field, wavelength and defocus,
          :mod:`~.opticalspec`
        - Higher level ray tracing, in terms of aperture, field and wavelength,
          :mod:`~.trace`
        - Functions setting vignetting and clear apertures and support for 
          pupil exploration, :mod:`~.vigcalc`
        - Tracing of fans, lists and grids of rays, including refocusing of OPD
          values, :mod:`~.analyses`
        - Exception classes for reporting ray trace errors, :mod:`~.traceerror`
        - Sample generation for ray grids, :mod:`~.sampler`

    The overall optical model is managed by the :class:`~.OpticalModel` class
"""

from typing import NamedTuple
from rayoptics.coord_geometry_types import Vec3d, Dir3d
from rayoptics.raytr.traceerror import TraceError


class RaySeg(NamedTuple):
    "ray intersection and transfer data"
    p: Vec3d
    d: Dir3d
    dst: float
    nrml: Dir3d

class RayPkg(NamedTuple):
    "Ray data, optical path length, and ray trace wavelength"
    ray: list[RaySeg]
    op: float
    wvl: float

class RayResult(NamedTuple):
    "A RayPkg and either a RayError or None"
    pkg: RayPkg
    err: TraceError | None
