#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2026 Michael J. Hayford
""" Vignetting and clear aperture setting operations

.. Created on Mon Sep 21 15:28:25 2026

.. codeauthor: Michael J. Hayford
"""
import warnings
import logging
from dataclasses import dataclass
import operator
from functools import wraps

from rayoptics.coord_geometry_types import V2d, Vec2d, Vec3d, Dir3d

from math import sqrt, copysign, atan2
import numpy as np
from scipy.optimize import newton, brentq, fsolve
import scipy.optimize as sciopt

import rayoptics.optical.model_constants as mc

from rayoptics.raytr import trace, RayResult, RayPkg
from rayoptics.raytr import traceerror as terr

import rayoptics.raytr.raytrace as rt
from rayoptics.util.misc_math import normalize, rot_v1_into_v2, is_fuzzy_zero
import rayoptics.optical.model_constants as mc

logger = logging.getLogger(__name__)

# label for coordinate chooser
xy_str = 'xy'


class AimInfo:
    """ Chief ray target point wrt surface 1 
    
    This class supports a common underlying storage of the chief ray target point. Different views of the 3d coodinate vector are provided as needed for the tangent plane definition or wide angle z_enp definition.

    The correct definition of "zero" for the chief ray target point is at the paraxial entrance pupil location.

    AimInfo(np.array([0., 0., fod.enp_dist])) should be used to initialize both tangent plane and wide angle systems.

    Attributes:
        aim_info (Vec3d): The 3D coordinate vector for the chief ray target point.
        xyz_selector (int): The index for selecting the appropriate coordinate view.
    """
    def __init__(self, aim_info: Vec3d, xyz_selector: int=1):
        self._aim_info: Vec3d = aim_info
        self.xyz_selector: int = xyz_selector

    def __repr__(self):
        return f"AimInfo(aim_info={self._aim_info}, xyz_selector={self.xyz_selector})"

    def __str__(self):
        if self.xyz_selector == 2:
            return f"AimInfo: z_enp={self.z_enp}"
        else:
            return f"AimInfo: aim_pt=[{self.aim_pt[0]}, {self.aim_pt[1]}]"
    
    @property
    def aim_pt(self) -> Vec2d:
        return self._aim_info[:2]

    @aim_pt.setter
    def aim_pt(self, value: V2d):
        self._aim_info[:2] = np.array(value)

    @property
    def z_enp(self) -> float:
        return self._aim_info[2]

    @z_enp.setter
    def z_enp(self, value: float):
        self._aim_info[2] = value

    @property
    def t_prm(self) -> float:
        return self._aim_info[self.xyz_selector]

    @t_prm.setter
    def t_prm(self, value: float):
        self._aim_info[self.xyz_selector] = value


def aim_pt2z_enp(fld, enp_dist):
    """ convert fld's aim_pt to z_enp """
    p0, d0 = fld.fov.obj_coords(fld)
    aim_pt = fld.aim_info._aim_info
    z_enp = enp_dist
    if is_fuzzy_zero(d0[0]):
        z_enp -= aim_pt[1] * ( d0[2] / d0[1] )
    else:
        z_enp -= aim_pt[0] * ( d0[2] / d0[0] )

    aim_info = AimInfo(np.array([0., 0., z_enp]), xyz_selector=2)
    return aim_info


def z_enp2aim_pt(fld, enp_dist):
    """ convert fld's z_enp to aim_pt """
    p0, d0 = fld.fov.obj_coords(fld)
    aim_vec = fld.aim_info._aim_info
    z_enp = aim_vec[2]
    aim_pt = aim_vec + (enp_dist - z_enp) * d0 / d0[2]
    aim_info = AimInfo(np.array(aim_pt), xyz_selector=1)
    if fld.y == 0 and not fld.x == 0:
        aim_info.xyz_selector = 0
    return aim_info


def iterate_ray(opt_model, ifcx, xy_target, fld, wvl, **kwargs):
    """ iterates a ray to xy_target on interface ifcx, returns aim points on
    the paraxial entrance pupil plane

    If idcx is None, i.e. a floating stop surface, returns xy_target.

    If the iteration fails, a TraceError will be raised
    """
    rr = None
    # (miss, aim, rr) of the iterate closest to xy_target whose ray reached
    # ifcx: used if the solver raises because a later trial ray fails
    best = None
    def y_stop_coordinate(y1, *args):
        nonlocal rr, best
        seq_model, ifcx, pt0, obj2enp_dist, wvl, y_target, not_wa = args
        pt1 = np.array([0., y1, obj2enp_dist])
        dir0 = normalize(pt1 - pt0)
        # handle case where entrance pupil is behind the object (issue #120)
        if not_wa and dir0[2] * seq_model.z_dir[0] < 0:
            dir0 = -dir0

        rr = trace_ray_skeleton(rt.trace, seq_model, pt0, dir0, wvl)
        final_coord = coord_at_ifc(rr, ifcx)

        y_ray = final_coord[1]
        miss = abs(y_ray - y_target)
        if best is None or miss < best[0]:
            best = (miss, y1, rr)
        return y_ray - y_target

    def surface_coordinate(coord, *args):
        nonlocal rr, best
        seq_model, ifcx, pt0, dist, wvl, target, not_wa = args
        pt1 = np.array([coord[0], coord[1], dist])
        dir0 = normalize(pt1 - pt0)
        if not_wa and dir0[2] * seq_model.z_dir[0] < 0:
            dir0 = -dir0

        rr = trace_ray_skeleton(rt.trace, seq_model, pt0, dir0, wvl)
        final_coord = coord_at_ifc(rr, ifcx)
        
        xy_ray = np.array([final_coord[0], final_coord[1]])
        miss = np.linalg.norm(xy_ray - target)
        if best is None or miss < best[0]:
            best = (miss, np.array(coord, dtype=float), rr)
        return xy_ray - target

    seq_model = opt_model['seq_model']
    osp = opt_model['optical_spec']

    fod = opt_model['analysis_results']['parax_data'].fod
    obj2enp_dist = fod.obj_dist + fod.enp_dist
    
    not_wa = not osp['fov'].is_wide_angle

    pt0, d0 = osp.obj_coords(fld)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if ifcx is not None:
            if pt0[0] == 0.0 and xy_target[0] == 0.0:
                # do 1D iteration if field and target points are zero in x
                y_target = xy_target[1]
                try:
                    start_y, results = secant_brentq(y_stop_coordinate, 0.,
                                                     args=(seq_model, ifcx, pt0,
                                                           obj2enp_dist, wvl, 
                                                           y_target, not_wa),
                                                     tol=1e-7, rtol=5e-6,
                                                     disp=False, 
                                                     full_output=True)
                except RuntimeError as rte:
                    # if we come here, start_y is a RuntimeResults object
                    # print(rte)
                    start_y = results.root
                except terr.TraceError:
                    start_y, rr = best_iterate(best, 0.0, rr)
                start_coords = np.array([0., start_y])
            else:
                # do 2D iteration. epsfcn is a parameter increment,
                #  make proportional to pupil radius
                try:
                    start_coords = fsolve(surface_coordinate, 
                                          np.array([0., 0.]),
                                          epsfcn=0.0001*fod.enp_radius,
                                          args=(seq_model, ifcx, pt0, 
                                                obj2enp_dist, wvl, 
                                                xy_target, not_wa))
                except terr.TraceError:
                    start_coords, rr = best_iterate(best, np.array([0., 0.]),
                                                    rr)
        else:  # floating stop surface - use entrance pupil for aiming
            start_coords = np.array([0., 0.]) + xy_target

    return start_coords, rr


def iterate_ray_raw(pthlist, ifcx, xy_target, pt0, d0, 
                    obj2pup_dist, eprad, wvl, not_wa, **kwargs):
    """ iterates a ray to xy_target on interface ifcx, returns aim points on
    the paraxial entrance pupil plane

    If idcx is None, i.e. a floating stop surface, returns xy_target.

    If the iteration fails, a TraceError will be raised
    """
    rr = None
    # (miss, aim, rr) of the iterate closest to xy_target whose ray reached
    # ifcx: used if the solver raises because a later trial ray fails
    best = None
    def y_stop_coordinate(y1, *args):
        nonlocal rr, best
        pthlist, ifcx, pt0, obj2pup_dist, wvl, y_target, not_wa = args
        pt1 = np.array([0., y1, obj2pup_dist])
        dir0 = normalize(pt1 - pt0)
        # handle case where entrance pupil is behind the object (issue #120)
        if not_wa and dir0[2] * pthlist[0][mc.Zdir] < 0:
            dir0 = -dir0

        rr = trace_ray_skeleton(rt.trace_raw, iter(pthlist), pt0, dir0, wvl)
        final_coord = coord_at_ifc(rr, ifcx)

        y_ray = final_coord[1]
        miss = abs(y_ray - y_target)
        if best is None or miss < best[0]:
            best = (miss, y1, rr)
        return y_ray - y_target

    def surface_coordinate(coord, *args):
        nonlocal rr, best
        pthlist, ifcx, pt0, dist, wvl, target, not_wa = args
        pt1 = np.array([coord[0], coord[1], dist])
        dir0 = normalize(pt1 - pt0)
        if not_wa and dir0[2] * pthlist[0][mc.Zdir] < 0:
            dir0 = -dir0

        rr = trace_ray_skeleton(rt.trace_raw, iter(pthlist), pt0, dir0, wvl)
        final_coord = coord_at_ifc(rr, ifcx)

        xy_ray = np.array([final_coord[0], final_coord[1]])
        miss = np.linalg.norm(xy_ray - target)
        if best is None or miss < best[0]:
            best = (miss, np.array(coord, dtype=float), rr)
        return xy_ray - target

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if ifcx is not None:
            if pt0[0] == 0.0 and xy_target[0] == 0.0:
                # do 1D iteration if field and target points are zero in x
                y_target = xy_target[1]
                try:
                    start_y, results = secant_brentq(y_stop_coordinate, 0.,
                                                     args=(pthlist, ifcx, pt0,
                                                           obj2pup_dist, wvl, 
                                                           y_target, not_wa),
                                                     tol=1e-7, rtol=5e-6,
                                                     disp=False, 
                                                     full_output=True)
                except RuntimeError as rte:
                    # if we come here, start_y is a RuntimeResults object
                    # print(rte)
                    start_y = results.root
                except terr.TraceError:
                    start_y, rr = best_iterate(best, 0.0, rr)
                start_coords = np.array([0., start_y])
            else:
                # do 2D iteration. epsfcn is a parameter increment,
                #  make proportional to pupil radius
                try:
                    start_coords = fsolve(surface_coordinate, 
                                          np.array([0., 0.]),
                                          epsfcn=0.0001*eprad,
                                          args=(pthlist, ifcx, pt0, 
                                                obj2pup_dist, wvl, 
                                                xy_target, not_wa))
                except terr.TraceError:
                    start_coords, rr = best_iterate(best, np.array([0., 0.]),
                                                    rr)
        else:  # floating stop surface - use entrance pupil for aiming
            start_coords = np.array([0., 0.]) + xy_target

    return start_coords, rr


def secant_brentq(func, x0, args=(), tol=1.48e-8, maxiter=50,
                  x1=None, rtol=0.0,
                  full_output=False, disp=True):
    """
    Find a root of a real or complex function using the secant method.

    Based on `scipy.optimize.newton`, it uses a forward difference and the secant method of `newton` to bracket the zero. The bracketed zero is handed to brentq to find the solution.
    """
    # Must agree with CONVERGED, SIGNERR, CONVERR, ...  in zeros.h
    _ECONVERGED = 0
    _ESIGNERR = -1  # used in _chandrupatla
    _ECONVERR = -2
    _EVALUEERR = -3
    _ECALLBACK = -4
    _EINPROGRESS = 1

    def _results_select(full_output, r, method):
        """Select from a tuple of (root, funccalls, iterations, flag)"""
        x, funcalls, iterations, flag = r
        if full_output:
            results = sciopt.RootResults(root=x,
                                        iterations=iterations,
                                        function_calls=funcalls,
                                        flag=flag, method=method)
            return x, results
        return x

    if tol <= 0:
        raise ValueError(f"tol too small ({tol:g} <= 0)")
    maxiter = operator.index(maxiter)
    if maxiter < 1:
        raise ValueError("maxiter must be greater than 0")

    # Convert to float (don't use float(x0); this works also for complex x0)
    # Use np.asarray because we want x0 to be a numpy object, not a Python
    # object. e.g. np.complex(1+1j) > 0 is possible, but (1 + 1j) > 0 raises
    # a TypeError
    x0 = np.asarray(x0)[()] * 1.0
    p0 = x0
    funcalls = 0

    # Secant method
    method = "secant"
    if x1 is not None:
        if x1 == x0:
            raise ValueError("x1 and x0 must be different")
        p1 = x1
    else:
        eps = 1e-4
        p1 = x0 * (1 + eps)
        p1 += (eps if p1 >= 0 else -eps)
    q0 = func(p0, *args)
    funcalls += 1
    q1 = func(p1, *args)
    funcalls += 1
    if abs(q1) < abs(q0):
        p0, p1, q0, q1 = p1, p0, q1, q0
    if q0 * q1 >= 0:
        # zero hasn't been bracketed yet
        for itr in range(maxiter):
            # print(f"secant: {itr=:2d}: {p0=:10.3e}, {q0=:10.3e}  -  {p1=:10.3e}, {q1=:10.3e}")
            if q1 == q0:
                if p1 != p0:
                    msg = f"Tolerance of {p1 - p0} reached."
                    if disp:
                        msg += (
                            f" Failed to converge after {itr + 1} iterations,"
                            f" value is {p1}."
                        )
                        raise RuntimeError(msg)
                    logger.debug(f" secant_brentq: q1 == q0: {msg}")
                    warnings.warn(msg, RuntimeWarning, stacklevel=2)
                p = (p1 + p0) / 2.0
                logger.debug(f" secant_brentq: {p=}, secant converged after {itr + 1} iterations, {funcalls} function calls")
                return _results_select(
                    full_output, (p, funcalls, itr + 1, _ECONVERR), method)
            else:
                if abs(q1) > abs(q0):
                    p = (-q0 / q1 * p1 + p0) / (1 - q0 / q1)
                else:
                    p = (-q1 / q0 * p0 + p1) / (1 - q1 / q0)
            if np.isclose(p, p1, rtol=rtol, atol=tol):
                logger.debug(f" secant_brentq: secant converged after {itr + 1} iterations, {funcalls} function calls")
                return _results_select(
                    full_output, (p, funcalls, itr + 1, _ECONVERGED), method)
            p0, q0 = p1, q1
            p1 = p
            q1 = func(p1, *args)
            funcalls += 1
            if q0 * q1 < 0:
                logger.debug(f" secant_brentq: zero bracketed after {itr + 1} iterations, {funcalls} function calls")
                break

        if q0 * q1 >= 0:
            msg = f"Failed to converge after {itr + 1} iterations, value is {p}."
            logger.debug(f" secant_brentq: {msg}")
            if disp:
                raise RuntimeError(msg)
            # like newton(disp=False), return the last estimate: brentq
            # would raise a ValueError for an interval with no sign change
            return _results_select(
                full_output, (p, funcalls, itr + 1, _ECONVERR), method)

    results = brentq(func, p0, p1, args=args, xtol=tol, rtol=rtol, 
                     maxiter=maxiter, full_output=full_output, disp=disp)
    root, root_results = results
    logger.debug(f" secant_brentq: solution p={root}, {root_results.iterations} iterations, {root_results.function_calls} function calls")
    return results


def iterate_pupil_ray(opt_model, indx, xy, start_r0, r_target, 
                      fld, wvl, **kwargs):
    """ iterates a ray to r_target on interface indx, returns aim points on
    the paraxial entrance pupil plane

    If indx is None, i.e. a floating stop surface, returns r_target.

    If the iteration fails, a :class:`~.traceerror.TraceError` will be raised

    Args:
        opm: :class:`~.OpticalModel` instance
        indx: index of interface whose edge is the iteration target
        xy: 0 or 1 depending on x or y axis as the pupil direction
        start_r0: iteration starting point
        r_target: clear aperture radius that is the iteration target.
        fld: :class:`~.Field` point for wave aberration calculation
        wvl: wavelength of ray (nm)

    Returns:
        start_coords: pupil coordinates for ray thru r_target on ifc indx.

    """

    def r_pupil_coordinate(xy_coord, *args):
        opt_model, indx, xy, fld, wvl, r_target = args

        rel_p1: Vec2d = np.array([0., 0.])
        rel_p1[xy] = xy_coord

        rr = trace_ray_skeleton(trace.trace_base, opt_model, rel_p1, fld, wvl, 
                                apply_vignetting=False, check_apertures=False)
        if rr.err is not None:
            ray_pkg = rr.err.ray_pkg
            if isinstance(rr.err, terr.TraceMissedSurfaceError):
                # no surface intersection, so no ray data at indx
                if rr.err.surf <= indx:
                    rr.err.rel_p1 = rel_p1
                    raise rr.err
            else:
                if rr.err.surf < indx:
                    rr.err.rel_p1 = rel_p1
                    raise rr.err

        # compute the radial distance to the intersection point
        p = rr.pkg[mc.ray][indx][mc.p]
        r_ray = copysign(sqrt(p[0]**2 + p[1]**2), r_target)
        delta = r_ray - r_target
        logger.debug(f"  {xy_coord=:8.5f}   {r_ray=:8.5f}    "
                     f"delta={delta:9.2g}")
        return delta

    start_coords = np.array([0., 0.])
    if indx is not None:
        logging.captureWarnings(True)
        try:
            # set `x1` so that search goes inward from the edge.
            # see case #2 of issue #225
            eps = 1e-4
            p1 = start_r0 * (1 - eps)
            # print(f"p0={start_r0}, {p1=}, is close {np.isclose(start_r0, p1)}")
            start_r, results = secant_brentq(r_pupil_coordinate, 
                                             start_r0, x1=p1,
                                             args=(opt_model, indx, xy,
                                                   fld, wvl, r_target), 
                                             tol=1e-7, rtol=5e-5, 
                                             disp=False, full_output=True)
        except RuntimeError as rte:
            # if we come here, set start_r to a RuntimeResults object
            start_r = results.root
            print(f"rayiter.iterate_pupil_ray {rte=}")
        except terr.TraceError as rt_err:
            logger.debug(f"  {type(rt_err).__name__}: surf={rt_err.surf}    ")
            start_r = 0.9*rt_err.rel_p1[xy]
        start_coords[xy] = start_r

    else:  # floating stop surface - use entrance pupil for aiming
        start_coords[xy] = r_target

    return start_coords

    """
    opt_model, ifcx, xy, fld, wvl, r_target = args

    seq_model, ifcx, dir0, obj_dist, wvl = args
    seq_model, ifcx, pt0, obj2enp_dist, wvl, not_wa = args
    seq_model, ifcx, pt0, dist, wvl, target, not_wa = args
    """

def r_pupil_coordinate(xy_coord, *args):
    opt_model, ifcx, xy, fld, wvl, r_target = args

    rel_p1: Vec2d = np.array([0., 0.])
    rel_p1[xy] = xy_coord
    rr = trace_ray_skeleton(trace.trace_base, opt_model, rel_p1, fld, wvl, 
                            apply_vignetting=False, check_apertures=False)
    if rr.err is not None:
        ray_pkg = rr.err.ray_pkg
        if isinstance(rr.err, terr.TraceMissedSurfaceError):
            # no surface intersection, so no ray data at ifcx
            if rr.err.surf <= ifcx:
                rr.err.rel_p1 = rel_p1
                raise rr.err
        else:
            if rr.err.surf < ifcx:
                rr.err.rel_p1 = rel_p1
                raise rr.err
    else:
        final_coord = rr.pkg.ray[ifcx][mc.p]

        # compute the radial distance to the intersection point
        p = rr.pkg.ray[ifcx][mc.p]
        r_ray = copysign(sqrt(p[0]**2 + p[1]**2), r_target)
        delta = r_ray - r_target
        logger.debug(f"  {xy_coord=:8.5f}   {r_ray=:8.5f}    "
                        f"delta={delta:9.2g}")
    return final_coord, rr


def enp_z_coordinate(z_enp, *args):
    """ Trace a ray thru the center of the entrance pupil at z_enp. 
    
    Args:

        z_enp:      The z distance from the 1st interface of the 
                    entrance pupil for the field angle dir0
        seq_model:  The sequential model
        ifcx:   index of the aperture stop interface
        dir0:       direction cosine vector in object space
        obj_dist:   object distance to first interface
        wvl:        wavelength of raytrace (nm)

    """
    seq_model, ifcx, dir0, obj_dist, wvl = args
    obj2enp_dist = obj_dist + z_enp
    pt1 = np.array([0., 0., obj2enp_dist])
    rot_mat = rot_v1_into_v2(np.array([0., 0., 1.]), dir0)
    pt0 = np.matmul(rot_mat, -pt1) + pt1

    rr = trace_ray_skeleton(rt.trace, seq_model, pt0, dir0, wvl)
    if rr.err is None:
        final_coord = rr.pkg.ray[ifcx][mc.p]
    else:
        final_coord = np.array([0., 0., 0.])

    return final_coord, rr


def surface_coordinate_1d(y1, *args):
    seq_model, ifcx, xy, pt0, obj2enp_dist, wvl, not_wa = args
    # print(f"{y1=}   {obj2enp_dist=}")
    pt1 = np.array([0., 0., obj2enp_dist])
    pt1[xy] = y1
    dir0 = normalize(pt1 - pt0)
    # handle case where entrance pupil is behind the object (issue #120)
    if not_wa and dir0[2] * seq_model.z_dir[0] < 0:
        dir0 = -dir0

    rr = trace_ray_skeleton(rt.trace, seq_model, pt0, dir0, wvl)
    if rr.err is None:
        final_coord = rr.pkg.ray[ifcx][mc.p]
    else:
        final_coord = np.array([0., 0., 0.])

    return final_coord, rr


def surface_coordinate_2d(coord, *args):
    seq_model, ifcx, xy, pt0, dist, wvl, not_wa = args
    pt1 = np.array([coord[0], coord[1], dist])
    dir0 = normalize(pt1 - pt0)
    if not_wa and dir0[2] * seq_model.z_dir[0] < 0:
        dir0 = -dir0
    
    try:
        ray_pkg = RayPkg(*rt.trace(seq_model, pt0, dir0, wvl))
        
    except terr.TraceError as ray_error:
        ray_pkg = RayPkg(*ray_error.ray_pkg)
        rr = RayResult(ray_pkg, ray_error)
        final_coord = np.array([0., 0., 0.])
        if ray_error.surf < ifcx:
            raise ray_error
    else:
        rr = RayResult(ray_pkg, None)
        final_coord = ray_pkg.ray[ifcx][mc.p]
    return final_coord, rr


def trace_ray_skeleton(rt_funct, *trace_args, **trace_kwargs):
    try:
        ray_pkg = RayPkg(*rt_funct(*trace_args, **trace_kwargs))

    except terr.TraceError as ray_error:
        logger.debug(f'   -> ray_error: "{type(ray_error).__name__}", '
                     f'{ray_error.surf=}')
        ray_pkg = RayPkg(*ray_error.ray_pkg)
        rr = RayResult(ray_pkg, ray_error)
    else:
        rr = RayResult(ray_pkg, None)
    return rr


def coord_at_ifc(rr, ifcx):
    """ Ray intersection point on ifc `ifcx`, or raise rr.err if the ray
    didn't get there.

    A TraceMissedSurfaceError at `ifcx` has no intersection point on `ifcx`,
    so it is raised too. Other errors (e.g. TIR) at or after `ifcx` leave a
    valid intersection point there, and the partial ray package holds it.
    """
    if rr.err is not None:
        if isinstance(rr.err, terr.TraceMissedSurfaceError):
            if rr.err.surf <= ifcx:
                raise rr.err
        elif rr.err.surf < ifcx:
            raise rr.err
    return rr.pkg.ray[ifcx][mc.p]


def best_iterate(best, default, rr):
    """ Fall back on the closest iterate when the solver gives up on a
    TraceError.

    A trial ray can fail after the iteration has, in effect, converged, e.g.
    a secant step computed from 2 residuals that are both rounding noise can
    be huge. The best iterate is far better than `default`, the paraxial
    starting point.

    Returns:
        (aim, rr) of the best iterate, or (`default`, `rr`) if there is none
    """
    if best is None:
        return default, rr
    _, aim, best_rr = best
    return aim, best_rr


def log_results(find_real_enp):
    """ Decorator to log the results of find_real_enp """
    @wraps(find_real_enp)
    def wrapper(opm, stop_idx, fld, wvl, eval_pkg, check_direction):
        t_targ_0, rr = find_real_enp(opm, stop_idx, fld, wvl, 
                                     eval_pkg, check_direction)
        fov = fld.fov
        if t_targ_0 is None:
            logger.info(f"fld: ({fov.key[0]}, {fov.key[1]}) {fld.yv:5.1f}:  "
                        "failed")
        else:
            dir0 = rr.pkg.ray[0][mc.d]
            t_prm = t_targ_0.t_prm
            ht_at_stop = rr.pkg.ray[stop_idx][mc.p][mc.y]
            logger.info(f"fld: ({fov.key[0]}, {fov.key[1]}) {fld.yv:5.1f}:   "
                        f"{dir0[1]=:8.4f}   {t_prm=:8.4f}  {ht_at_stop=:10.2e}")
        return t_targ_0, rr
    return wrapper


@log_results
def find_real_enp(opm, stop_idx, fld, wvl, eval_pkg, check_direction=True):
    """ Locate the z center of the real pupil for `fld`, wrt 1st ifc
    
    This function implements a 2 step process to finding the chief ray 
    for `fld` and `wvl` for wide angle systems. `fld` should be of type 
    ('object', 'angle'), even for finite object distances.

    The first phase searches for the window of pupil locations by sampling the 
    z coordinate starting from the paraxial pupil location. The real pupil can move either inward or outward from the paraxial pupil location. As soon as 2 successful rays are traced, the search direction is updated if needed. The search continues until z_enp values are found giving rays that straddle the stop center. If no interval is found that contains the central ray, a finer sampled search is done to find the edges more accurately. If only a single successful trace is in hand, a second, more finely subdivided search is conducted around the successful point.

    The outcome is a range, start_t -> end_t, an estimate of where the crossing point is (t_estimate), and a ray iteration (using :func:`~.raytr.wideangle.find_z_enp_on_interval`) to find the center of the stop surface.
    """
    def eval_param(t_prm, *args):
        """ returns the function value or None, if fct failed to evaluate. """
        final_coord, rr = fct(t_prm, *args)
        if rr.err is None:
            ht_at_stop = final_coord[mc.y]
            logger.debug(f"  ray passed at t_prm={t_prm:10.5f},  "
                         f"{ht_at_stop=:9.3g}   (find_real_enp_eval_param)")
            # print(f"  ray passed at z_enp={z_enp:10.5f}, {ht_at_stop=:7.3f}")
            return ht_at_stop
        else:
            logger.debug(f"  {type(rr.err).__name__} at surf {rr.err.surf} "
                         f"for {t_prm=:10.5f}")
            return None

    fct, args, (t_targ_0, del_t) = eval_pkg
    fct_plus_args = fct, args
    
    sm = opm['seq_model']
    osp = opm['osp']
    fov = osp['fov']

    fod = opm['ar']['parax_data'].fod

    pt0, dir0 = osp.obj_coords(fld)

    # filter on-axis chief ray if it goes thru the stop center. 
    # t_prm is the paraxial result in that case.
    if dir0[2] == 1:  # axial chief ray
        final_coord, rr = fct(t_targ_0.t_prm, *args)
        if final_coord[mc.y] == 0.:
            logger.debug(f"  axial chief ray, t_prm={t_targ_0.t_prm:8.4f}  "
                         f"ray failure: {not rr.err is None}")
            return t_targ_0, rr

    start_t = None
    prev_t = None
    end_t = None
    t_prm = t_targ_0.t_prm
    t_target = 0.
    keep_going = True
    direction = 'first'
    first_surf_misses = 0
    # protect against infinite loops
    trial = 0
    # if the trace succeeds 5 times in a row, go on to the next phase
    successes = 0

    logger.debug(" begin enp window search")
    while keep_going and trial < 64 and first_surf_misses < 2:
        final_coord, rr = fct(t_prm, *args)
        if rr.err is None:
            ht_at_stop = final_coord[mc.y]
            logger.debug(f"  ray passed at t_prm={t_prm:10.5f},  "
                         f"{ht_at_stop=:9.3g}   (find_real_enp)")
            successes += 1

            if abs(ht_at_stop - t_target) < 5e-6:
                t_targ_0.t_prm = t_prm
                return t_targ_0, rr

            if start_t is None:
                start_t = t_prm, ht_at_stop
            prev_t = end_t
            end_t = t_prm, ht_at_stop
            if successes > 1:
                # check for a zero crossing, if so, we're done
                if prev_t[1] * end_t[1] < 0:
                    keep_going = False
            if successes == 2 and check_direction:
                # check that we're searching in the right direction
                if abs(start_t[1]) < abs(end_t[1]):
                    if direction == 'first':
                        # first time through, reverse direction and start on 
                        # the other side of t_prm_0.
                        logger.debug("  --> reverse search direction")
                        del_t = -del_t
                        t_prm = t_targ_0.t_prm
                        direction = 'reverse'
                        end_t, start_t = start_t, end_t
            if successes == 2:
                dir = np.sign(del_t)
                logger.debug(" found an opening, try find_t_prm_unbounded")
                try:
                    t_prm, rr, results = find_t_prm_unbounded(opm, stop_idx, 
                                                              end_t[0], dir,
                                                              fct_plus_args)
                except (IndexError, ValueError, terr.TraceError):
                    pass
                else:
                    final_coord = rr.pkg.ray[stop_idx][mc.p]
                    ht_at_stop = final_coord[mc.y]
                    if abs(ht_at_stop - t_target) < 5e-6:
                        t_targ_0.t_prm = t_prm
                        return t_targ_0, rr

        else:
            logger.debug(f"  ray failed at t_prm={t_prm:10.5f}, "
                         f"{type(rr.err).__name__} at surf {rr.err.surf}")
            if isinstance(rr.err, terr.TraceMissedSurfaceError):
                # if the first surface was missed, then exit
                msg1 = f"trial {trial}   {t_prm=:8.4f}"
                if rr.err.surf == 1:
                    logger.debug(f" num 1st surf misses {first_surf_misses+1}: "
                                 +msg1)
                    del_t = -del_t
                    t_prm = t_targ_0.t_prm
                    first_surf_misses += 1
            if start_t is not None:
                if direction == 'first':
                    logger.debug("  --> reverse search direction")
                    del_t = -del_t
                    t_prm = t_targ_0.t_prm
                    direction = 'reverse'
                    end_t, start_t = start_t, end_t
                else:
                    keep_going = False
        t_prm += del_t
        if is_fuzzy_zero(t_prm):
            # if we sample directly at t_prm=0, i.e. the vertex of the first 
            # surface, the surface intersection method won't find the right 
            # root. Perturb the sample point slightly away from zero to avoid this problem
            t_prm = del_t/10
        trial += 1

    if start_t is None or end_t is None:
        return None, rr
    t_prm_a, ht_at_stop_a = start_t
    t_prm_b, ht_at_stop_b = end_t
    logger.debug(f" enp window: start_t={t_prm_a:10.5f}  end_t={t_prm_b:10.5f}")

    # If start and end are equal, then only one ray was successful.
    # Sample t_prm evenly 1 del_t to either side.
    if t_prm_a == t_prm_b:
        start_new = t_prm_a - del_t
        end_new = t_prm_b + del_t
        start_t = None
        end_t = None
        for t_prm in np.linspace(start_new, end_new, num=8):
            # args = sm, stop_idx, dir0, fod.obj_dist, wvl
            final_coord, rr = fct(t_prm, *args)
            if rr.err is None:
                ht_at_stop = final_coord[mc.y]
                if start_t is None:
                    start_t = t_prm, ht_at_stop
                end_t = t_prm, ht_at_stop
            logger.debug(f"  sample point {t_prm=:8.4f}  ray passed: "
                         f"{rr.err is None}")
        if start_t is None or end_t is None:
            return None, rr
        a, b = start_t[0], end_t[0]

    # test for crossing between the end points
    elif ht_at_stop_a * ht_at_stop_b < 0:
        # yes, there was a crossing somewhere in the interval
        # set the bracket using start_t
        a, b = t_prm_a, t_prm_b
        if prev_t is not None:  
            # if there's a previous sample, see if the crossing can be 
            # more tightly bracketed.
            t_prm_c, ht_at_stop_c = prev_t
            if ht_at_stop_c * ht_at_stop_b < 0:
                # set the smallest bracket using prev_t
                pt_a = prev_t
                start_t = prev_t
                a, b = t_prm_c, t_prm_b

    else:  # we haven't found a zero crossing yet
        # refine the interval by finding the effective "edge" of the beam
        t_prm_edge_b, ht_at_stop_edg_b = find_edge(eval_param, 
                                                   t_prm_b, 
                                                   t_prm_b+del_t, *args, 
                                                   max_iter=6)
        logger.debug(f"  edge_b found at at t_prm={t_prm_edge_b:10.5f},  "
                     f"{ht_at_stop_edg_b=:7.3f}")
        if ht_at_stop_edg_b * ht_at_stop_b < 0:
            # found an interval containing a crossover point
            start_t = t_prm_b, ht_at_stop_b
            end_t = t_prm_edge_b, ht_at_stop_edg_b
            a, b = t_prm_b, t_prm_edge_b
        else:
            # find the other effective "edge" of the beam
            t_prm_edge_a, ht_at_stop_edg_a = find_edge(
                eval_param, t_prm_a, t_prm_a-del_t, 
                *args, max_iter=6)
            logger.debug(f"  edge_a found at at t_prm={t_prm_edge_a:10.5f},  "
                         f"{ht_at_stop_edg_a=:7.3f}")
            if ht_at_stop_edg_a * ht_at_stop_a < 0:
                # found an interval containing a crossover point
                start_t = t_prm_a, ht_at_stop_a
                end_t = t_prm_edge_a, ht_at_stop_edg_a
                a, b = t_prm_a, t_prm_edge_a
            else:
                # there is no ray that passes thru the center of the stop 
                # surface.
                logger.warning(f"chief ray trace failed at field "
                               f"{fld.xv:6.1f}, {fld.yv:6.1f}")
                t_prm_cntr = t_prm_edge_a + (t_prm_edge_b - t_prm_edge_a)/2
                final_coord, rr = fct(t_prm_cntr, *args)
                ht_at_stop = final_coord[mc.y]
                logger.debug(f"  fld: {fld.yv:3.1f}:   {t_prm_edge_a=:8.4f}  "
                    f"{t_prm_edge_b=:8.4f}  {t_prm_cntr=:8.4f}  "
                    f"{ht_at_stop=:10.2e}")
                # aim at the middle of the beam, the ray traced in rr
                t_targ_0.t_prm = t_prm_cntr
                return t_targ_0, rr

    # compute the straightline crossing pt given the interval
    if is_fuzzy_zero(end_t[1] - start_t[1]):
        t_estimate = start_t[0]
    else:
        t_estimate = start_t[0] - ((end_t[0] - start_t[0])/
                                   (end_t[1] - start_t[1]))*start_t[1]

    logger.debug(f" trials: {trial},   {successes=}")
    logger.debug(f" t_prm:      start_t={a:10.5f} end_t={b:10.5f}  "
                 f"t_estimate={t_estimate:10.5f}")
    logger.debug(f" ht_at_stop: start_t={start_t[1]:10.5f} "
                 f"end_t={end_t[1]:10.5f}")

    try:
        t_prm, rr, results = find_t_prm_on_interval(opm, stop_idx, a, b, 
                                                    t_estimate, fld, wvl,
                                                    fct_plus_args)
    except (IndexError, ValueError):
        return None, rr

    final_coord = rr.pkg.ray[stop_idx][mc.p]
    ht_at_stop = final_coord[mc.y]
    t_targ_0.t_prm = t_prm

    return t_targ_0, rr


def find_edge(f, a, b, *args, max_iter=3):
    """ use binary search to find the edge of the fct's range. """
    # print(f"  {a=:10.5f},  {b=:10.5f}")
    fa = f(a, *args)
    fb = f(b, *args)
    for i in range(max_iter):
        c = a + (b - a)/2
        fc = f(c, *args)
        if fc is None:
            b = c
            fb = fc
        else:
            a = c
            fa = fc
    if fb is None:
        return a, fa
    else:
        return b, fb


def find_t_prm_on_interval(opt_model, stop_idx, start_t, end_t, t_estimate, 
                           fld, wvl, fct_plus_args, **kwargs):
    """ iterates a ray to [0, 0] on interface stop_ifc, returning aim info
    
    This function finds the entrance pupil location, t_prm, inside a range of pupil locations. The rays in the interval must be trace without throwing TraceError exceptions (ignoring aperture clipping).

    Args:

        opt_model:  input OpticalModel
        stop_idx:   index of the aperture stop interface
        start_t:    lower bound of the t_prm interval to be searched
        end_t:      upper bound of the t_prm interval to be searched
        t_estimate: estimate of pupil location. this estimate must support 
                    a raytrace up to stop_ifc
        fld:        field point
        wvl:        wavelength of raytrace (nm)

    Returns z distance from 1st interface to the entrance pupil.

    If stop_ifc is None, i.e. a floating stop surface, returns paraxial 
    entrance pupil.

    If the iteration fails, a TraceError will be raised
    """
    rr: RayResult = RayResult(None, None)
    fct_cache = {}
    def eval_param(t_prm, *args):
        nonlocal rr, t_target
        final_coord, rr = fct(t_prm, *args)
        ht_at_stop = final_coord[1] - t_target
        fct_cache[t_prm] = ht_at_stop, final_coord, rr
        logger.debug(f"  ray passed at t_prm={t_prm:10.5f},  "
                     f"{ht_at_stop=:9.3g}   (find_t_prm_on_interval)")
        return ht_at_stop

    fct, args = fct_plus_args

    fod = opt_model['analysis_results']['parax_data'].fod
    t_prm = t_estimate
    t_target = 0.  # chief ray -> center of stop surface
    results = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if stop_idx is not None:
            try:
                t_prm, results = brentq(eval_param, start_t, end_t, args=args, 
                                        xtol=1e-7, rtol=np.float64(5e-6),
                                        disp=False, full_output=True)
            except RuntimeError as rte:
                # print(rte)
                t_prm = results.root
            
            logger.debug(f'  {results.method} converged: '
                            f'{results.converged},  # fct evals='
                            f'{results.function_calls}  msg: "{results.flag}" '
                            f'{t_prm=:9.4f}')
            
            min_ht_at_stop = rr.pkg.ray[stop_idx][mc.p][mc.y]
            for t_p, (ht_at_stop, final_coord, rres) in fct_cache.items():
                if abs(ht_at_stop) < abs(min_ht_at_stop):
                    min_ht_at_stop = ht_at_stop
                    t_prm = t_p
                    rr = rres

            if abs(min_ht_at_stop - t_target) < 5e-6:
                results.converged = True

        else:  # floating stop surface - use entrance pupil for aiming
            t_prm = 0.

    logger.debug(f'  {results.method} converged: {results.converged},  '
                 f'# fct evals={results.function_calls}  msg: "{results.flag}"')
    
    return t_prm, rr, results


def find_t_prm_unbounded(opt_model, stop_idx, t_estimate, dir, 
                         fct_plus_args, **kwargs):
    """ iterates a ray to [0, 0] on interface stop_ifc, returning aim info
    
    This function finds the entrance pupil location, t_prm, inside a range of pupil locations. The rays in the interval must be trace without throwing TraceError exceptions (ignoring aperture clipping).

    Args:

        opt_model:  input OpticalModel
        stop_idx:   index of the aperture stop interface
        t_estimate: estimate of pupil location. this estimate must support 
                    a raytrace up to stop_ifc
        dir:        direction of search, +1 or -1
        fld:        field point
        wvl:        wavelength of raytrace (nm)

    Returns z distance from 1st interface to the entrance pupil.

    If stop_ifc is None, i.e. a floating stop surface, returns paraxial 
    entrance pupil.

    If the iteration fails, a TraceError will be raised
    """
    rr: RayResult = RayResult(None, None)
    fct_cache = {}
    def eval_param(t_prm, *args):
        nonlocal rr, t_target
        final_coord, rr = fct(t_prm, *args)
        ht_at_stop = final_coord[1] - t_target
        fct_cache[t_prm] = ht_at_stop, final_coord, rr
        logger.debug(f"  ray passed at t_prm={t_prm:10.5f},  "
                     f"{ht_at_stop=:9.3g}   (find_t_prm_unbounded)")
        return ht_at_stop

    fct, args = fct_plus_args

    fod = opt_model['analysis_results']['parax_data'].fod
    t_prm = t_estimate
    t_target = 0.  # chief ray -> center of stop surface
    results = None

    start_coords = np.array([0., 0.])

    logging.captureWarnings(True)
    try:
        # set `x1` so that search goes inward from the edge.
        # see case #2 of issue #225
        eps = 1e-4
        p1 = t_prm * (1 + dir * eps)
        t_prm, results = secant_brentq(eval_param, t_prm, x1=p1, args=args, 
                                       tol=1e-7, rtol=5e-6,
                                       disp=False, full_output=True)
    except RuntimeError as rte:
        # if we come here, set start_r to a RuntimeResults object
        print(f"rayiter.find_t_prm_unbounded {rte=}")
    except terr.TraceError as rt_err:
        logger.debug(f"  {type(rt_err).__name__}: surf={rt_err.surf}    ")

    min_ht_at_stop = rr.pkg.ray[stop_idx][mc.p][mc.y]
    for t_p, (ht_at_stop, final_coord, rres) in fct_cache.items():
        if abs(ht_at_stop) < abs(min_ht_at_stop):
            min_ht_at_stop = ht_at_stop
            t_prm = t_p
            rr = rres

    if abs(min_ht_at_stop - t_target) < 5e-6:
        results.converged = True

    logger.debug(f'  {results.method} converged: {results.converged},  '
                 f'# fct evals={results.function_calls}  msg: "{results.flag}"')
    
    return t_prm, rr, results


def find_z_enp(opt_model, stop_idx, z_enp_0, fld, wvl, **kwargs):
    """ iterates a ray to [0, 0] on interface stop_ifc, returning aim info
    
    Args:

        opt_model:  input OpticalModel
        stop_idx:   index of the aperture stop interface
        z_enp_0:    estimate of pupil location. this estimate must support 
                    a raytrace up to stop_ifc
        fld:        field point
        wvl:        wavelength of raytrace (nm)

    Returns z distance from 1st interface to the entrance pupil.

    If stop_ifc is None, i.e. a floating stop surface, returns paraxial 
    entrance pupil.

    If the iteration fails, a TraceError will be raised
    """
    rr = None
    def eval_z_enp(z_enp, *args):
        nonlocal rr
        y_target = args[-1]
        final_coord, rr = enp_z_coordinate(z_enp, *args[:-1])
        # print(f"{final_coord}")
        return final_coord[1] - y_target
        
    seq_model = opt_model['seq_model']
    osp = opt_model['optical_spec']

    fod = opt_model['analysis_results']['parax_data'].fod
    z_enp = z_enp_0
    obj_dist = fod.obj_dist

    pt0, dir0 = osp.obj_coords(fld)
    y_target = 0.  # chief ray -> center of stop surface
    results = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if stop_idx is not None:
            # do 1D iteration if field and target points are zero in x
            try:
                z_enp, results = secant_brentq(eval_z_enp, z_enp,
                                               args=(seq_model, stop_idx, dir0,
                                                     obj_dist, wvl, y_target),
                                               tol=1e-7, rtol=5e-6,
                                               disp=False, full_output=True)
            except RuntimeError as rte:
                # if we come here, start_y is a RuntimeResults object
                # print(rte)
                z_enp = results.root
            except terr.TraceError as ray_err:
                logger.debug(f"   trace error: {ray_err.surf}")
                z_enp = results.root
            start_coords = np.array([0., 0., z_enp])

        else:  # floating stop surface - use entrance pupil for aiming
            start_coords = np.array([0., 0., fod.enp_dist])
    return start_coords, rr, results
