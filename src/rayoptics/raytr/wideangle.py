#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright © 2024 Michael J. Hayford
""" Wide angle raytrace and ray aiming

This package was developed to ray trace fisheye, i.e. very wide field, lenses. 
These lenses have significant pupil spherical aberration. In order to trace 
highly oblique field angles, one must locate the actual entrance pupil location 
for a field angle. The function find_real_enp implements the search by 
parameterizing the z offset from the 1st interface along the object space 
optical axis. For extreme field angles, the rays that successfully reach the 
stop surface are far from the z offset for the paraxial entrance pupil. 

The function z_enp_coordinate is used to evaluate where the chief ray hits the 
stop surface. This function is evaluated at regular intervals, spaced between 
the z distance of the paraxial entrance pupil and the first surface vertex (i.
e. z_enp = 0). When the range of z values is identified that pass rays through 
the complete system, find_z_enp is called to find the exact conjugate point to 
the center of the stop surface.

The entrance pupil for the wide angle package is taken as normal to the chief 
ray at that field angle. The set_vignetting function using bisection works well 
with this definition.

.. Created on Mon Oct 14 11:17 2024

.. codeauthor: Michael J. Hayford
"""
import warnings
import logging

import math
import numpy as np
from scipy.optimize import newton, brentq

import rayoptics.raytr.raytrace as rt
from rayoptics.raytr import trace
from rayoptics.raytr import rayiter
from rayoptics.raytr import RayResult, RayPkg
from rayoptics.raytr.traceerror import TraceError, TraceMissedSurfaceError
from rayoptics.util.misc_math import normalize, rot_v1_into_v2, is_fuzzy_zero
import rayoptics.optical.model_constants as mc

logger = logging.getLogger(__name__)


def enp_z_coordinate(z_enp, *args):
    """ Trace a ray thru the center of the entrance pupil at z_enp. 
    
    Args:

        z_enp:      The z distance from the 1st interface of the 
                    entrance pupil for the field angle dir0
        seq_model:  The sequential model
        stop_idx:   index of the aperture stop interface
        dir0:       direction cosine vector in object space
        obj_dist:   object distance to first interface
        wvl:        wavelength of raytrace (nm)

    """
    seq_model, stop_idx, dir0, obj_dist, wvl = args
    obj2enp_dist = (obj_dist + z_enp)
    pt1 = np.array([0., 0., obj2enp_dist])
    rot_mat = rot_v1_into_v2(np.array([0., 0., 1.]), dir0)
    pt0 = np.matmul(rot_mat, -pt1) + pt1

    try:
        ray_pkg = RayPkg(*rt.trace(seq_model, pt0, dir0, wvl, 
                                   intersect_obj=False))

    except TraceError as ray_error:
        # print(f'  ray_error: "{type(ray_error).__name__}", '
        #              f'{ray_error.surf=}')
        logger.debug(f'   ray_error: "{type(ray_error).__name__}", '
                     f'{ray_error.surf=}')
        ray_pkg = RayPkg(*ray_error.ray_pkg)
        rr = RayResult(ray_pkg, ray_error)
        final_coord = np.array([0., 0., 0.])

    else:
        rr = RayResult(ray_pkg, None)
        final_coord = ray_pkg.ray[stop_idx][mc.p]

    return final_coord, rr


def find_real_z_enp(opt_model, stop_idx, fld, wvl):
    """ Locate the z center of the real pupil for `fld`
    """
    # if vselector == 'rev1':
    #     return find_real_enp_rev1(opm, stop_idx, fld, wvl)

    seq_model = opt_model['seq_model']
    osp = opt_model['optical_spec']
    fod = opt_model['analysis_results']['parax_data'].fod

    pt0, d0 = osp.obj_coords(fld)
    t_targ = fld.aim_info
    if t_targ is None:
        t_targ = rayiter.AimInfo(np.array([0., 0., fod.enp_dist]))

    t_targ.xyz_selector = 2
    del_t = -fod.enp_dist/16
    eval_pkg = (rayiter.enp_z_coordinate, 
                (seq_model, stop_idx, d0, fod.obj_dist, wvl), 
                (t_targ, del_t)
                )

    aim_info, rr = rayiter.find_real_enp(opt_model, stop_idx, fld, wvl, 
                                         eval_pkg, check_direction=True)
    return aim_info, rr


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
                z_enp, results = newton(eval_z_enp, z_enp,
                                        args=(seq_model, stop_idx, dir0,
                                              obj_dist, wvl, y_target),
                                        rtol=1e-7,
                                        disp=False, full_output=True)
            except RuntimeError as rte:
                # if we come here, start_y is a RuntimeResults object
                # print(rte)
                z_enp = results.root
            except TraceError as ray_err:
                logger.debug(f"   trace error: {ray_err.surf}")
                z_enp = results.root
            start_coords = np.array([0., 0., z_enp])

        else:  # floating stop surface - use entrance pupil for aiming
            start_coords = np.array([0., 0., fod.enp_dist])
    return start_coords, rr, results


def eval_real_image_ht(opt_model, fld, wvl):
    """Trace reverse ray from image point to get object space inputs. 
    
    This function traces the chief ray for `fld` and `wvl` through the center of the stop surface, starting from the specified real image height.

    This is the implementation of :meth:`~.raytr.opticalspec.FieldSpec.obj_coords` for ('image', 'real height'). It returns the starting ray in object space and the z entrance pupil distance wrt the first interface.
    """
    sm = opt_model['seq_model']
    osp = opt_model['optical_spec']
    fov = osp['fov']
    fod = opt_model['analysis_results']['parax_data'].fod

    not_wa = not fov.is_wide_angle
    stop_idx = 1 if sm.stop_surface is None else sm.stop_surface
    ifcx = len(sm.ifcs) - stop_idx - 1
    rpath = sm.reverse_path(wl=wvl, start=len(sm.ifcs), stop=None, step=-1)
    rpath_list = list(rpath)
    eprad = fod.exp_radius
    obj2pup_dist = fod.exp_dist - fod.img_dist
    p_exp = np.array([0, 0, obj2pup_dist])
    xy_target = [0., 0.]

    p_i = np.array([fld.x, fld.y, 0])
    if fov.is_relative:
        p_i *= fov.value
    d_i = normalize(p_exp - p_i)
    start_coords, rrev_cr = trace.iterate_ray_raw(rpath_list, ifcx, xy_target, 
                                                  p_i, d_i, obj2pup_dist, 
                                                  eprad, wvl, not_wa)
    if rrev_cr is not None and rrev_cr.err is not None:
        # The reverse chief ray has an error: maybe the lens' image circle is not enough to cover the sensor.
        # Its partial ray is the REVERSE trace, which callers would take for a forward ray: report no ray data.
        err = rrev_cr.err
        err.ray_pkg = ([], 0.0, wvl)
        raise err
    p_k = rrev_cr.pkg.ray[-2][mc.p]
    d_k = rrev_cr.pkg.ray[-2][mc.d]
    d_o = -d_k
    if is_fuzzy_zero(abs(d_o[2]) - 1):
        z_enp = fod.enp_dist
    else:
        # z_dist is the distance from the pupil to 
        # the 1st surface intersection point.
        if is_fuzzy_zero(d_o[0]):
            z_dist = d_o[2]*p_k[1]/d_o[1]
        else:
            z_dist = d_o[2]*p_k[0]/d_o[0]

        # calculate the distance from the 1st surface tangent plane 
        # to the real entrance pupil.
        z_enp = p_k[2] - z_dist
        with np.printoptions(precision=5, floatmode='fixed', suppress=True):
            logger.debug(f"   {p_k=}, {d_o=}, {z_dist=:.4f}, {z_enp=:.4f}")

    p_o = rrev_cr.pkg.ray[-1][mc.p]
    if osp.conjugate_type('object') == 'infinite':
        obj2enp_dist = fod.obj_dist + z_enp
        enp_pt = np.array([0., 0., obj2enp_dist])
        p_o = enp_pt + obj2enp_dist * d_k

    return (p_o, d_o), z_enp

def eval_z_enp_curve(opm, printout=True):
    """ Evaluate the z_enp distance across the FOV and print results. """
    sm = opm['sm']
    osp = opm['osp']
    fov = osp['fov']
    save_is_relative = fov.is_relative
    fov.is_relative = True
    num_fields = 21
    flds = []
    z_enps = []
    obj_angs = []
    img_hts = []
    cwl = osp['wvls'].central_wvl
    if printout:
        print("frac fld     obj angle     img ht      z_enp")
    for i, fld_ht in enumerate(np.linspace(0, 1, num_fields)):
        fld = fov.new_field(y=fld_ht)
        if fov.key == ('image', 'real height'):
            (p0, d0), z_enp = eval_real_image_ht(opm, fld, cwl)
            img_ht = [fld.xv, fld.yv, 0.]
        elif fov.key == ('object', 'angle'):
            aim_info, cr_rr = find_real_z_enp(opm, sm.stop_surface, fld, cwl)
            z_enp = aim_info.z_enp
            cr_ray = cr_rr.pkg.ray
            d0 = cr_ray[0][mc.d]
            img_ht = cr_ray[-1][mc.p]
        ang_x = np.rad2deg(math.atan2(d0[0], d0[2]))
        ang_y = np.rad2deg(math.atan2(d0[1], d0[2]))
        if printout:
            print(f"{fld.yf:7.2f}     {ang_y:9.3f}     "
                f"{img_ht[1]:7.2f}    {z_enp:8.4f}")
        flds.append(fld)
        obj_angs.append(ang_y)
        img_hts.append(img_ht[1])
        z_enps.append(z_enp)

    fov.is_relative = save_is_relative
    return flds, obj_angs, img_hts, z_enps
