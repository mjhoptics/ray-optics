#!/usr/bin/env python3
# -*- coding: utf-8 -*-
""" tests for first order calculations """

import pytest

from opticalglass.opticalmedium import ConstantIndex
from rayoptics.environment import (FieldSpec, OpticalModel, PupilSpec,
                                   WvlSpec)
from rayoptics.parax.firstorder import compute_first_order


WVL = 550.0


def object_in_glass(n):
    """ The object is in glass with a flat end, the stop is 10 behind it. """
    opm = OpticalModel()
    sm, osp = opm['seq_model'], opm['optical_spec']
    osp['pupil'] = PupilSpec(osp, key=['object', 'epd'], value=1.0)
    osp['fov'] = FieldSpec(osp, key=['object', 'height'], value=1.0,
                           flds=[0., 1.])
    osp['wvls'] = WvlSpec([(WVL, 1.0)], ref_wl=0)
    opm.radius_mode = True
    sm.do_apertures = False
    sm.gaps[0].thi = 30.0
    sm.gaps[0].medium = ConstantIndex(n, 'glass')
    sm.add_surface([0., 10.0])
    sm.add_surface([0., 20.0])
    sm.set_stop()
    opm.update_model()
    return opm


@pytest.mark.parametrize('n', [1.0, 1.5, 2.0])
def test_enp_dist_object_in_glass(n):
    opm = object_in_glass(n)
    fod = opm['analysis_results']['parax_data'].fod
    # seen from the glass, the stop is at n times its distance in air
    assert fod.enp_dist == pytest.approx(10.0*n)
    # the chief ray goes through the center of that pupil
    pr_ray = opm['analysis_results']['parax_data'].pr_ray
    assert pr_ray[0][0] + pr_ray[0][1]*(30.0 + fod.enp_dist) == \
        pytest.approx(0.0)


@pytest.mark.parametrize('n', [1.0, 1.5, 2.0])
@pytest.mark.parametrize('from_parax_model', [False, True])
def test_floating_stop_keeps_enp_dist(n, from_parax_model):
    """ Without a stop surface, the pupil comes from the previous results. """
    opm = object_in_glass(n)
    src_model = opm['parax_model'] if from_parax_model else None
    fod = compute_first_order(opm, None, WVL, src_model=src_model).fod
    assert fod.enp_dist == pytest.approx(10.0*n)
