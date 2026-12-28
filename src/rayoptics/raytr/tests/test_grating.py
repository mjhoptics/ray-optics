#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Tests of ray tracing at diffraction gratings"""

import numpy as np
import numpy.testing as npt
import pytest

from rayoptics.environment import OpticalModel, WvlSpec
from rayoptics.oprops.doe import DiffractionGrating
from rayoptics.raytr import trace


def concave_grating(order):
    """A concave reflection grating with the object at its center of curvature."""
    opm = OpticalModel()
    sm = opm['seq_model']
    opm['optical_spec']['wvls'] = WvlSpec([(550.0, 1.0)], ref_wl=0)
    opm.radius_mode = True
    sm.do_apertures = False
    sm.gaps[0].thi = 100.0
    sm.add_surface([-100.0, -100.0, 'REFL'])
    sm.ifcs[1].phase_element = DiffractionGrating(
        grating_lpmm=100, order=order, interact_mode='reflect')
    sm.update_model()
    return sm


@pytest.mark.parametrize('order', [0, 1])
def test_normal_incidence(order):
    """Every ray meets the grating head-on; rounding must not stop any (#244)."""
    sm = concave_grating(order)
    for y in np.linspace(-0.1, 0.1, 201):
        dir0 = np.array([0.03, y, np.sqrt(1 - 0.03**2 - y**2)])
        ray, op, wvl = trace.trace(sm, np.zeros(3), dir0, 550.0)
        assert np.isfinite(op)
        if order == 0:
            # it goes back the way it came
            npt.assert_allclose(ray[1][1], -dir0, atol=1e-12)
