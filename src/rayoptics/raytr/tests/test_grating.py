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


@pytest.mark.parametrize('mode', ['reflect', 'transmit'])
@pytest.mark.parametrize('order', [-1, 0, 1])
@pytest.mark.parametrize('normal', [
    (0.0, 0.0, 1.0),
    (0.0, 0.6, 0.8),
    (0.3, -0.4, 0.8660254037844386),
])
@pytest.mark.parametrize('grating_normal', [
    (0.0, 1.0, 0.0),
    (0.0, 3.0, 0.0),
    (1.0, 2.0, 0.0),
])
def test_ruled_grating_uses_projected_spacing(mode, order, normal, grating_normal):
    """Ruled grooves are equally spaced along the grating normal (#242)."""
    normal = np.array(normal) / np.linalg.norm(normal)
    g = np.array(grating_normal) / np.linalg.norm(grating_normal)
    n_in = 1.0
    n_out = 1.0 if mode == 'reflect' else 1.5
    in_dir = np.array([0.05, 0.1, 1.0])
    in_dir /= np.linalg.norm(in_dir)
    grating = DiffractionGrating(grating_lpmm=300, order=order,
                                 grating_normal=np.array(grating_normal),
                                 interact_mode=mode)
    out_dir, _ = grating.phase(np.zeros(3), in_dir, normal,
                               (1, 500.0, n_in, n_out, mode))
    sign = -1 if mode == 'reflect' else 1
    delta = n_out * out_dir - n_in * in_dir
    tangential = delta - np.dot(delta, normal) * normal
    gradient = g - np.dot(g, normal) * normal
    expected = -sign * (500e-6 * 300 * order) * gradient
    npt.assert_allclose(tangential, expected, atol=1e-12)
    npt.assert_allclose(np.linalg.norm(out_dir), 1.0, atol=1e-12)


def test_rowland_circle_grating():
    """A concave ruled grating focuses without coma on the Rowland circle (#242)."""
    radius = 1000.0
    angle = np.radians(20.0)
    opm = OpticalModel()
    sm = opm['seq_model']
    opm['optical_spec']['wvls'] = WvlSpec([(500.0, 1.0)], ref_wl=0)
    opm.radius_mode = True
    sm.do_apertures = False
    sm.gaps[0].thi = radius
    sm.add_surface([-radius, -radius, 'REFL'])
    sm.ifcs[1].phase_element = DiffractionGrating(
        grating_lpmm=600, order=1, interact_mode='reflect')
    sm.update_model()

    source = np.array([0.0, radius * np.cos(angle) * np.sin(angle),
                       radius * np.sin(angle) ** 2])

    def reflect(y):
        point = np.array([0.0, y, np.sqrt(radius**2 - y**2)])
        direction = (point - source) / np.linalg.norm(point - source)
        ray, _, _ = trace.trace(sm, source - direction * source[2] / direction[2],
                                direction, 500.0)
        return ray[1][0], ray[1][1]

    p, d = reflect(0.0)
    image = p + radius * np.sqrt(1 - d[1]**2) * d
    blur = []
    for y in (20.0, 40.0, 80.0):
        p, d = reflect(y)
        v = image - p
        blur.append(abs(v[1] * d[2] - v[2] * d[1]))
    assert blur[-1] < 0.05
    npt.assert_allclose(blur[1] / blur[0], 8.0, rtol=0.05)
    npt.assert_allclose(blur[2] / blur[1], 8.0, rtol=0.05)
