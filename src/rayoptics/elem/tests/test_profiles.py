#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Oct 18 10:59:29 2017

@author: Mike
"""


import unittest
from pytest import approx
from rayoptics.elem.profiles import Spherical, Conic, EvenPolynomial, RadialPolynomial
from rayoptics.elem.surface import Surface
from rayoptics.elem.elements import Element
from rayoptics.optical.opticalmodel import OpticalModel
from rayoptics.raytr.opticalspec import PupilSpec, FieldSpec, WvlSpec
from rayoptics.raytr import trace
from rayoptics.util.misc_math import normalize
import numpy as np
import numpy.testing as npt
from math import sqrt


class SphericalProfileTestCase(unittest.TestCase):
    def setUp(self):
        self.dir0 = np.array([0., 0., 1.])
        self.p0 = np.array([0., 0., -1.])
        self.p1 = np.array([0., 1., -1.])
        self.eps = 1.0e-12
        self.z_dir = 1.0

    def test_normalize(self):
        v0 = normalize(np.array([0., 0., 0.]))
        npt.assert_array_equal(v0, np.array([0., 0., 0.]))

        v1 = normalize(np.array([1., 1., 1.]))
        sqrRt3 = sqrt(3)/3
        npt.assert_allclose(v1, np.array([sqrRt3, sqrRt3, sqrRt3]),
                            rtol=1e-14)

    def test_planar_sphere(self):
        s1 = Spherical(c=0.0)
        p_truth = 1.0, np.array([0., 0., 0.])

        # test for p0 ray, (0, 0, 0), (0, 0, 1)
        p0s1 = s1.intersect(self.p0, self.dir0, self.eps, self.z_dir)
        assert (p0s1[0], p0s1[1].all()) == (p_truth[0], p_truth[1].all())

        # test for p1 ray, (0, 1, 0), (0, 0, 1)
        p1s1 = s1.intersect(self.p1, self.dir0, self.eps, self.z_dir)
        assert ((p1s1[0], p1s1[1].all()) ==
                (p_truth[0], np.array([0., 1., 0.]).all()))

    def test_convex_sphere(self):
        r2 = 10
        c2 = 1/r2
        s2 = Spherical(c=c2)

        # test for p0 ray, (0, 0, 0), (0, 0, 1)
        p0_truth = 1.0, np.array([0., 0., 0.])

        p0s2_dir = s2.intersect(self.p0, self.dir0, self.eps, self.z_dir)
        p0s2_tnp = s2.intersect_tangent_plane(self.p0, self.dir0,
                                              self.eps, self.z_dir)
        assert ((p0s2_dir[0], p0s2_dir[1].all()) ==
                (p0s2_tnp[0], p0s2_tnp[1].all()))

        p0s2 = p0s2_dir
        assert ((p0s2[0], p0s2[1].all()) == (p0_truth[0], p0_truth[1].all()))

        # A spherical EvenPolynomial will use iteration to find the
        #  intersection. Use this case to further check results
        sa2 = EvenPolynomial(c=c2)
        p0sa2 = sa2.intersect(self.p0, self.dir0, self.eps, self.z_dir)
        assert ((p0sa2[0], p0sa2[1].all()) ==
                (p0_truth[0], p0_truth[1].all()))

        assert (p0s2_dir[0], p0s2_dir[1].all()) == (p0sa2[0], p0sa2[1].all())

        # test for p1 ray, (0, 1, 0), (0, 0, 1)
        sag2 = r2 - sqrt(r2*r2 - 1.0)
        p1_truth = 1+sag2, np.array([0., 1., sag2])

        p1s2_dir = s2.intersect(self.p1, self.dir0, self.eps, self.z_dir)
        p1s2_tnp = s2.intersect_tangent_plane(self.p1, self.dir0,
                                              self.eps, self.z_dir)
        assert ((p1s2_dir[0], p1s2_dir[1].all()) ==
                (p1s2_tnp[0], p1s2_tnp[1].all()))

        p1s2 = p1s2_dir
        assert ((p1s2[0], p1s2[1].all()) ==
                (p1_truth[0], p1_truth[1].all()))

        dir_p1s2 = s2.normal(p1s2[1])
        dir_p1s2_truth = -normalize(p1_truth[1] - np.array([0, 0, r2]))
        assert dir_p1s2.all() == dir_p1s2_truth.all()

    def test_concave_sphere(self):
        r3 = 10
        s3 = Spherical(r=-r3)

        # test for p0 ray, (0, 0, 0), (0, 0, 1)
        p0_truth = 1.0, np.array([0., 0., 0.])

        p0s3_dir = s3.intersect(self.p0, self.dir0, self.eps, self.z_dir)
        p0s3_tnp = s3.intersect_tangent_plane(self.p0, self.dir0,
                                              self.eps, self.z_dir)
        assert ((p0s3_dir[0], p0s3_dir[1].all()) ==
                (p0s3_tnp[0], p0s3_tnp[1].all()))

        p0s3 = p0s3_dir
        assert ((p0s3[0], p0s3[1].all()) == (p0_truth[0], p0_truth[1].all()))

        # test for p1 ray, (0, 1, 0), (0, 0, 1)
        sag3 = r3 - sqrt(r3*r3 - 1.0)
        p1_truth = 1-sag3, np.array([0., 1., -sag3])

        p1s3_tnp = s3.intersect_tangent_plane(self.p1, self.dir0,
                                              self.eps, self.z_dir)
        p1s3_dir = s3.intersect(self.p1, self.dir0, self.eps, self.z_dir)
        assert ((p1s3_dir[0], p1s3_dir[1].all()) ==
                (p1s3_tnp[0], p1s3_tnp[1].all()))

        p1s3 = p1s3_dir
        assert p1s3[0] == approx(p1_truth[0], rel=1e-14, abs=1e-14)
        assert p1s3[1].all() == p1_truth[1].all()

        dir_p1s3 = s3.normal(p1s3[1])
        dir_p1s3_truth = normalize(p1_truth[1] - np.array([0, 0, -r3]))
        assert dir_p1s3.all() == dir_p1s3_truth.all()

    def test_dbgauss_s1(self):
        r1 = 56.20238
        c1 = 1/r1
        y0 = 25.0
        s1 = Spherical(c=c1)
        p1 = np.array([0., y0, 0.])
        sag1 = r1 - sqrt(r1*r1 - y0*y0)

        # test for p0 ray, (0, 0, 0), (0, 0, 1)
        p0_truth = 1.0, np.array([0., 0., 0.])

        p0s1 = s1.intersect(self.p0, self.dir0, self.eps, self.z_dir)
        assert ((p0s1[0], p0s1[1].all()) ==
                (p0_truth[0], p0_truth[1].all()))
        self.assertEqual(p0s1[0], 1.0)
        npt.assert_allclose(p0s1[1], np.array([0., 0., 0.]),
                            rtol=1e-14, atol=1e-14)

        # test for p1 ray, (0, 1, 0), (0, 0, 1)
        p1_truth = 5.866433424372758, np.array([0., y0, sag1])
        p1s1 = s1.intersect(p1, self.dir0, self.eps, self.z_dir)
        assert p1s1[0] == approx(p1_truth[0], rel=1e-14, abs=1e-14)
        npt.assert_allclose(p1s1[1], p1_truth[1], rtol=1e-14)

        dir_p1s1 = s1.normal(p1s1[1])
        dir_p1s1_truth = -normalize(p1_truth[1] - np.array([0, 0, r1]))
        assert dir_p1s1.all() == dir_p1s1_truth.all()
        npt.assert_allclose(dir_p1s1, dir_p1s1_truth, rtol=1e-14)


class FirstOrderAsphereTestCase(unittest.TestCase):
    def test_profile_and_phase_power(self):
        from types import SimpleNamespace
        from rayoptics.oprops.doe import DiffractiveElement, radial_phase_fct
        from rayoptics.optical import model_constants as mc

        phase = DiffractiveElement(coefficients=[0.001, 0.02], order=2,
                                   phase_fct=radial_phase_fct)
        profile = EvenPolynomial(c=0.02, coefs=[0.002])
        s = Surface(profile=profile, delta_n=0.5, phase_element=phase)
        assert s.profile_cv == approx(0.02)
        assert s.paraxial_cv == approx(0.016)
        assert s.optical_power == approx(0.008)
        assert profile.profile_cv() == approx(0.024)
        path = [(s, None, None, 1.5, 1)]
        design = OpticalModel()['parax_model']
        system = design.seq_path_to_paraxial_lens(path)
        assert system[0][mc.pwr] == approx(0.008)
        s.set_optical_power(0.01, 1.0, 1.5)
        assert s.optical_power == approx(0.01)
        assert profile.get_by_order(2) == approx(0.002)
        assert phase.coefficients == [0.001, 0.02]

        # A phase plate still has power when the index step is zero.
        plate = Surface(profile=Spherical(), delta_n=0., phase_element=phase)
        y = 1.e-5
        direction, _ = phase.phase(np.array([0., y, 0.]),
                                   np.array([0., 0., 1.]),
                                   np.array([0., 0., 1.]),
                                   (1, phase.ref_wl, 1., 1., 'transmit'))
        assert plate.optical_power == approx(-direction[1]/y)
        plate.profile.cv = 0.015
        gap = SimpleNamespace(thi=2.0)
        path = [(plate, gap, None, 1.0, 1)]
        design.sys = design.seq_path_to_paraxial_lens(path)
        design.seq_model = SimpleNamespace(path=lambda: iter(path))
        design.ax = [[1., 0.]]
        design.paraxial_lens_to_seq_model()
        assert plate.profile.cv == approx(0.015)
        phase.order = -1
        assert plate.optical_power == approx(0.002)
        phase.coefficients = []
        assert plate.optical_power == 0.

    def test_curvature_and_power(self):
        for profile_type in (EvenPolynomial, RadialPolynomial):
            for a2 in (-2.0, -0.002, 0.0, 0.002, 2.0):
                with self.subTest(profile=profile_type.__name__, a2=a2):
                    coefs = [a2, 0.03] if profile_type is EvenPolynomial else [0., a2, 0.03]
                    profile = profile_type(c=0.02, coefs=coefs)
                    surface = Surface(profile=profile, delta_n=0.5)
                    effective_cv = 0.02 + 2*a2
                    assert surface.profile_cv == approx(0.02)
                    assert surface.paraxial_cv == approx(effective_cv)
                    assert surface.optical_power == approx(0.5*effective_cv)
                    surface.set_optical_power(0.03, 1.0, 1.5)
                    assert surface.optical_power == approx(0.03)
                    assert profile.cv == approx(0.06 - 2*a2)
                    assert profile.get_by_order(2) == approx(a2)
                    profile.set_by_order(2, a2 + 0.001)
                    assert surface.paraxial_cv == approx(profile.cv + 2*(a2 + 0.001))

        for profile in (Spherical(c=0.02), Conic(c=0.02),
                        EvenPolynomial(c=0.02, coefs=[]),
                        RadialPolynomial(c=0.02, coefs=[0.0])):
            surface = Surface(profile=profile, delta_n=0.5)
            assert surface.paraxial_cv == approx(0.02)
            assert surface.optical_power == approx(0.01)

        radial = RadialPolynomial(c=0.02, coefs=[0.01, 0.002])
        assert Surface(profile=radial).paraxial_cv == approx(0.02)
        zero_delta = Surface(profile=EvenPolynomial(c=0.02, coefs=[0.002]))
        zero_delta.optical_power = 0.03
        assert zero_delta.profile.cv == 0.0

    def test_first_order_and_near_axis_ray(self):
        for profile_type in (EvenPolynomial, RadialPolynomial):
            for a2 in (-0.002, 0.0, 0.002):
                with self.subTest(profile=profile_type.__name__, a2=a2):
                    opm = OpticalModel()
                    sm, osp = opm['seq_model'], opm['optical_spec']
                    osp['pupil'] = PupilSpec(osp, key=['object', 'epd'], value=1.0)
                    osp['fov'] = FieldSpec(osp, key=['object', 'angle'], value=1.0, flds=[0., 1.])
                    osp['wvls'] = WvlSpec([(550.0, 1.0)], ref_wl=0)
                    opm.radius_mode = True
                    sm.gaps[0].thi = 10.0
                    sm.add_surface([50.0, 2.0, 1.5])
                    sm.set_stop()
                    coefs = [a2] if profile_type is EvenPolynomial else [0., a2]
                    sm.ifcs[1].profile = profile_type(r=50.0, coefs=coefs)
                    sm.add_surface([0.0, 50.0])
                    opm.update_model()

                    parax = opm['analysis_results']['parax_data']
                    expected_efl = 1/(0.5*(0.02 + 2*a2))
                    assert parax.fod.efl == approx(expected_efl)
                    assert parax.fod.bfl == approx(expected_efl - 2/1.5)
                    y, u, incidence = parax.ax_ray[1]
                    assert incidence == approx(u + y*(0.02 + 2*a2))
                    element = Element(sg_def=(sm.ifcs[1], sm.ifcs[2], sm.gaps[1]))
                    assert element.get_power() == approx(1/expected_efl)
                    ray, _, _ = trace.trace(sm, np.array([0., 0.01, 0.]),
                                            np.array([0., 0., 1.]), 550.0)
                    assert -0.01/ray[2][1][1] == approx(expected_efl, rel=2e-6)
                    assert element.get_bending() == approx(1.0)
                    element.set_bending(-1.0)
                    assert element.get_bending() == approx(-1.0)
                    assert element.get_power() == approx(1/expected_efl)
                    assert sm.ifcs[1].profile.get_by_order(2) == approx(a2)


if __name__ == '__main__':
    unittest.main(verbosity=3)
