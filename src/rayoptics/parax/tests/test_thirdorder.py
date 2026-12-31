import pytest

from rayoptics.elem.profiles import Conic, EvenPolynomial, RadialPolynomial
from rayoptics.environment import (FieldSpec, OpticalModel, PupilSpec,
                                   WvlSpec)
from rayoptics.parax.thirdorder import (calc_4th_order_aspheric_term,
                                        compute_third_order)


@pytest.mark.parametrize('coefs', [
    None,
    [0.001],
    [0.0, 0.0, 0.0001],
    [0.0, 0.0, 0.0, 2e-6],
    [0.0, 0.0003, 0.0001, 2e-6, 3e-7],
])
@pytest.mark.parametrize('cc', [0.0, -0.7])
def test_radial_polynomial_aspheric_term(coefs, cc):
    radial = RadialPolynomial(r=50.0, cc=cc, coefs=coefs)
    a4 = coefs[3] if coefs is not None and len(coefs) > 3 else 0.0
    expected = cc*(1.0/50.0)**3/8.0 + a4
    assert calc_4th_order_aspheric_term(radial) == pytest.approx(expected)


def test_existing_aspheric_profiles():
    cv = 1.0/50.0
    assert calc_4th_order_aspheric_term(Conic(r=50.0, cc=-0.7)) == \
        pytest.approx(-0.7*cv**3/8.0)
    even = EvenPolynomial(r=50.0, cc=-0.7, coefs=[0.0, 2e-6])
    assert calc_4th_order_aspheric_term(even) == \
        pytest.approx(-0.7*cv**3/8.0 + 2e-6)


def third_order(profile):
    opm = OpticalModel()
    sm, osp = opm['seq_model'], opm['optical_spec']
    osp['pupil'] = PupilSpec(osp, key=['object', 'epd'], value=2.0)
    osp['fov'] = FieldSpec(osp, key=['object', 'angle'], value=5.0,
                           flds=[0., 5.])
    osp['wvls'] = WvlSpec([(550.0, 1.0)], ref_wl=0)
    opm.radius_mode = True
    sm.gaps[0].thi = 1e10
    sm.add_surface([50.0, 3.0, 1.5])
    sm.set_stop()
    sm.ifcs[1].profile = profile
    sm.add_surface([0.0, 98.0])
    opm.update_model()
    return compute_third_order(opm)


@pytest.mark.parametrize('a4', [0.0, 2e-6])
def test_radial_polynomial_third_order_matches_even_polynomial(a4):
    even = third_order(EvenPolynomial(r=50.0, cc=-0.7, coefs=[0.0, a4]))
    radial = third_order(RadialPolynomial(r=50.0, cc=-0.7,
                                          coefs=[0.0, 0.0, 0.0, a4]))
    for name in ['S-I', 'S-II', 'S-III', 'S-IV', 'S-V']:
        assert radial.loc['sum', name] == pytest.approx(even.loc['sum', name])
