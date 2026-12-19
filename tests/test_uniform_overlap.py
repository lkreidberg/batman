"""Regression cases for uniform stellar and planetary disks."""
import numpy as np
import pytest
import batman
from batman import _uniform_ld, _eclipse


def test_uniform_radius_is_not_rounded(default_params):
    p = default_params
    p.limb_dark, p.u, p.inc = "uniform", [], 90.0
    model = batman.TransitModel(p, np.array([p.t0]))
    for radius in [0.4991, 0.4995, 0.5, 0.5005, 0.5009, -0.5009]:
        p.rp = radius
        expected = 1.0 - np.sign(radius) * radius**2
        np.testing.assert_allclose(model.light_curve(p), expected, atol=1e-14, rtol=0)


@pytest.mark.parametrize("p", [0.001, 0.1, 0.4995, 0.5009, 1.0, 1.2, 2.0])
def test_contact_limits(p):
    inner, outer = abs(1 - p), 1 + p
    d = np.array([0.0, inner, np.nextafter(inner, np.inf),
                  np.nextafter(outer, 0.0), outer, 10.0])
    a = min(1.0, p*p)
    # Differences within one ulp of contact are below the absolute tolerance.
    blocked = np.array([a, a, a, 0.0, 0.0, 0.0])
    np.testing.assert_allclose(_uniform_ld._uniform_ld(d, p, 1),
                               1.0 - blocked, rtol=0, atol=1e-13)
    np.testing.assert_allclose(_eclipse._eclipse(d, p, 0.1, 1),
                               1.0 + 0.1 * (1.0 - blocked / (p*p)),
                               rtol=0, atol=1e-13)


@pytest.mark.parametrize("p,d,primary,secondary", [
    (0.4995, 0.7, 0.7947968239047011, 1.017754320448457),
    (0.5005, 1.1, 0.9181109738238609, 1.0673098026145127),
    (0.001, 1.0, 0.9999995001061033, 1.0500106103298048),
    (1.2, 0.3, 0.038520162309445695, 1.0332305668270447),
])
def test_partial_disk_overlap(p, d, primary, secondary):
    # Independent integral of 2 min(sqrt(1-x^2), sqrt(p^2-(x-d)^2))
    # over [max(-1,d-p), min(1,d+p)] at 80 decimal digits.
    x = np.array([d])
    np.testing.assert_allclose(_uniform_ld._uniform_ld(x, p, 1), primary,
                               rtol=0, atol=1e-13)
    np.testing.assert_allclose(_eclipse._eclipse(x, p, 0.1, 1), secondary,
                               rtol=0, atol=1e-13)


def test_secondary_larger_planet(default_params):
    p = default_params
    p.rp, p.fp, p.inc, p.t_secondary = 2.0, 0.1, 90.0, 0.5
    p.limb_dark, p.u = "uniform", []
    model = batman.TransitModel(p, np.array([0.5]), transittype="secondary")
    np.testing.assert_allclose(model.light_curve(p), 1.075, atol=1e-14, rtol=0)


def test_zero_radius_limit():
    d = np.array([0., 0.5, 1., 2.])
    np.testing.assert_array_equal(_uniform_ld._uniform_ld(d, 0., 1), np.ones(4))
    np.testing.assert_array_equal(_eclipse._eclipse(d, 0., 0.1, 1), [1., 1., 1.1, 1.1])


def test_equal_disks_near_conjunction():
    # The visible fraction is 2*d/pi + O(d**3). Even when d*d
    # underflows, a representable crescent must survive.
    d = np.array([np.nextafter(0., 1.), 1e-300, 1e-200, 1e-170, 1e-30])
    np.testing.assert_allclose(_uniform_ld._uniform_ld(d, 1., 1),
                               (2./np.pi)*d, rtol=2e-15, atol=0.)
    np.testing.assert_allclose(_eclipse._eclipse(d, 1., 0.1, 1), 1., atol=1e-15, rtol=0)


def test_equal_disks_partial():
    # Each sector subtends 120 degrees at d = 1.
    visible = 1./3. + np.sqrt(3.)/(2.*np.pi)
    d = np.array([1.])
    np.testing.assert_allclose(_uniform_ld._uniform_ld(d, 1., 1),
                               visible, rtol=0, atol=1e-15)
    np.testing.assert_allclose(_eclipse._eclipse(d, 1., 0.1, 1),
                               1. + 0.1*visible, rtol=0, atol=1e-15)


@pytest.mark.parametrize("p,expected", [
    (np.nextafter(1., 0.), 2.7044934338437323e-16),
    (np.nextafter(1., 2.), 9.680947691868391e-17),
])
def test_thin_crescent(p, expected):
    # Cartesian disk integral at 110 decimal digits.
    d = np.array([2.*abs(1. - p)])
    np.testing.assert_allclose(_uniform_ld._uniform_ld(d, p, 1),
                               expected, rtol=1e-13, atol=0.)


def test_visibility_across_half_separation():
    d = np.array([np.nextafter(0.5, 0.), 0.5, np.nextafter(0.5, 1.)])
    np.testing.assert_allclose(_uniform_ld._uniform_ld(d, 0.5009, 1),
                               0.7491154095491974, rtol=0, atol=1e-14)
    np.testing.assert_allclose(_eclipse._eclipse(d, 0.5009, 0.1, 1),
                               1.0000064645264388, rtol=0, atol=1e-14)


def test_tiny_planet_at_limb():
    # At d = 1 the visible fraction tends to 1/2 from above as p -> 0.
    d = np.array([np.nextafter(1., 0.), 1., np.nextafter(1., 2.)])
    np.testing.assert_allclose(_eclipse._eclipse(d, 1.e-17, 0.1, 1),
                               [1., 1.05, 1.1], rtol=0, atol=1e-15)


def test_secondary_exposure(default_params):
    p = default_params
    p.rp, p.a, p.fp, p.inc, p.t_secondary = 0.5009, 2.5, 0.1, 90., 0.5
    p.limb_dark, p.u = "uniform", []
    # Circular orbit, three nodes at d = 0.75, 0, 0.75.
    model = batman.TransitModel(p, np.array([0.5]), transittype="secondary",
                                supersample_factor=3, exp_time=np.arcsin(0.3)/np.pi)
    expected = (2.*1.0239079050381026 + 1.)/3.
    np.testing.assert_allclose(model.light_curve(p), expected, rtol=0, atol=1e-14)


@pytest.mark.parametrize("p", [0., 0.5009, 1., 2.])
def test_nan_separation(p):
    d = np.array([np.nan])
    assert np.isnan(_uniform_ld._uniform_ld(d, p, 1)[0])
    assert np.isnan(_eclipse._eclipse(d, p, 0.1, 1)[0])


def test_nan_radius():
    d = np.array([0., 0.5, 2.])
    assert np.isnan(_uniform_ld._uniform_ld(d, np.nan, 1)).all()
    assert np.isnan(_eclipse._eclipse(d, np.nan, 0.1, 1)).all()


def test_uniform_slope_and_exact_exterior():
    h = 1e-6
    x = np.array([0.])
    left, right = [_uniform_ld._uniform_ld(x, p, 1)[0] for p in (0.5-h, 0.5+h)]
    assert abs((right-left)/(2*h) + 1.) < 1e-7
    for p in (0.001, 0.4991, 0.5009, 1., 2., 6.):
        d = np.array([1.+p, np.nextafter(1.+p, np.inf), 100.])
        np.testing.assert_array_equal(_uniform_ld._uniform_ld(d, p, 1), 1.)
        np.testing.assert_array_equal(_eclipse._eclipse(d, p, 0.001, 1), 1.001)


@pytest.mark.parametrize("p,expected", [
    (np.nextafter(1., 2.), 4.409653098315878e-40),
    (1.2, 2.149833592167028e-25),
    (1.5, 1.2161295291551522e-24),
    (2., 2.8085308441087197e-24),
    (6., 1.7403829098468686e-23),
])
def test_first_light_after_totality(p, expected):
    # The first representable separation past internal contact.
    d = np.array([np.nextafter(p - 1., np.inf)])
    np.testing.assert_allclose(_uniform_ld._uniform_ld(d, p, 1),
                               expected, rtol=1e-13, atol=0.)


def test_nearly_equal_concentric_disks():
    p = 1. - 2.**-28
    d = np.array([0., 1. - p, np.nextafter(1. - p, np.inf)])
    np.testing.assert_allclose(_uniform_ld._uniform_ld(d, p, 1),
                               2.**-27 - 2.**-56, rtol=1e-13, atol=0.)
