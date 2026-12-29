import numpy as np
import pytest
from batman import TransitModel, TransitParams


def eclipse_params():
    params = TransitParams()
    params.t0 = 0.0
    params.t_secondary = 1.5
    params.per = 3.0
    params.rp = 0.1
    params.a = 8.0
    params.inc = 87.0
    params.ecc = 0.0
    params.w = 90.0
    params.u = []
    params.limb_dark = "uniform"
    params.fp = 1.0e-3
    return params


@pytest.fixture
def eclipse_time():
    return np.linspace(1.2, 1.8, 6001)


def eclipse_center(t, flux):
    depth = flux.max() - flux
    sel = depth > 0.5 * depth.max()
    return np.sum(t[sel] * depth[sel]) / np.sum(depth[sel])


@pytest.mark.parametrize(
    "initial, changes",
    [
        ({}, {"ecc": 0.05, "w": 60.0}),
        ({"ecc": 0.05}, {"w": 60.0}),
        ({"ecc": 0.05, "w": 60.0}, {"per": 3.1}),
    ],
)
def test_orbit_change_at_fixed_t_secondary(eclipse_time, initial, changes):
    params = eclipse_params()
    for name, value in initial.items():
        setattr(params, name, value)
    m = TransitModel(params, eclipse_time, transittype="secondary")
    m.light_curve(params)
    for name, value in changes.items():
        setattr(params, name, value)
    flux = m.light_curve(params)

    fresh_params = eclipse_params()
    for name, value in {**initial, **changes}.items():
        setattr(fresh_params, name, value)
    fresh = TransitModel(fresh_params, eclipse_time, transittype="secondary")
    np.testing.assert_allclose(flux, fresh.light_curve(fresh_params), rtol=0, atol=1e-12)
    assert m.get_t_secondary(params) == pytest.approx(1.5, abs=1e-10)
    assert abs(eclipse_center(eclipse_time, flux) - 1.5) < 1.0 / 1440.0


def test_explicit_t0_is_kept_when_orbit_changes(eclipse_time):
    # setting params.t0 directly after initialization still places the eclipse
    # relative to t0, as before
    params = eclipse_params()
    m = TransitModel(params, eclipse_time, transittype="secondary")
    params.t0 = 0.01
    params.ecc = 0.05
    params.w = 60.0
    flux = m.light_curve(params)
    assert params.t0 == 0.01

    fresh_params = eclipse_params()
    fresh_params.ecc = 0.05
    fresh_params.w = 60.0
    fresh_params.t0 = 0.01
    fresh_params.t_secondary = m.get_t_secondary(fresh_params)
    fresh = TransitModel(fresh_params, eclipse_time, transittype="secondary")
    np.testing.assert_allclose(flux, fresh.light_curve(fresh_params), rtol=0, atol=1e-12)
