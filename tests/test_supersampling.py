import numpy as np
import pytest
from batman import TransitModel, TransitParams


@pytest.fixture
def hot_jupiter():
    params = TransitParams()
    params.t0 = 0.0
    params.per = 3.0
    params.rp = 0.1
    params.a = 8.0
    params.inc = np.degrees(np.arccos(0.5 / 8.0))  # b = 0.5
    params.ecc = 0.0
    params.w = 90.0
    params.u = [0.4, 0.2]
    params.limb_dark = "quadratic"
    return params


def exposure_average(params, t, exp_time, n=1001):
    """Brute-force exposure average of the instantaneous model."""
    offsets = exp_time * ((np.arange(n) + 0.5) / n - 0.5)
    t_fine = (t.reshape(-1, 1) + offsets).flatten()
    m = TransitModel(params, t_fine)
    return np.mean(m.light_curve(params).reshape(-1, n), axis=1)


def test_supersample_offsets_are_subinterval_midpoints(hot_jupiter):
    t = np.array([0.0, 1.0])
    m = TransitModel(hot_jupiter, t, supersample_factor=4, exp_time=0.4)
    expected = np.array([-0.15, -0.05, 0.05, 0.15, 0.85, 0.95, 1.05, 1.15])
    np.testing.assert_allclose(m.t_supersample, expected, rtol=0, atol=1e-14)


def test_supersampled_light_curve_matches_exposure_average(hot_jupiter):
    exp_time = 29.4 / 1440.0  # long cadence, in days
    t = np.linspace(-0.12, 0.12, 241)
    reference = exposure_average(hot_jupiter, t, exp_time)
    for factor, tol_ppm in [(3, 150.0), (7, 30.0), (15, 6.0)]:
        m = TransitModel(hot_jupiter, t, supersample_factor=factor, exp_time=exp_time)
        err_ppm = 1e6 * np.max(np.abs(m.light_curve(hot_jupiter) - reference))
        assert err_ppm < tol_ppm, (factor, err_ppm)
