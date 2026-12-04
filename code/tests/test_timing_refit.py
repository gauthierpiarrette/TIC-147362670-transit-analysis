"""Numerical checks of the offline timing model, not scientific validation."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

pytest.importorskip("emcee")

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/tic116156680_timing_refit.py"
SPEC = importlib.util.spec_from_file_location("timing_refit", SCRIPT)
timing = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(timing)


def test_exposure_integration_against_numerical_quadrature():
    duration, fraction, exposure = 2.2 / 24, .17, 30 / 1440
    ingress = duration * fraction

    def instantaneous(t):
        return max(0., min(1., (.5 * duration - abs(t)) / ingress))

    for t in np.linspace(-.065, .065, 13):
        left, right = t - exposure / 2, t + exposure / 2
        breaks = [x for x in [-duration / 2, -duration / 2 + ingress,
                              duration / 2 - ingress, duration / 2] if left < x < right]
        expected = quad(instantaneous, left, right, points=breaks, epsabs=1e-13)[0] / exposure
        actual = timing.integrated_trapezoid(t, duration, fraction, exposure)
        np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=0)


def test_known_timing_recovered_at_actual_exposures_and_gaps():
    if not (timing.DATA / "TIC116156680_s002_aperture.csv").exists():
        pytest.skip("Archived custom-aperture data are not present in this checkout")
    data = timing.TimingData()
    truth = np.array([7., 1.8, 2.2, .15])
    # High-S/N injection checks the time/period units and epoch indexing over
    # the entire real baseline. It does not establish coverage for the star.
    data.error[:] = 3e-5
    rng = np.random.default_rng(814)
    data.set_y(1 + 2e-4 * data.x - .003 * data.shape(truth)
               + rng.normal(0, data.error[data.event_id]))
    fit = timing.optimize(data, multistart=True)
    assert fit.success
    np.testing.assert_allclose(fit.x[:2], truth[:2], atol=.15, rtol=0)


def test_geocentric_utc_inverts_barycentric_time():
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    import astropy.units as u

    bjd = 2461380.1845048517
    iso = timing.utc_from_bjd(bjd)
    t = Time(iso, scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit=u.m))
    c = SkyCoord(7.611867 * u.deg, -37.3374517 * u.deg)
    reconstructed = (t.tdb + t.light_travel_time(c, kind="barycentric", ephemeris="builtin")).jd
    assert abs(reconstructed - bjd) * 86400 < .002


def test_predictions_retain_correlated_epoch_period(tmp_path):
    from types import SimpleNamespace
    from unittest.mock import patch

    # Deliberately anticorrelated samples focus the uncertainty at a future
    # epoch. Adding independent epoch/period errors would miss this cancellation.
    data = SimpleNamespace(pivot=103, reference=timing.T00 + 103 * timing.P0)
    offsets = np.linspace(-12., 12., 1001)
    samples = np.column_stack([np.zeros(len(offsets)), offsets,
                               np.full(len(offsets), 2.2), np.full(len(offsets), .15)])
    with patch.object(timing, "utc_from_bjd", return_value="test"):
        rows = timing.predictions(data, samples, {}, [], tmp_path)
    first = rows[0]
    assert first["epoch"] == 103
    assert abs(first["midpoint_planning_hi_bjd_tdb"] - first["midpoint_planning_lo_bjd_tdb"]) < 1e-8
    assert rows[-1]["early_minutes"] > first["early_minutes"]
