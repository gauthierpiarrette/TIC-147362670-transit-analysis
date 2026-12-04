"""Numerical checks of the new timing workflow, not scientific validation."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("emcee")
ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("timing147", ROOT/"scripts/tic147362670_timing_refit.py")
timing = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(timing)


def test_utc_round_trip_for_this_target():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    for bjd in (2461401.61, 2461438.63, 2461531.16):
        t = timing.utc_from_bjd(bjd)
        coord = SkyCoord(timing.RA*u.deg, timing.DEC*u.deg)
        reconstructed = (t.tdb+t.light_travel_time(coord, kind="barycentric", ephemeris="builtin")).jd
        assert abs(reconstructed-bjd)*86400 < .002


def test_segment_bootstrap_cannot_mix_across_gaps():
    times = np.r_[np.arange(12), np.arange(20, 33)]/1440
    values = np.r_[np.arange(12), 100+np.arange(13)].astype(float)
    for seed in range(10):
        result = timing.block_resample(times, values, 5, np.random.default_rng(seed))
        assert np.all(result[:12] < 100)
        assert np.all(result[12:] >= 100)
        assert len(result) == len(values)


def test_joint_samples_keep_period_epoch_covariance():
    from types import SimpleNamespace
    data = SimpleNamespace(pivot=157, reference=timing.T00+157*timing.P0)
    period_offsets = np.linspace(-10, 10, 1001)
    draws = np.column_stack([np.zeros(1001), period_offsets, np.full(1001, 3.6), np.full(1001, .2)])
    eph = timing.C.ephemeris_samples(data, draws)
    assert np.ptp(eph[:, 0]+157*eph[:, 1]) < 1e-10
    assert np.ptp(eph[:, 0]+237*eph[:, 1]) > .01


def test_injected_timing_at_actual_cadences():
    if not (timing.OUT/"photometry/sector110.csv").exists():
        pytest.skip("Run the extraction first")
    data = timing.TimingData()
    truth = np.array([8., 1.1, 3.6, .18])
    data.error[:] = 1e-5
    rng = np.random.default_rng(814)
    data.set_y(1+1e-4*data.x-.001*data.shape(truth)+rng.normal(0, data.error[data.event_id]))
    fit = timing.optimize(data, multistart=True)
    np.testing.assert_allclose(fit.x[:2], truth[:2], atol=.12, rtol=0)


def test_partial_events_are_not_silently_discarded():
    if not (timing.OUT/"photometry/sector110.csv").exists():
        pytest.skip("Run the extraction first")
    all_events = timing.TimingData()
    two_sides = timing.TimingData(both_sides=True)
    keys = lambda data: {(e["sector"], e["epoch"]) for e in data.events}
    assert keys(two_sides).issubset(keys(all_events))
    for event in all_events.events:
        assert event["core"] >= 2
        assert event["baseline_left"]+event["baseline_right"] >= 6
