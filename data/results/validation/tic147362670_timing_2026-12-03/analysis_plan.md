# TIC 147362670 joint timing update

Recorded on 3 December 2026 before running this timing fit. The candidate and
earlier results have already been inspected. This is an exploratory refinement,
not a blind recovery, new planet validation or new physical-radius measurement.

Use the six available sectors 6, 7, 33, 87, 109 and 110. Do not access sector 111
or change the frozen prediction file. Extract calibrated TESScut images with the
existing fixed 1.8-pixel aperture and median sky beyond 3.5 pixels, retaining
QUALITY=0 finite frames. Use original timestamps and exposure durations, without
consecutive-frame binning. Save the extraction and source hashes.

Fit local windows within 3.5 original durations of predicted transits. Require
at least two frames in the predicted central 0.7-duration interval, six baseline
frames outside one duration, and twelve frames overall. Retain one-sided and
partial events that meet these coverage rules, and report them. Do not select by
depth or delete shallow events. Estimate each event's noise from the larger of
out-of-transit linear-fit scatter and robust point-to-point scatter.

The model is an exposure-integrated trapezoid with a common constant period,
epoch, duration and ingress fraction. Marginalize an independent linear baseline
and signed depth for each event, using the existing tested timing implementation.
Flat bounds: pivot-time offset ±90 minutes, period offset ±30 seconds, duration
1–7 hours, ingress fraction 0.01–0.4999. There is no stellar-density prior.

Use two independent 24-walker MCMC ensembles, initially 12,000 steps each,
discarding the first half. Retain the joint samples. Require at least 50 estimated
autocorrelation times after burn-in and seed medians agreeing within 0.2 pooled
standard deviations. If these fail, extend the run, rather than claim precision.
Inspect boundary occupancy and whether the timing posterior is multimodal.

Test correlated residuals with 200 moving-block bootstrap refits each at 30 and
90 minutes. Resample circular blocks within continuous event segments, never
joining a gap in a sampled block. Record failures and require at least 90%
successful fits. These are sensitivity estimates, not calibrated coverage.

Check deterministic shifts with 1.5- and 2.2-pixel apertures, a shorter
2.5-duration local window, requiring baseline on both sides, the original
physical transit shape with timing free, and leave-one-sector-out fits.
Retain all sectors in the primary fit. Do not adopt whichever variant gives the
narrowest error. An adverse sensitivity result is a finding to report.

Forecast using the joint samples, preserving covariance. For practical planning,
take the union of nominal 95% posterior and residual-bootstrap event windows and
expand it by the largest midpoint shift in the named sensitivity fits. This is
an uncertainty envelope with uncalibrated coverage, conditional on a constant
period and the modeled signal. Add 30 minutes of baseline at each end for site
visibility, with target altitude >30° and Sun altitude <−12°. Convert BJD_TDB to
geocentric UTC iteratively. Do not mistake UTC for barycentric time.

Only update the report package after checking numerical recovery, UTC
round-trip, covariance propagation, sampler diagnostics, sensitivity results and
the rendered PDF. Preserve old outputs and record replaced planning files. If
the timing is unstable, retain that limitation rather than publish precise
windows. Earlier Gaia and held-out-sector tests keep their original ephemerides
and must be labeled as historical tests if new timing is added.
