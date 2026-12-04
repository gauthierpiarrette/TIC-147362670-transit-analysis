"""Offline audit of the two bins behind the initial TIC 147362670 LEO failure.

This is a post hoc diagnostic audit, not a blind test or planet validation. It
preserves the original report/results and writes a separate evidence directory.
Only the downloaded cutouts and archived prepared inputs are read. No bespoke
glitch cut is used in the corrected mixed-data preparation.

Run with the project's environment for `prepare`, then the existing LEO
environment for `leo`. Both stages are single-process and offline.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def serial(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


def dataframe(lc):
    return pd.DataFrame(dict(t=lc.t, f=lc.f, e=lc.e, sector=lc.sector))


def beyond_ten_mad(frame):
    records = []
    for sector, rows in frame.groupby("sector"):
        med = np.median(rows.f)
        mad = 1.4826 * np.median(abs(rows.f - med))
        bad = rows.loc[abs(rows.f - med) > 10 * mad]
        records.append(dict(sector=int(sector), n=len(rows), std_ppm=np.std(rows.f)*1e6,
                            mad_ppm=mad*1e6, outliers=bad.to_dict("records")))
    return records


def prepare_stage(args):
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import shift
    from scipy.optimize import least_squares
    from newstars.lightcurve import prepare
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    meta = json.loads((args.inputs / "meta.json").read_text())
    archived = {name: pd.read_csv(args.inputs / name) for name in
                ("runA.csv", "runB_new.csv", "runB2_new.csv", "runC.csv")}
    protected = [ROOT / "src/newstars/lightcurve.py", ROOT / "scripts/tic147362670_leo_inputs.py",
                 ROOT / "scripts/tic147362670_requested_checks.py",
                 ROOT / "results/validation/tic147362670_leo_vetter_2026-12-02.json",
                 ROOT / "results/validation/tic147362670_leo_vetter_more_2026-12-02.json"]
    report_dir = ROOT / "reports/tic147362670"
    protected += [p for p in report_dir.iterdir() if p.is_file()]
    original_hashes = {str(p): sha(p) for p in protected}
    result = dict(tic=147362670, selection="Post hoc audit of a known failure; no blind-test claim.",
                  script_sha256=sha(__file__), input_hashes={str(p): sha(p) for p in args.inputs.glob("*.csv")},
                  protected_hashes=original_hashes, ephemeris=meta, sectors={}, checks={})
    seqs, fixed = [], []
    for sector in (109, 110):
        source = args.cutouts / f"sector{sector}.fits"
        with fits.open(source, memmap=False) as h:
            d = h[1].data
            t, image = np.array(d["TIME"]), np.array(d["FLUX"], float)
            q = np.array(d["QUALITY"])
            wcs = WCS(h[2].header)
            files = np.array(d["FFI_FILE"]).astype(str)
            hdr = {k: h[0].header.get(k) for k in ("SECTOR", "CAMERA", "CCD", "DATA_REL", "FFI_TYPE", "DATE")}
            cadence_column_unique = np.unique(d["CADENCENO"]).tolist()
        good = (q == 0) & np.isfinite(t) & np.isfinite(image).all((1, 2)) & (image.sum((1, 2)) != 0)
        xy = wcs.all_world2pix([[meta["ra"], meta["dec"]]], 0)[0]
        yy, xx = np.mgrid[:image.shape[1], :image.shape[2]]
        radius = np.hypot(xx-xy[0], yy-xy[1])
        sky = np.median(image[:, radius > 3.5], axis=1)
        flux = {r: (image[:, radius <= r] - sky[:, None]).sum(1) for r in (1.5, 1.8, 2.2)}
        gt = t[good]
        n = len(gt)
        raw = dict(sector=sector, t=gt, f=flux[1.8][good], fraw=flux[1.8][good],
                   fs=flux[1.5][good], fl=flux[2.2][good], x=np.zeros(n), y=np.zeros(n), q=np.zeros(n, int))
        cadence_dt = float(np.median(np.diff(gt)))
        time_cad = np.round((gt-gt[0])/cadence_dt).astype(np.int64)
        sector_out = dict(source_sha256=sha(source), header=hdr, total_frames=len(t), good_frames=n,
                          cadence_column_unique=cadence_column_unique, cadence_seconds=cadence_dt*86400,
                          target_xy=xy.tolist())
        for label, cad, saved in (("sequential", np.arange(n), "runB_new.csv"),
                                  ("time_based", time_cad, "runC.csv")):
            lc = prepare([dict(raw, cad=cad)], transit_mask=tuple(meta["mask"]))
            df = dataframe(lc)
            ref = archived[saved].loc[archived[saved].sector == sector].reset_index(drop=True)
            match = len(ref) == len(df) and np.allclose(df, ref, rtol=0, atol=1e-10)
            assert match, (sector, label, len(ref), len(df))
            result["checks"][f"s{sector}_{label}_reproduces_saved"] = bool(match)
            (seqs if label == "sequential" else fixed).append(df)
            sector_out[label] = beyond_ten_mad(df)[0]
            if sector == 110:
                # Trace each anomalous exposure into its bin before preparation.
                key = (cad-cad.min())//3
                anomaly = np.flatnonzero((gt > 4360.271) & (gt < 4360.278))
                records = []
                for k in np.unique(key[anomaly]):
                    ii = np.flatnonzero(key == k)
                    mt = float(gt[ii].mean())
                    records.append(dict(key=int(k), times=gt[ii].tolist(), mean_time=mt,
                                        relative_raw_flux=(raw["f"][ii]/np.median(raw["f"])).tolist(),
                                        survives_prepare=bool(np.any(abs(lc.t-mt) < 1e-8))))
                sector_out[label]["anomaly_bins"] = records
        result["sectors"][str(sector)] = sector_out
        if sector != 110:
            continue

        # Local image checks do not use the candidate ephemeris to select pixels.
        center = 4360.274
        baseline = good & (abs(t-center) > .02) & (abs(t-center) < .20)
        assert baseline.sum() > 30
        sub = image-sky[:, None, None]
        reference = np.median(sub[baseline], axis=0)
        norm = reference.max()
        core = np.zeros_like(reference, bool)
        core[2:-2, 2:-2] = True

        def registration(i, mask=core):
            def residual(par):
                dx, dy, amplitude, offset = par
                model = amplitude*shift(reference, (dy, dx), order=1, mode="constant", cval=0) + offset
                return (model[mask]-sub[i][mask])/norm
            fit = least_squares(residual, [0, 0, 1, 0],
                                bounds=([-3, -3, .2, -500], [3, 3, 2, 500]))
            # Compare a fixed-position, brightness-only model on identical pixels.
            design = np.column_stack([reference[mask], np.ones(mask.sum())])
            amplitude, offset = np.linalg.lstsq(design, sub[i][mask], rcond=None)[0]
            fixed_residual = (design @ [amplitude, offset] - sub[i][mask])/norm
            return dict(dx_pixels=float(fit.x[0]), dy_pixels=float(fit.x[1]),
                        amplitude=float(fit.x[2]), rms_relative_peak=float(np.std(fit.fun)),
                        fixed_position_rms_relative_peak=float(np.std(fixed_residual)),
                        fit_hits_bound=bool(np.any(fit.active_mask != 0)))

        local = np.flatnonzero(abs(t-center) < .035)
        frames = []
        for i in local:
            if not np.isfinite(sub[i]).all():
                continue
            r = dict(row=int(i), time=float(t[i]), quality=int(q[i]), ffi_file=files[i],
                     sky=float(sky[i]), relative_aperture_flux=float(flux[1.8][i]/np.median(flux[1.8][baseline])),
                     registration=registration(i))
            r["aperture_growth"] = {str(rad): float(sub[i][radius <= rad].sum()/reference[radius <= rad].sum())
                                    for rad in (1.5, 1.8, 2.2, 3., 4., 5.)}
            if 4360.271 < t[i] < 4360.278:
                r["target_only_registration"] = registration(i, core & (radius < 4.5))
                r["off_target_registration"] = registration(i, core & (radius > 4.5))
            frames.append(r)
        result["local_frames"] = frames
        result["registration_caveat"] = (
            "Approximate translation of the local reference image, no calibrated astrometric errors; "
            "smearing/edge losses are not modeled. Off-target fits are not reliable when they hit bounds "
            "and are not used to quantify a field-wide shift. These fits are image-quality diagnostics, "
            "not a localization test of the 9.25-day signal.")
        small = abs(t-center) < .25
        np.savez_compressed(out / "sector110_local_images.npz", t=t[small], flux=image[small], quality=q[small],
                            ffi_file=files[small], reference=reference, target_xy=xy)
        chosen_times = [4360.26084,4360.26547,4360.27241,4360.27473,4360.27704,4360.27936]
        fig, axs = plt.subplots(2, 3, figsize=(11, 7))
        for ax, when in zip(axs.ravel(), chosen_times):
            i = int(np.argmin(abs(t-when)))
            ax.imshow(np.arcsinh(sub[i]/300), origin="lower", vmin=0,
                      vmax=np.arcsinh(reference.max()/300), cmap="viridis")
            ax.add_patch(plt.Circle(xy, 1.8, color="red", fill=False))
            ax.set_title(f"BTJD {t[i]:.6f}; quality {q[i]}")
        fig.suptitle("Sector 110: the target moves relative to its fixed 1.8-pixel aperture", fontsize=12)
        fig.tight_layout()
        fig.savefig(out / "sector110_frame_audit.png", dpi=140)
        plt.close(fig)

    b, b2 = archived["runB_new.csv"], archived["runB2_new.csv"]
    removed = b.loc[~b.t.isin(b2.t)]
    remaining = b.loc[b.t.isin(b2.t)].reset_index(drop=True)
    assert remaining.equals(b2) and len(removed) == 2
    result["checks"]["B2_only_deletes_two_rows"] = True
    result["deleted_bins"] = removed.to_dict("records")
    result["deleted_bins_nearest_transit_distance_days"] = (
        abs((removed.t.to_numpy()-meta["t0"]+meta["period"]/2)%meta["period"]-meta["period"]/2)).tolist()
    result["ten_mad_scan_all_archived_inputs"] = {k: beyond_ten_mad(v) for k,v in archived.items()}
    result["corrected_mixed_recipe"] = "Archived original QLP plus freshly reproduced, time-cadence TESScut 109/110. Existing prepare() defaults and original transit mask. No extra glitch_rule()."
    a = archived["runA.csv"]
    for label, new in (("original_mixed", pd.concat(seqs)), ("corrected_mixed", pd.concat(fixed))):
        pd.concat([a, new]).sort_values("t").to_csv(out / f"{label}.csv", index=False)
    for name in ("runA.csv", "runB_new.csv", "runB2_new.csv", "runC.csv"):
        (out/name).write_bytes((args.inputs/name).read_bytes())
    assert all(sha(p) == expected for p, expected in original_hashes.items())
    result["checks"]["existing_report_and_analysis_files_unchanged"] = True
    (out / "audit.json").write_text(json.dumps(result, indent=2, default=serial)+"\n")
    print(json.dumps({"checks": result["checks"], "deleted_bins": result["deleted_bins"],
                      "anomaly_frames": [x for x in result["local_frames"] if 4360.271<x["time"]<4360.278]}, indent=2))


def leo_stage(args):
    import importlib.metadata
    import contextlib
    import io
    from leo_vetter.main import TCELightCurve
    from leo_vetter import thresholds as th
    import leo_vetter.main
    audit = json.loads((args.out/"audit.json").read_text())
    prior = json.loads((ROOT/"results/validation/tic147362670_leo_vetter_2026-12-02.json").read_text())
    meta, star = audit["ephemeris"], prior["star"]
    result = dict(version=importlib.metadata.version("leo-vetter"),
                  script_sha256=sha(__file__),
                  package_main_sha256=sha(leo_vetter.main.__file__), runs={})
    for label in ("original_mixed", "corrected_mixed"):
        d = pd.read_csv(args.out/f"{label}.csv")
        tlc = TCELightCurve(147362670, d.t.to_numpy(), d.f.to_numpy(), d.f.to_numpy(), d.e.to_numpy(),
                           meta["period"], meta["t0"], meta["duration_hours"]/24)
        with contextlib.redirect_stdout(io.StringIO()):
            tlc.compute_flux_metrics(star, verbose=False)
        metrics = {k: (None if isinstance(v, (float, np.floating)) and not np.isfinite(v) else v)
                   for k,v in tlc.metrics.items()}
        fa = bool(th.check_thresholds(tlc.metrics, "FA"))
        fp = bool(th.check_thresholds(tlc.metrics, "FP"))
        result["runs"][label] = dict(input_sha256=sha(args.out/f"{label}.csv"), n_points=len(d),
                                    metrics=metrics, failed_FA=fa, failed_FP=fp, passes=not(fa or fp))
        result["runs"][label]["transit_epochs"] = tlc.tran_epochs.tolist()
        print(label, {k: metrics[k] for k in ("N_transit", "MES", "CHI", "sig_w", "sig_r")}, "passes",not(fa or fp), flush=True)
    for key in ("MES", "CHI", "N_transit"):
        assert np.isclose(result["runs"]["original_mixed"]["metrics"][key], prior["runs"]["B"]["metrics"][key], rtol=1e-7, atol=1e-8), key
    result["original_run_reproduced"] = True
    (args.out/"leo_recheck.json").write_text(json.dumps(result, indent=2, default=serial)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "leo"])
    parser.add_argument("--cutouts", type=Path)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    (prepare_stage if args.stage == "prepare" else leo_stage)(args)


if __name__ == "__main__":
    main()
