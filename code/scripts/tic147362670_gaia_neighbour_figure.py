"""Figure: Gaia DR4 G-band epochs of the 27.1" neighbour of TIC 147362670 around the predicted transits (2 December 2026).

Same data and normalisation as scripts/tic147362670_gaia_robustness.py (epoch photometry read into memory from ESA
DataLink; flux divided by the weighted mean of epochs more than 1 T14 from the median ephemeris; errors scaled up so that
those epochs have reduced chi-square 1). Left: all epochs folded on the transit period. Right: the epochs within 6 h of
a predicted mid-transit; those inside the transit window at the median ephemeris are in blue (two of them overlap at
-0.8 h). The dashed line is the flux the star would have if it caused the dip with the minimum eclipse depth (1.34% in
G). No new analysis.

Output: reports/tic147362670/fig3_gaia_neighbour.png.
Run from the project root: .venv/bin/python scripts/tic147362670_gaia_neighbour_figure.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import gaia_dr4_epoch_checks as E  # noqa: E402
import tic147362670_gaia_robustness as R  # noqa: E402

OUT = ROOT / "reports/tic147362670/fig3_gaia_neighbour.png"


def main():
    fp = json.loads((ROOT / "results/converged_bright_cloud/seed7/TIC147362670.json").read_text())["fit_prior"]
    P0, T00 = fp["period"]["median"], fp["t0"]["median"]
    phot = E.datalink([R.NB], "EPOCH_PHOTOMETRY", tries=6)
    g, t, fn, en, scale = R.photometry(phot, P0, T00)
    dt = E.dt_from_transit(t, P0, T00) * 24.0
    key = np.abs(dt) < 0.5 * R.T14 * 24.0        # inside the transit window at the median ephemeris
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9), gridspec_kw=dict(width_ratios=[1.3, 1]))
    ph = ((t - T00) / P0 + 0.5) % 1.0 - 0.5
    ax[0].errorbar(ph, fn, en, fmt=".", ms=3, lw=0.5, color="0.45", alpha=0.8)
    ax[0].axvspan(-0.5 * R.T14 / P0, 0.5 * R.T14 / P0, color="#f2d7d5", zorder=0)
    ax[0].axhline(1 - R.D_G, color="#c0392b", ls="--", lw=0.9)
    ax[0].set_xlabel("orbital phase (transit at 0)", fontsize=9)
    ax[0].set_ylabel("relative G-band flux", fontsize=9)
    ax[0].set_title(f"(a) All {len(t)} Gaia DR4 epochs of the 27.1\" neighbour (G = 13.8)", fontsize=9, loc="left")
    near = np.abs(dt) < 6
    ax[1].errorbar(dt[near & ~key], fn[near & ~key], en[near & ~key], fmt="o", ms=4, lw=0.8, color="0.45")
    ax[1].errorbar(dt[key], fn[key], en[key], fmt="o", ms=5, lw=1.0, color="#1f5fa8",
                   label=f"{int(key.sum())} epochs inside the transit window")
    pair = key & (np.abs(dt + 0.8) < 0.05)
    if pair.sum() == 2:
        ax[1].annotate("two epochs", xy=(dt[pair].mean(), fn[pair].mean()), xytext=(-0.3, 1.0075), fontsize=7,
                       color="#1f5fa8", arrowprops=dict(arrowstyle="->", color="#1f5fa8", lw=0.7))
    ax[1].axvspan(-0.5 * R.T14 * 24, 0.5 * R.T14 * 24, color="#f2d7d5", zorder=0, label="predicted transit (T14)")
    ax[1].axhline(1 - R.D_G, color="#c0392b", ls="--", lw=0.9, label="if it caused the dip (1.34% in G)")
    ax[1].axhline(1.0, color="k", lw=0.5)
    ax[1].set_xlabel("hours from predicted mid-transit (median ephemeris)", fontsize=9)
    ax[1].set_title("(b) Epochs within 6 h of a predicted transit", fontsize=9, loc="left")
    ax[1].legend(fontsize=7, frameon=True, framealpha=0.9, loc="lower right")
    for a in ax:
        a.set_ylim(0.975, 1.012)
        a.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(OUT, dpi=160)
    print("wrote", OUT.relative_to(ROOT), "| epochs", len(t), "| error scale", round(scale, 2), "| within 6 h", int(near.sum()))


if __name__ == "__main__":
    main()
