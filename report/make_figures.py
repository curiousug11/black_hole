#!/usr/bin/env python3
"""Regenerate every figure of the report as a print-quality vector PDF.

The plotting code is the same as for the PNGs in ``figures/`` (the functions in
scripts/run_analysis.py and scripts/compare_observations.py).  This script
only changes how they are styled and saved:

* Latin Modern text and Computer Modern math, to match the report;
* a white background and vector PDF output;
* no in-figure title when the figure has a single titled panel (the LaTeX
  caption carries that information), and no figure-level super-titles;
* a smaller canvas, so that text is legible at the printed width.

Run from the repository root:

    python report/make_figures.py            # all figures -> report/figures/*.pdf
    python report/make_figures.py fig1 obs3  # only those whose name starts so
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import logging

import matplotlib

matplotlib.use("Agg")
logging.getLogger("fontTools").setLevel(logging.ERROR)   # quiet font-subsetting notices
from matplotlib import font_manager  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "report" / "figures"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

import run_analysis as ra  # noqa: E402  (sets the base rcParams)
import compare_observations as co  # noqa: E402

plt = ra.plt

# ---------------------------------------------------------------------------
# Print style
# ---------------------------------------------------------------------------
for font in Path("/usr/share/texmf/fonts/opentype/public/lm").glob("lmroman10-*.otf"):
    font_manager.fontManager.addfont(str(font))

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Latin Modern Roman", "CMU Serif", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "cm",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "axes.edgecolor": "#333333",
    "xtick.color": "#333333",
    "ytick.color": "#333333",
    "grid.color": "#e6e6e6",
    "axes.unicode_minus": False,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.03,
})
ra.SURFACE = "white"          # marker edges are drawn in the surface color
ra.INK_2 = "#444444"

# name -> canvas width in inches.  The report includes single panels at about
# 0.8 textwidth and multi-panel figures at full textwidth (6.4 in), so text
# prints at roughly 0.7-0.85 of its nominal size.
CANVAS = {
    "fig1_temperature_profiles": 6.0,
    "fig2_spectra_stellar_vs_smbh": 6.6,
    "fig3_vary_mass": 6.6,
    "fig4_vary_accretion_rate": 8.8,
    "fig5_scaling_relations": 9.6,
    "fig6_observed_flux": 8.8,
    "fig7_convergence": 5.2,
    "fig8_ring_decomposition": 6.0,
    "fig9_agnpy_crosscheck": 8.8,
    "obs1_composite_quasar": 6.6,
    "obs2_quasar_slopes": 9.6,
    "obs3_lmcx3_spectrum": 6.0,
    "obs4_lmcx3_population": 8.8,
}

_savefig = Figure.savefig


def paper_savefig(fig, fname, *args, **kwargs):
    name = Path(fname).stem
    if name not in CANVAS:
        return _savefig(fig, fname, *args, **kwargs)
    if fig._suptitle is not None:
        fig._suptitle.remove()
        fig._suptitle = None
    titled = [ax for ax in fig.axes
              if ax.get_title(loc="left") or ax.get_title(loc="center")]
    if len(titled) == 1:                  # a lone title duplicates the caption
        for loc in ("left", "center", "right"):
            titled[0].set_title("", loc=loc)
    w, h = fig.get_size_inches()
    scale = CANVAS[name] / w
    fig.set_size_inches(w * scale, h * scale)
    if len(fig.axes) > 1 and name != "obs3_lmcx3_spectrum":
        fig.tight_layout()
    _savefig(fig, OUT / f"{name}.pdf")
    print(f"  {name}.pdf")


def main():
    OUT.mkdir(exist_ok=True)
    wanted = sys.argv[1:]
    Figure.savefig = paper_savefig
    ra.FIG_DIR = co.FIG_DIR = OUT
    co.RES_DIR = Path(tempfile.mkdtemp())          # leave results/ untouched

    def want(prefix):
        return not wanted or any(prefix.startswith(w) for w in wanted)

    model_figs = {
        "fig1": ra.fig_temperature_profiles, "fig2": ra.fig_spectra_comparison,
        "fig3": ra.fig_vary_mass, "fig4": ra.fig_vary_accretion_rate,
        "fig5": ra.fig_scalings, "fig6": ra.fig_observed_flux,
        "fig7": ra.fig_convergence, "fig8": ra.fig_ring_decomposition,
        "fig9": ra.fig_agnpy_crosscheck,
    }
    for key, func in model_figs.items():
        if want(key):
            func()
    if want("obs1") or want("obs2"):
        import pandas as pd
        shen = pd.read_csv(co.DATA / "shen2011_dr7_quasars.csv.gz", comment="#")
        if want("obs1"):
            co.composite_comparison(shen)
        if want("obs2"):
            co.quasar_slope_comparison(shen)
    if want("obs3") or want("obs4"):
        co.lmcx3_comparison()
    Figure.savefig = _savefig


if __name__ == "__main__":
    main()
