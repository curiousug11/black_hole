#!/usr/bin/env python3
"""Regenerate the figures as vector PDFs for the report or for the slides.

The plotting code is the same as for the PNGs in ``figures/`` (the functions in
scripts/run_analysis.py and scripts/compare_observations.py).  This script
only changes how they are styled and saved:

* fonts that match the target document (Latin Modern Roman for the report,
  Latin Modern Sans for the slides; Computer Modern math in both);
* a white background and vector PDF output;
* no in-figure title when the figure has a single titled panel (the caption
  or slide title carries that information), and no figure-level super-titles;
* a canvas sized for the target, so that text is legible at the final size.

Run from the repository root:

    python report/make_figures.py                  # report/figures/*.pdf
    python report/make_figures.py --style slides   # presentation/figures/*.pdf
    python report/make_figures.py fig1 obs3        # only names starting so
"""

from __future__ import annotations

import argparse
import logging
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
logging.getLogger("fontTools").setLevel(logging.ERROR)   # quiet font-subsetting notices
from matplotlib import font_manager  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.transforms import Bbox  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

import run_analysis as ra  # noqa: E402  (sets the base rcParams)
import compare_observations as co  # noqa: E402

plt = ra.plt

for font in Path("/usr/share/texmf/fonts/opentype/public/lm").glob("lm*10-*.otf"):
    font_manager.fontManager.addfont(str(font))

COMMON = {
    "mathtext.fontset": "cm",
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
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
}

# Canvas widths in inches.
#  report: single panels are included at about 0.8 textwidth and multi-panel
#          figures at full textwidth (6.5 in), so text prints at 0.7-0.85 of
#          its nominal size.
#  slides: a 16:9 slide has 5.5 in of text width and about 2.7 in of height
#          under the title.  Canvases are close to the displayed size, so
#          labels come out at 7-8 pt on the slide.
STYLES = {
    "report": dict(
        out=ROOT / "report" / "figures",
        rc={"font.family": "serif",
            "font.serif": ["Latin Modern Roman", "CMU Serif", "STIXGeneral", "DejaVu Serif"]},
        canvas={
            "fig1_temperature_profiles": 6.0, "fig2_spectra_stellar_vs_smbh": 6.6,
            "fig3_vary_mass": 6.6, "fig4_vary_accretion_rate": 8.8,
            "fig5_scaling_relations": 9.6, "fig6_observed_flux": 8.8,
            "fig7_convergence": 5.2, "fig8_ring_decomposition": 6.0,
            "fig9_agnpy_crosscheck": 8.8, "obs1_composite_quasar": 6.6,
            "obs2_quasar_slopes": 9.6, "obs3_lmcx3_spectrum": 6.0,
            "obs4_lmcx3_population": 8.8,
        },
        split_rows=(),
        uniform_titles=False,
        tweaks={},
    ),
    "slides": dict(
        out=ROOT / "presentation" / "figures",
        rc={"font.family": "sans-serif",
            "font.sans-serif": ["Latin Modern Sans", "DejaVu Sans"]},
        canvas={
            "fig1_temperature_profiles": 4.3, "fig2_spectra_stellar_vs_smbh": 4.5,
            "fig3_vary_mass": 4.5, "fig4_vary_accretion_rate": 6.4,
            "fig5_scaling_relations": 7.0, "fig6_observed_flux": 6.4,
            "fig7_convergence": 3.4, "fig8_ring_decomposition": 4.3,
            "fig9_agnpy_crosscheck": 6.6, "obs1_composite_quasar": 4.5,
            "obs2_quasar_slopes": 7.2, "obs3_lmcx3_spectrum": 4.3,
            "obs4_lmcx3_population": 6.6,
        },
        split_rows=("obs2_quasar_slopes",),     # also save each row of panels separately
        uniform_titles=True,
        tweaks=None,                             # filled in below: SLIDE_TWEAKS
    ),
}

_savefig = Figure.savefig
STYLE = STYLES["report"]


# ---------------------------------------------------------------------------
# Adjustments for the slides.  Slide figures are drawn on small canvases so
# that labels are readable when projected, which leaves less room inside each
# plot: legends are shortened or moved, and some figures are reshaped to suit
# the space under a 16:9 slide title.
# ---------------------------------------------------------------------------

def _relabel(ax, labels, **kw):
    """Redraw the legend of ``ax`` with new entry labels (same handles)."""
    handles, _ = ax.get_legend_handles_labels()
    return ax.legend(handles, labels, **kw)


def _slides_fig1(fig):
    for text in fig.axes[0].texts:               # shorter notes; the slide explains them
        if text.get_text().startswith("dotted"):
            text.set_text(r"dotted: $T\propto r^{-3/4}$")
            text.set_position((3e3, 4e5))
        else:                                    # "T_max = 4.42x10^6 K" -> "4.42x10^6 K"
            text.set_text(text.get_text().replace("T$_{max}$ = ", ""))


def _slides_fig2(fig):
    fig.set_size_inches(8.0, 5.4)
    ax = fig.axes[0]
    ax.get_legend().remove()                     # label the curves directly instead
    names = iter([ra.fmt_mass(ra.STELLAR["mass"]), ra.fmt_mass(ra.SMBH["mass"])])
    for text in ax.texts:
        if text.get_text().startswith("peak:"):
            text.set_text(text.get_text().replace("peak:", next(names) + ":"))
    ax.set_ylim(top=1e53)                        # keep the labels below the band names


def _slides_fig3(fig):
    fig.set_size_inches(8.0, 5.4)
    ax = fig.axes[0]
    for text in ax.texts:                        # move the label clear of the legend
        if "peak locus" in text.get_text():
            text.set_position((1.5e11, 2e46))
            text.set_ha("left")
    ax.set_ylim(top=3e48)
    ax.legend(title="Mass", loc="upper right", bbox_to_anchor=(1.0, 0.93), fontsize=8,
              labelspacing=0.25)


def _slides_fig4(fig):
    for ax in fig.axes:                          # accretion rates are in the slide's table
        labels = [lab.split()[0] for lab in ax.get_legend_handles_labels()[1]]
        _relabel(ax, labels, title=r"L/L$_{Edd}$", loc="upper left", fontsize=8,
                 labelspacing=0.25)


def _slides_fig5(fig):
    a, b, c = fig.axes[:3]
    a.set_title(r"(a) fixed L/L$_{Edd}$", loc="left")
    b.set_title("(b) fixed M", loc="left")
    c.set_title("(c) all masses", loc="left")
    a.set_ylim(top=1e20)                         # head-room for the legends
    a.legend(loc="upper right", fontsize=8, labelspacing=0.25)
    c.set_ylabel(r"Luminosity [erg s$^{-1}$]")
    b.set_ylim(top=3e20)
    b.legend(loc="upper left", fontsize=8, labelspacing=0.25)
    c.get_legend().remove()                      # same colors as panel (b)
    c.text(0.05, 0.93, r"$L=\dot M c^2/12$" + "\ncolors as in (b)", transform=c.transAxes,
           va="top", fontsize=8.5)


def _slides_fig7(fig):
    ax = fig.axes[0]
    ax.set_xlabel("Number of rings N")
    _relabel(ax, ["luminosity", "peak frequency", r"$\propto N^{-2}$"], fontsize=8.5)


def _slides_fig8(fig):
    fig.axes[0].get_legend().set_title("ring zone")


def _slides_fig9(fig):
    a, b = fig.axes[:2]
    a.set_title("(a) Spectra", loc="left")
    b.set_title("(b) Ratio", loc="left")
    a.set_ylim(top=1e-2)                         # head-room for the legend
    _relabel(a, [r"ring sum, r$_{out}$ = 50", r"agnpy, r$_{out}$ = 50",
                 r"ring sum, r$_{out}$ = 10$^5$", r"agnpy, r$_{out}$ = 10$^5$"],
             fontsize=8, loc="upper left", title=r"r$_{out}$ in GM/c$^2$", title_fontsize=8)
    _relabel(b, ["20", "50", "200", "1000"], fontsize=8, loc="lower left",
             title=r"r$_{out}$ [GM/c$^2$]", title_fontsize=8)


def _slides_obs1(fig):
    fig.set_size_inches(8.0, 5.4)
    ax = fig.axes[0]
    ax.set_ylim(top=ax.get_ylim()[1] * 1.6)
    _relabel(ax, [r"disk, central 68% of $T_{max}$", "disk, median SDSS quasar",
                  "SDSS composite spectrum", "power law through the windows"],
             fontsize=8, loc="upper right")


def _slides_obs2(fig):
    import re
    for ax in fig.axes:
        title = ax.get_title(loc="left")
        if title:                                # the slide gives the sample sizes
            ax.set_title(re.sub(r"\s+\(N = [\d,]+\)", "", title), loc="left")
        label = ax.get_xlabel()
        if label.startswith("continuum slope"):
            ax.set_xlabel(r"continuum slope $\alpha_\lambda$")
        elif label.startswith("model"):
            ax.set_xlabel(r"predicted $\log T_{max}$ [K]")
        if ax.get_legend() is not None:          # short labels that fit beside the data
            top_row = ax.get_xlabel().startswith("continuum")
            _relabel(ax, ["observed", "model"], fontsize=8,
                     loc="upper right" if top_row else "lower left")


def _slides_obs3(fig):
    fig.set_size_inches(7.5, 5.2)
    top, bottom = fig.axes[:2]
    bottom.set_ylabel(r"residual / $\sigma$")
    labels = top.get_legend_handles_labels()[1]
    masses = [lab[lab.index("(") + 1:lab.index(")")] if "(" in lab else lab.split()[-2] + " M$_\\odot$"
              for lab in labels[:2]]
    _relabel(top, [f"published mass, {masses[0]}", f"mass free, {masses[1]}", "RXTE/PCA data"],
             fontsize=8, loc="lower left")
    _relabel(bottom, [bottom.get_legend_handles_labels()[1][0].replace("mass free: ", "")],
             fontsize=8, loc="upper left")


def _slides_obs4(fig):
    a, b = fig.axes[:2]
    a.set_title("(a) Mass the disk needs", loc="left")
    b.set_title("(b) Flux–temperature relation", loc="left")
    a.set_xlabel(r"L/L$_{Edd}$ (dynamical mass)")
    for text in a.texts:
        if text.get_text().startswith("dynamical"):
            text.set_text("dynamical mass")
    handles = a.get_legend_handles_labels()[0][::-1]     # acceptable fits first, as in the report
    a.legend(handles, ["acceptable fit", "poor fit"], fontsize=8, loc="center right")
    _relabel(b, [r"$F\propto T^4$"], fontsize=8.5, loc="upper left")


SLIDE_TWEAKS = {
    "fig1_temperature_profiles": _slides_fig1,
    "fig2_spectra_stellar_vs_smbh": _slides_fig2,
    "fig3_vary_mass": _slides_fig3,
    "fig4_vary_accretion_rate": _slides_fig4,
    "fig5_scaling_relations": _slides_fig5,
    "fig7_convergence": _slides_fig7,
    "fig8_ring_decomposition": _slides_fig8,
    "fig9_agnpy_crosscheck": _slides_fig9,
    "obs1_composite_quasar": _slides_obs1,
    "obs2_quasar_slopes": _slides_obs2,
    "obs3_lmcx3_spectrum": _slides_obs3,
    "obs4_lmcx3_population": _slides_obs4,
}


STYLES["slides"]["tweaks"] = SLIDE_TWEAKS


def styled_savefig(fig, fname, *args, **kwargs):
    name = Path(fname).stem
    canvas, out = STYLE["canvas"], STYLE["out"]
    if name not in canvas:
        return _savefig(fig, fname, *args, **kwargs)
    if fig._suptitle is not None:
        fig._suptitle.remove()
        fig._suptitle = None
    titled = [ax for ax in fig.axes
              if ax.get_title(loc="left") or ax.get_title(loc="center")]
    if len(titled) == 1:                  # a lone title duplicates the caption
        for loc in ("left", "center", "right"):
            titled[0].set_title("", loc=loc)
    if STYLE["uniform_titles"]:           # panel titles all at the style's size
        for ax in titled:
            ax.title.set_fontsize(plt.rcParams["axes.titlesize"])
            ax._left_title.set_fontsize(plt.rcParams["axes.titlesize"])
    if name in STYLE["tweaks"]:
        STYLE["tweaks"][name](fig)
    w, h = fig.get_size_inches()
    scale = canvas[name] / w
    fig.set_size_inches(w * scale, h * scale)
    if len(fig.axes) > 1 and name != "obs3_lmcx3_spectrum":
        fig.tight_layout()
    _savefig(fig, out / f"{name}.pdf")
    print(f"  {name}.pdf")
    if name in STYLE["split_rows"]:
        renderer = fig.canvas.get_renderer()
        rows = {}
        for ax in fig.axes:
            rows.setdefault(round(ax.get_position().y0, 2), []).append(ax)
        for tag, y0 in zip(("top", "bottom"), sorted(rows, reverse=True)):
            box = Bbox.union([ax.get_tightbbox(renderer) for ax in rows[y0]])
            box = box.transformed(fig.dpi_scale_trans.inverted()).padded(0.04)
            _savefig(fig, out / f"{name}_{tag}.pdf", bbox_inches=box)
            print(f"  {name}_{tag}.pdf")


def main():
    global STYLE
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--style", choices=sorted(STYLES), default="report")
    ap.add_argument("names", nargs="*", help="only figures whose name starts with one of these")
    args = ap.parse_args()

    STYLE = STYLES[args.style]
    plt.rcParams.update(COMMON)
    plt.rcParams.update(STYLE["rc"])
    ra.SURFACE = "white"          # marker edges are drawn in the surface color
    ra.INK_2 = "#444444"
    STYLE["out"].mkdir(parents=True, exist_ok=True)
    Figure.savefig = styled_savefig
    ra.FIG_DIR = co.FIG_DIR = STYLE["out"]
    co.RES_DIR = Path(tempfile.mkdtemp())          # leave results/ untouched

    def want(prefix):
        return not args.names or any(prefix.startswith(w) for w in args.names)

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
