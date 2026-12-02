#!/usr/bin/env python3
"""Five poster figures, written to results/poster/ as PDF + PNG.

Every number here either comes from a results/ CSV or is copied from
report/main.tex. Nothing is recomputed in a way that could disagree with the
report: where a value appears in the report it is hardcoded and the CSV is only
asserted to agree.

Run: python3 src/evaluate/make_poster_figures.py
"""
import pathlib
import collections

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = ROOT / "results"
OUT = RES / "poster"
OUT.mkdir(exist_ok=True)

HOT = "#1b6ca8"      # hotspot-conditioned
UNG = "#d2762a"      # unguided
GREY = "#9aa0a6"
INK = "#1d1d1f"

plt.rcParams.update({
    "font.size": 15,
    "axes.titlesize": 18,
    "axes.labelsize": 16,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 110,
    "savefig.bbox": "tight",
})


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300)
    plt.close(fig)
    print("wrote", OUT / f"{name}.pdf")


# ---------------------------------------------------------------- figure 1
def fig1_paired():
    """Per-target paired contact recovery under the held-out predictor."""
    d = pd.read_csv(RES / "b5_paired.csv")
    hot = d["epitope_recovery_hotspot"]
    ung = d["epitope_recovery_unguided"]
    # the report's 0.203 / 0.140 are these column means
    assert abs(hot.mean() - 0.203) < 0.001, hot.mean()
    assert abs(ung.mean() - 0.140) < 0.001, ung.mean()

    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    ax.axhline(0.503, ls=(0, (6, 4)), lw=2, color=GREY, zorder=1)
    ax.text(1.95, 0.518, "0.503  real complexes,\nsame predictor",
            va="bottom", ha="right", fontsize=13, color="#5f6368")

    for _, r in d.iterrows():
        included = bool(r["native_included"])
        ax.plot([0, 1], [r["epitope_recovery_unguided"], r["epitope_recovery_hotspot"]],
                color=INK if included else GREY,
                alpha=0.85 if included else 0.45,
                lw=2.2 if included else 1.4, zorder=2,
                marker="o", ms=5.5 if included else 4,
                mfc="white", mew=1.6)

    ax.plot([0, 1], [ung.mean(), hot.mean()], color=HOT, lw=5, zorder=4,
            marker="o", ms=13, mfc=HOT, mec="white", mew=2)
    ax.text(-0.06, ung.mean(), "0.140", ha="right", va="center",
            fontsize=17, fontweight="bold", color=HOT)
    ax.text(1.06, hot.mean(), "0.203", ha="left", va="center",
            fontsize=17, fontweight="bold", color=HOT)

    ax.set_xlim(-0.42, 1.95)
    ax.set_ylim(-0.03, 0.88)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["No hotspots\ngiven", "Hotspots\ngiven"])
    ax.set_ylabel("Share of the intended binding site contacted")
    ax.set_title("Pointing the generator at a site helps\n21 targets, each its own line", pad=14)
    ax.text(0.5, 0.845, "p = 0.034", ha="center", fontsize=15, color=HOT)
    fig.text(0.5, -0.02,
             "Dark lines: the 8 targets where the predictor reproduces the real complex.",
             ha="center", fontsize=12.5, color="#5f6368")
    save(fig, "poster_fig1_hotspot_paired")


# ---------------------------------------------------------------- figure 2
def fig2_three_sets():
    """Where the hotspot signal survives, report/main.tex RQ3 results table."""
    rows = [
        ("The generated\ndesign", 0.190, 0.058, "p < 0.001"),
        ("Re-checked inside\nthe pipeline", 0.539, 0.594, "p = 0.076"),
        ("Checked by the\nheld-out model", 0.203, 0.140, "p = 0.034"),
    ]
    fig, ax = plt.subplots(figsize=(9.0, 5.8))
    w = 0.36
    for i, (label, h, u, p) in enumerate(rows):
        ax.bar(i - w / 2, h, w, color=HOT, label="hotspots given" if i == 0 else None)
        ax.bar(i + w / 2, u, w, color=UNG, label="no hotspots" if i == 0 else None)
        for x, v in ((i - w / 2, h), (i + w / 2, u)):
            ax.text(x, v + 0.012, f"{v:.3f}", ha="center", fontsize=13)
        ax.text(i, max(h, u) + 0.075, p, ha="center", fontsize=13, color="#5f6368")

    ax.axvspan(0.5, 1.5, color="#f1f3f4", zorder=0)
    ax.text(1, 0.745, "not independent evidence", ha="center",
            fontsize=12.5, color="#5f6368", style="italic")
    ax.set_xticks(range(3))
    ax.set_xticklabels([r[0] for r in rows])
    ax.set_ylim(0, 0.80)
    ax.set_ylabel("Share of the intended site contacted")
    ax.set_title("The benefit shows up in the design, and again\nwhen an outside model checks it", pad=12)
    ax.legend(frameon=False, loc="upper right", fontsize=14)
    save(fig, "poster_fig2_where_the_signal_survives")


# ---------------------------------------------------------------- figure 3
def fig3_rq2_forest():
    """RQ2 agreement with measured affinity, report/main.tex RQ2 results table."""
    rows = [
        ("Nanobody residues touching\nthe antigen", 0.690, 0.537, 0.826, True, ""),
        ("Heavy atoms in contact", 0.585, 0.403, 0.762, False, ""),
        ("Residue pairs in contact", 0.570, 0.390, 0.743, False, ""),
        ("Antigen residues touching\nthe nanobody", 0.455, 0.269, 0.648, False, ""),
        ("Steric clashes", 0.465, 0.410, 0.500, False, "tied on 46 of 49"),
    ]
    fig, ax = plt.subplots(figsize=(8.0, 5.4))
    ys = range(len(rows))
    for y, (lab, est, lo, hi, star, note) in zip(ys, rows):
        c = HOT if star else GREY
        ax.plot([lo, hi], [y, y], color=c, lw=4, solid_capstyle="round")
        ax.plot(est, y, "o", ms=13, color=c, mec="white", mew=2)
        ax.text(hi + 0.02, y, f"{est:.3f}" + (f"   {note}" if note else ""),
                va="center", fontsize=13, color=INK if star else "#5f6368")
    ax.axvline(0.5, color=INK, lw=1.6, ls=(0, (5, 4)))
    ax.set_yticks(list(ys))
    ax.set_yticklabels([r[0] for r in rows])
    ax.invert_yaxis()
    ax.set_ylim(len(rows) - 0.4, -1.0)
    ax.text(0.5, -0.75, "coin flip", ha="center", fontsize=13, color="#5f6368")
    ax.set_xlim(0.22, 1.0)
    ax.set_xlabel("How often the measure ranks two nanobodies the right way")
    ax.set_title("Only one shape measure beats chance\n49 comparisons from 24 groups of real complexes", pad=12)
    save(fig, "poster_fig3_affinity_agreement")


# ---------------------------------------------------------------- figure 4
def fig4_confidence():
    """Confidence vs contact, pooled and within target, report/main.tex RQ3."""
    cb = pd.read_csv(RES / "evaluation" / "cluster_bootstrap.csv")
    assert (cb["analysis"] == "rq3_confidence_vs_contact").any()
    rows = [
        ("Loop confidence", 0.373, 0.12, 0.55, -0.05, -0.32, 0.22),
        ("Framework confidence", 0.320, 0.07, 0.52, 0.09, -0.17, 0.36),
        ("Interface confidence", 0.266, -0.06, 0.54, 0.05, -0.23, 0.33),
    ]
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    off = 0.19
    for i, (lab, pe, plo, phi, we, wlo, whi) in enumerate(rows):
        for y, est, lo, hi, c in ((i - off, pe, plo, phi, HOT), (i + off, we, wlo, whi, UNG)):
            ax.plot([lo, hi], [y, y], color=c, lw=4, solid_capstyle="round")
            ax.plot(est, y, "o", ms=12, color=c, mec="white", mew=2)
            ax.text(hi + 0.02, y, f"{est:+.2f}", va="center", fontsize=13, color=c)
    ax.axvline(0, color=INK, lw=1.6)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows])
    ax.invert_yaxis()
    ax.set_xlim(-0.45, 0.72)
    ax.set_xlabel("Agreement between confidence and hitting the site")
    ax.set_title("Confidence tells you about the target,\nnot about which design got there", pad=12)
    h = [plt.Line2D([], [], color=HOT, lw=4, marker="o", ms=10, mec="white"),
         plt.Line2D([], [], color=UNG, lw=4, marker="o", ms=10, mec="white")]
    ax.legend(h, ["across all targets", "within one target"],
              frameon=False, loc="upper left", fontsize=14)
    save(fig, "poster_fig4_confidence_is_not_placement")


# ---------------------------------------------------------------- figure 5
def fig5_failures():
    """What goes wrong, counted from results/b5_failures.csv."""
    d = pd.read_csv(RES / "b5_failures.csv")
    c = collections.Counter()
    for v in d["failures"].fillna(""):
        for f in filter(None, str(v).split(";")):
            c[f] += 1
    clean = int((d["failures"].fillna("") == "").sum())
    assert len(d) == 84 and c["wrong_pose"] == 81 and clean == 2

    labels = [
        ("wrong_pose", "Sits somewhere else\non the antigen"),
        ("clashes", "Atoms overlapping"),
        ("confident_but_displaced", "Confident, and in\nthe wrong place"),
        ("cdr_refolding", "Loops fold differently"),
    ]
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ys = range(len(labels))
    vals = [c[k] for k, _ in labels]
    ax.barh(list(ys), vals, color=HOT, height=0.62)
    for y, v in zip(ys, vals):
        ax.text(v + 1.2, y, f"{v}", va="center", fontsize=15, fontweight="bold")
    ax.set_yticks(list(ys))
    ax.set_yticklabels([l for _, l in labels])
    ax.invert_yaxis()
    ax.set_xlim(0, 92)
    ax.set_xlabel("Designs affected, out of 84")
    ax.set_title("Almost every design folds as drawn\nand binds in the wrong place", pad=12)
    ax.text(20, len(labels) - 1, f"{clean} of the 84 raise none of these",
            va="center", fontsize=13.5, color="#5f6368")
    save(fig, "poster_fig5_what_goes_wrong")


if __name__ == "__main__":
    fig1_paired()
    fig2_three_sets()
    fig3_rq2_forest()
    fig4_confidence()
    fig5_failures()
