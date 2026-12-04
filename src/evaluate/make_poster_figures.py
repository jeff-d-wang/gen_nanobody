#!/usr/bin/env python3
"""Five poster figures, written to results/poster/ as PDF, PNG and SVG.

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
    "font.size": 12,
    "axes.titlesize": 15,
    "axes.labelsize": 13,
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
    for ext in ("pdf", "png", "svg"):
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
    ax.text(1.30, 0.518, "Native mean: 0.503",
            va="bottom", ha="right", fontsize=11, color="#5f6368")

    for _, r in d.iterrows():
        included = bool(r["native_included"])
        ax.plot([0, 1], [r["epitope_recovery_unguided"], r["epitope_recovery_hotspot"]],
                color=INK if included else GREY,
                alpha=0.85 if included else 0.45,
                lw=2.2 if included else 1.4, zorder=2,
                marker="o", ms=5.5 if included else 4,
                mfc="white", mew=1.6)

    ax.plot([0, 1], [ung.mean(), hot.mean()], color=HOT, lw=2.5, zorder=4,
            marker="o", ms=8, mfc=HOT, mec="white", mew=2)
    ax.text(-0.06, ung.mean(), "0.140", ha="right", va="center",
            fontsize=13, fontweight="normal", color=HOT)
    ax.text(1.06, hot.mean(), "0.203", ha="left", va="center",
            fontsize=13, fontweight="normal", color=HOT)

    ax.set_xlim(-0.35, 1.35)
    ax.set_ylim(-0.03, 1.0)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Unguided", "Hotspot-conditioned"])
    ax.set_ylabel("Epitope recovery")
    ax.set_title("Epitope recovery after Boltz prediction", pad=14)
    ax.text(0.5, 0.94, "21 targets · paired p = 0.034", ha="center", fontsize=11, color=INK)
    fig.text(0.5, -0.02,
             "Blue: overall mean · Dark: 8 native-stable targets · Light: remaining targets",
             ha="center", fontsize=10, color="#5f6368")
    save(fig, "poster_fig1_hotspot_paired")


# ---------------------------------------------------------------- figure 2
def fig2_three_sets():
    """Where the hotspot signal survives, report/main.tex RQ3 results table."""
    rows = [
        ("RFdiffusion\nBackbone atoms", 0.190, 0.058, "p < 0.001"),
        ("RF2\nHeavy atoms", 0.539, 0.594, "p = 0.076"),
        ("Boltz\nHeavy atoms", 0.203, 0.140, "p = 0.034"),
    ]
    fig, ax = plt.subplots(figsize=(9.0, 5.8))
    w = 0.36
    for i, (label, h, u, p) in enumerate(rows):
        ax.bar(i - w / 2, h, w, color=HOT, label="Hotspot-conditioned" if i == 0 else None)
        ax.bar(i + w / 2, u, w, color=UNG, label="Unguided" if i == 0 else None)
        for x, v in ((i - w / 2, h), (i + w / 2, u)):
            ax.text(x, v + 0.012, f"{v:.3f}", ha="center", fontsize=13)
        ax.text(i, max(h, u) + 0.075, p, ha="center", fontsize=13, color="#5f6368")

    ax.set_xticks(range(3))
    ax.set_xticklabels([r[0] for r in rows])
    ax.set_ylim(0, 0.80)
    ax.set_ylabel("Epitope recovery")
    ax.set_title("Epitope recovery by structure set", pad=12)
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(0, 1.0), fontsize=10)
    fig.text(0.5, -0.04, "Compare conditions within each set; atom definitions differ.\n21 paired targets · two-sided signed-rank tests", ha="center", fontsize=10)
    save(fig, "poster_fig2_where_the_signal_survives")


# ---------------------------------------------------------------- figure 3
def fig3_rq2_forest():
    """RQ2 agreement with measured affinity, report/main.tex RQ2 results table."""
    rows = [
        ("Contacting nanobody residues", 0.690, 0.537, 0.826, True, ""),
        ("Heavy-atom contacts", 0.585, 0.403, 0.762, False, ""),
        ("Residue contacts", 0.570, 0.390, 0.743, False, ""),
        ("Contacting antigen residues", 0.455, 0.269, 0.648, False, ""),
        ("Steric clashes", 0.465, 0.410, 0.500, False, "46/49 ties"),
    ]
    fig, ax = plt.subplots(figsize=(8.0, 5.4))
    ys = range(len(rows))
    for y, (lab, est, lo, hi, star, note) in zip(ys, rows):
        c = HOT if star else GREY
        ax.plot([lo, hi], [y, y], color=c, lw=2, solid_capstyle="round")
        ax.plot(est, y, "o", ms=7, color=c, mec="white", mew=2)
        ax.text(hi + 0.02, y, f"{est:.3f}" + (f"   {note}" if note else ""),
                va="center", fontsize=13, color=INK if star else "#5f6368")
    ax.axvline(0.5, color=INK, lw=1.6, ls=(0, (5, 4)))
    ax.set_yticks(list(ys))
    ax.set_yticklabels([r[0] for r in rows])
    ax.invert_yaxis()
    ax.set_ylim(len(rows) - 0.4, -1.0)
    ax.text(0.5, -0.75, "Chance", ha="center", fontsize=13, color="#5f6368")
    ax.set_xlim(0.22, 1.0)
    ax.set_xlabel("Affinity-ranking agreement")
    ax.set_title("Interface geometry and affinity ranking", pad=12)
    fig.text(0.5, -0.04, "95% group-bootstrap intervals · 24 groups · 49 comparisons\nDatabase affinity labels; exploratory analysis", ha="center", fontsize=10)
    save(fig, "poster_fig3_affinity_agreement")


# ---------------------------------------------------------------- figure 4
def fig4_confidence():
    """Confidence vs contact, pooled and within target, report/main.tex RQ3."""
    cb = pd.read_csv(RES / "evaluation" / "cluster_bootstrap.csv")
    assert (cb["analysis"] == "rq3_confidence_vs_contact").any()
    rows = [
        ("CDR pLDDT", 0.373, 0.12, 0.55, -0.05, -0.32, 0.22),
        ("Framework pLDDT", 0.320, 0.07, 0.52, 0.09, -0.17, 0.36),
        ("ipTM", 0.266, -0.06, 0.54, 0.05, -0.23, 0.33),
    ]
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    off = 0.19
    for i, (lab, pe, plo, phi, we, wlo, whi) in enumerate(rows):
        for y, est, lo, hi, c in ((i - off, pe, plo, phi, HOT), (i + off, we, wlo, whi, UNG)):
            ax.plot([lo, hi], [y, y], color=c, lw=2, solid_capstyle="round")
            ax.plot(est, y, "o", ms=7, color=c, mec="white", mew=2)
            ax.text(hi + 0.02, y, (f"{est:.3f}" if c == HOT else f"{est:.2f}"), va="center", fontsize=13, color=c)
    ax.axvline(0, color=GREY, lw=1, ymax=0.84, zorder=0)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows])
    ax.invert_yaxis()
    ax.set_xlim(-0.45, 0.72)
    ax.set_ylim(2.55, -0.75)
    ax.set_xlabel("Spearman correlation with epitope recovery")
    ax.set_title("Confidence and epitope recovery", pad=12)
    h = [plt.Line2D([], [], color=HOT, lw=4, marker="o", ms=10, mec="white"),
         plt.Line2D([], [], color=UNG, lw=4, marker="o", ms=10, mec="white")]
    ax.legend(h, ["Pooled candidates", "Mean within-target"],
              frameon=False, loc="upper left", ncol=2, fontsize=10)
    fig.text(0.5, -0.04, "95% target-bootstrap intervals · pooled: 21 targets; within-target: 18", ha="center", fontsize=10)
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
        ("wrong_pose", "Displaced pose"),
        ("clashes", "Steric clashes"),
        ("confident_but_displaced", "Confident but displaced"),
        ("cdr_refolding", "CDR refolding"),
    ]
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ys = range(len(labels))
    vals = [c[k] for k, _ in labels]
    ax.barh(list(ys), vals, color=HOT, height=0.62)
    for y, v in zip(ys, vals):
        ax.text(v + 1.2, y, f"{v}", va="center", fontsize=13, fontweight="normal")
    ax.set_yticks(list(ys))
    ax.set_yticklabels([l for _, l in labels])
    ax.invert_yaxis()
    ax.set_xlim(0, 92)
    ax.set_xlabel("Candidates flagged (n = 84)")
    ax.set_title("Post hoc geometry diagnostics", pad=12)
    fig.text(0.5, -0.04, "Categories overlap; flags are not calibrated pass/fail criteria.",
             ha="center", fontsize=10)
    save(fig, "poster_fig5_what_goes_wrong")


if __name__ == "__main__":
    fig1_paired()
    fig2_three_sets()
    fig3_rq2_forest()
    fig4_confidence()
    fig5_failures()
