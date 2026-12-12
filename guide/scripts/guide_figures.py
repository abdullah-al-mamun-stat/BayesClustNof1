#!/usr/bin/env python3
"""Draw Figures 2-4 of the guide "Borrowing Strength Across a Series of N-of-1 Trials"
from the tables written by guide_numbers.R.

Usage, from anywhere:
    python3 guide/scripts/guide_figures.py [results folder]

The results folder defaults to guide/scripts/results. Each figure is written as a PDF
to guide/ (for the LaTeX guide) and as an SVG to vignettes/articles/figures/ (for the
website article). Figure 1 is drawn in TikZ: guide/fig1_homehost.tex.
Needs matplotlib, numpy and pandas; the TeX Gyre Pagella font is used if installed,
and pdftocairo (poppler), if found, re-embeds the PDF fonts for every PDF viewer.
"""
import shutil, subprocess, sys, tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager

here = Path(__file__).resolve().parent
root = here.parent.parent                                    # package root
res = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "results"
pdf_dir, svg_dir = root / "guide", root / "vignettes" / "articles" / "figures"
svg_dir.mkdir(parents=True, exist_ok=True)

font = "TeX Gyre Pagella" if any(f.name == "TeX Gyre Pagella" for f in font_manager.fontManager.ttflist) else "serif"
plt.rcParams.update({
    "font.family": font, "font.size": 10, "axes.titlesize": 10, "axes.labelsize": 10,
    "legend.fontsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.titlelocation": "left", "axes.titleweight": "normal",
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
    "mathtext.fontset": "custom", "mathtext.rm": font, "mathtext.it": font + ":italic", "mathtext.bf": font + ":bold",
    "savefig.dpi": 400, "savefig.bbox": "tight", "svg.fonttype": "path", "pdf.fonttype": 42,
})
C_HH, C_DP = "#0072B2", "#CC79A7"
RAMP = ["#9ECAE1", "#4292C6", "#08519C", "#08214A"]
C_NP, C_H, C_C = "#8C8C8C", "#D55E00", "#0072B2"


def letter(ax, s, dx=-0.18):
    ax.text(dx, 1.02, s, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="left")


def save(fig, stem):
    with tempfile.TemporaryDirectory() as tmp:
        raw = Path(tmp) / f"{stem}.pdf"
        fig.savefig(raw)
        exe = shutil.which("pdftocairo")
        if exe:
            subprocess.run([exe, "-pdf", str(raw), str(pdf_dir / f"{stem}.pdf")], check=True)
        else:
            shutil.copy(raw, pdf_dir / f"{stem}.pdf")
    fig.savefig(svg_dir / f"{stem}.svg")
    plt.close(fig)
    print("wrote", pdf_dir / f"{stem}.pdf", "and", svg_dir / f"{stem}.svg")


# ---------------- Figure 2: priors on the number and size of clusters ----------------
pk = pd.read_csv(res / "prior_K_N10.csv")
pl = pd.read_csv(res / "prior_largest_cluster_N10.csv")
hh, dp = pl[pl.prior == "home-host"], pl[pl.prior == "DP"]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.5, 2.75), gridspec_kw={"wspace": 0.32})
for col, pc in zip(RAMP, (0.1, 0.3, 0.5, 0.9)):
    s = pk[(pk.prior == "home-host") & np.isclose(pk.setting, pc)].reset_index(drop=True)
    ax1.plot(s.K, s.prob, "-o", color=col, lw=1.6, ms=4.2)
    i = int(s.prob.idxmax())
    ax1.annotate(("$p_c = %g$" if pc == 0.9 else "%g") % pc, (s.K[i], s.prob[i]), xytext=(0, 5),
                 textcoords="offset points", ha="center", va="bottom", fontsize=9, color="#222222")
ax1.set_xticks(range(1, 11)); ax1.set_xlabel("Number of clusters $K$"); ax1.set_ylabel("Prior probability")
ax1.set_ylim(0, 0.62); ax1.set_xlim(0.5, 10.5); ax1.set_title("A larger $p_c$ gives fewer clusters")
w = 0.38
ax2.bar(hh["size"] - w / 2, hh.prob, w, color=C_HH, label="home–host, $p_c = 0.3$")
ax2.bar(dp["size"] + w / 2, dp.prob, w, color=C_DP, label=r"DP, $\kappa = 3.93$")
ax2.set_xticks(range(1, 11)); ax2.set_xlabel("Size of the largest cluster"); ax2.set_ylabel("Prior probability")
ax2.set_xlim(0.4, 10.6); ax2.set_ylim(0, 0.62); ax2.legend(loc="upper right", handlelength=1.2)
ax2.set_title("Same mean $K$ (5.3), different cluster sizes")
letter(ax1, "a"); letter(ax2, "b")
save(fig, "fig2_prior")

# ---------------- Figure 3: the simulated example ----------------
ef = pd.read_csv(res / "example_effects.csv")
sm = pd.read_csv(res / "example_similarity.csv")
spec = [("no_pooling", "No pooling", C_NP, "s", 0.26), ("hierarchical", "Hierarchical", C_H, "^", 0.0),
        ("clustering", "Clustering ($p_c$ estimated)", C_C, "o", -0.26)]
order = [1, 2, 4, 5, 6, 8, 9, 10, 3, 7]                     # patients ordered by their true effect
S = sm.pivot(index="i", columns="j", values="prob").loc[order, order].values
tr = ef[ef.model == "clustering"].sort_values("ID")
fig = plt.figure(figsize=(6.5, 3.75))
gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.22], wspace=0.3)
ax1, ax2 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
for key, lab, col, mk, off in spec:
    s = ef[ef.model == key].sort_values("ID")
    ax1.errorbar(s["mean"], s.ID - off, xerr=[s["mean"] - s.lower, s.upper - s["mean"]], fmt=mk, color=col,
                 ms=4.2, lw=1.1, capsize=0, label=lab, zorder=3)
ax1.scatter(tr.truth, tr.ID, marker="|", s=170, color="black", lw=1.4, label="True effect", zorder=4)
ax1.axvline(0, color="#BBBBBB", lw=0.8, ls="--", zorder=1)
ax1.set_yticks(range(1, 11)); ax1.set_ylim(10.6, 0.4); ax1.set_xlim(-1.35, 2.85)
ax1.set_xlabel(r"Treatment effect $\beta_i$"); ax1.set_ylabel("Patient")
ax1.set_title("Global borrowing over-shrinks\nthe responders")
ax1.legend(loc="upper left", bbox_to_anchor=(-0.2, -0.17), ncol=2, handlelength=1.2, columnspacing=0.9, borderaxespad=0)
im = ax2.imshow(S, cmap="Blues", vmin=0, vmax=1, interpolation="nearest")
for a in range(10):
    for b in range(10):
        v = S[a, b]
        txt = "1" if a == b else (f"{v:.2f}"[1:] if v < 0.995 else "1")
        ax2.text(b, a, txt, ha="center", va="center", fontsize=8, color="white" if v > 0.55 else "#222222")
ax2.set_xticks(range(10)); ax2.set_xticklabels(order); ax2.set_yticks(range(10)); ax2.set_yticklabels(order)
ax2.axhline(7.5, color="white", lw=2); ax2.axvline(7.5, color="white", lw=2)
ax2.set_xlabel("Patient"); ax2.set_ylabel("Patient")
for sp in ax2.spines.values():
    sp.set_visible(False)
ax2.tick_params(length=0)
cb = fig.colorbar(im, ax=ax2, fraction=0.04, pad=0.03, ticks=[0, 0.5, 1])
cb.set_label("Posterior probability of\nsharing a treatment effect"); cb.outline.set_visible(False)
ax2.set_title("Patients 3 and 7 pair up")
letter(ax1, "a", dx=-0.24); letter(ax2, "b", dx=-0.13)
save(fig, "fig3_example")

# ---------------- Figure 4: the Raynaud data ----------------
er = pd.read_csv(res / "raynaud_effects.csv")
npf = er[er.model == "no_pooling"].sort_values("mean").reset_index(drop=True)
rank = {pid: k + 1 for k, pid in enumerate(npf.ID)}
spec4 = [("hierarchical", "Hierarchical", C_H, "^", -0.24), ("no_pooling", "No pooling", C_NP, "s", 0.0),
         ("clustering", "Clustering ($p_c$ estimated)", C_C, "o", 0.24)]
fig, ax = plt.subplots(figsize=(6.5, 3.1))
for key, lab, col, mk, off in spec4:
    s = er[er.model == key].copy()
    s["x"] = s.ID.map(rank) + off
    ax.errorbar(s.x, s["mean"], yerr=[s["mean"] - s.lower, s.upper - s["mean"]], fmt=mk, color=col, ms=2.8,
                lw=0.8, capsize=0, label=lab, zorder=3 if key != "no_pooling" else 2)
ax.axhline(0, color="#BBBBBB", lw=0.8, ls="--", zorder=1)
ax.set_xticks(range(1, 39)); ax.set_xticklabels(npf.ID, rotation=90); ax.set_xlim(0.3, 38.7)
ax.set_xlabel("Patient (ordered by the no-pooling estimate)")
ax.set_ylabel("Effect of sildenafil 40 mg\non the RCS (points)")
ax.legend(loc="upper left", ncol=3, handlelength=1.2, columnspacing=1.2, borderaxespad=0.1)
ax.set_ylim(-3.1, 3.4)
ax.text(0.98, 0.04, "↓ lower = fewer symptoms", transform=ax.transAxes, ha="right", va="bottom", fontsize=9, color="#888888")
ax.set_title("The pooling models pull all 38 effects toward their small average")
save(fig, "fig4_raynaud")
