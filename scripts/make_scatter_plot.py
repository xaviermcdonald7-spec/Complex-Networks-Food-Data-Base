"""
Draw the scatter plot of chemical similarity against recipe co-occurrence.

Run AFTER recipe_cooccurrence.py, from the repository folder:
    python scripts/make_scatter_plot.py

Input : analysis/pair_chem_vs_recipe.csv
Output: figures/similarity_vs_cooccurrence.png  (300 dpi, one column of a two-column ACM page)

Only pairs whose expected co-occurrence is at least MIN_EXPECTED recipes are plotted, because a
ratio built on a smaller expected count is mostly noise. Pairs that never co-occur are drawn on
the bottom row marked 0. The network figures in figures/ were made in Cytoscape, not here.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import pandas as pd
from matplotlib.lines import Line2D

AN, FIG = "analysis", "figures"
os.makedirs(FIG, exist_ok=True)
MIN_EXPECTED = 5

INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
BLUE, NEUTRAL = "#257de0", "#9a9a9a"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.edgecolor": "#b5b5b5",
    "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK,
    "text.color": INK, "savefig.dpi": 300, "figure.dpi": 150,
})
HALO = [pe.withStroke(linewidth=1.8, foreground="white")]


def similarity_vs_cooccurrence():
    df = pd.read_csv(f"{AN}/pair_chem_vs_recipe.csv")
    r = df[df.expected >= MIN_EXPECTED].copy()
    rho = r[["jaccard", "obs_over_exp"]].corr("spearman").iloc[0, 1]
    FLOOR = 0.03                                   # where pairs that never co-occur are drawn
    r["y"] = r.obs_over_exp.clip(lower=FLOOR)
    dairy = (r.cat_a == "Dairy") & (r.cat_b == "Dairy")

    fig, ax = plt.subplots(figsize=(3.33, 3.0))
    ax.axhline(1, color=INK2, lw=0.7, zorder=2)
    ax.scatter(r.jaccard[~dairy], r.y[~dairy], s=3, c=NEUTRAL, alpha=0.22, linewidths=0, rasterized=True, zorder=1)
    ax.scatter(r.jaccard[dairy], r.y[dairy], s=11, c=BLUE, edgecolors="white", linewidths=0.4, zorder=4)

    # median of each similarity bin: is there a trend?
    bins = [0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50, 1.0]
    g = r.groupby(pd.cut(r.jaccard, bins), observed=True)
    med = g.obs_over_exp.median()[g.size() >= 30]
    mid = [iv.mid for iv in med.index]
    ax.plot(mid, med.clip(lower=FLOOR).values, color=INK, lw=1.2, marker="o", ms=3, mfc="white", mew=0.9, zorder=5)

    ax.set_yscale("log")
    ax.set_ylim(FLOOR * 0.75, 110)
    ax.set_xlim(-0.02, 1.02)
    ax.set_yticks([FLOOR, 0.1, 0.25, 1, 4, 16, 64])
    ax.set_yticklabels(["0", "0.1", "0.25", "1", "4", "16", "64"])
    ax.minorticks_off()
    ax.axhline(FLOOR * 1.45, color="#b5b5b5", lw=0.5, ls=(0, (2, 2)), zorder=0)
    ax.set_xlabel("Chemical similarity (Jaccard)")
    ax.set_ylabel("Recipes together / expected by chance")
    ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    def tag(a, b, text, dx, dy, ha):
        row = r[((r.label_a == a) & (r.label_b == b)) | ((r.label_a == b) & (r.label_b == a))].iloc[0]
        ax.annotate(text, (row.jaccard, row.y), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                    fontsize=6, color=INK, path_effects=HALO, zorder=6,
                    arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5, shrinkA=0, shrinkB=2.5))
    tag("Cheddar Cheese", "Goat Cheese", "Cheddar–goat", -8, -13, "right")
    tag("Mozzarella Cheese", "Parmesan Cheese", "Mozzarella–parmesan", -6, 16, "right")
    tag("Cottage Cheese", "Cream Cheese", "Cottage–cream", -10, 20, "right")

    ax.text(0.99, 0.975, f"Spearman ρ = {rho:.2f}\n{len(r):,} pairs", transform=ax.transAxes, ha="right", va="top",
            fontsize=6.5, color=INK, path_effects=HALO)
    handles = [
        Line2D([], [], marker="o", ls="", ms=3, mfc=NEUTRAL, mew=0, label="Ingredient pair"),
        Line2D([], [], marker="o", ls="", ms=4.2, mfc=BLUE, mec="white", mew=0.4, label="Dairy–dairy pair"),
        Line2D([], [], marker="o", ls="-", lw=1.2, ms=3, color=INK, mfc="white", mew=0.9, label="Median per similarity bin"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0), frameon=False, fontsize=6,
              handletextpad=0.4, borderaxespad=0.2, labelspacing=0.35)
    fig.tight_layout(pad=0.4)
    fig.savefig(f"{FIG}/similarity_vs_cooccurrence.png")
    plt.close(fig)


if __name__ == "__main__":
    similarity_vs_cooccurrence()
    print("wrote", f"{FIG}/similarity_vs_cooccurrence.png")
