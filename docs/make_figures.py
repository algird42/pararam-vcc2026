"""Render the README figures from results/h1_validation.csv (light and dark variants, SVG).
    python docs/make_figures.py
"""
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import pandas as pd

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "img"
THEMES = {"light": dict(bg="#fcfcfb", ink="#0b0b0b", ink2="#52514e", muted="#898781", grid="#e1e0d9",
                        axis="#c3c2b7", main="#2a78d6", main2="#86b6ef", base="#c3c2b7"),
          "dark": dict(bg="#1a1a19", ink="#f0efec", ink2="#c3c2b7", muted="#898781", grid="#2c2c2a",
                       axis="#383835", main="#3987e5", main2="#184f95", base="#52514e")}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "svg.fonttype": "none"})


def frame(ax, t):
    ax.set_facecolor(t["bg"])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(t["axis"])
    ax.tick_params(colors=t["ink2"], length=0)
    ax.grid(axis="x", color=t["grid"], linewidth=0.8)
    ax.set_axisbelow(True)


def bars(ax, t, labels, values, colors, fmt):
    y = range(len(labels))[::-1]
    ax.barh(list(y), values, color=colors, height=0.62, edgecolor=t["bg"], linewidth=2)
    ax.set_yticks(list(y), labels, color=t["ink"])
    for yi, v in zip(y, values):
        ax.text(v + (0.004 if v >= 0 else -0.004), yi, fmt(v).replace("-", "\u2212"), va="center",
                ha="left" if v >= 0 else "right", color=t["ink2"], fontsize=10)
    ax.axvline(0, color=t["axis"], linewidth=1)


def title(fig, t, head, sub):
    fig.text(0.012, 0.95, head, color=t["ink"], fontsize=12.5, fontweight="bold", va="top")
    fig.text(0.012, 0.95 - 0.36 / fig.get_size_inches()[1], sub, color=t["ink2"], fontsize=10, va="top")


def main():
    d = pd.read_csv(ROOT / "results" / "h1_validation.csv").set_index("model")
    ladder = [("Control + knockdown only", "control + target knockdown", "base"),
              ("Mean response + knockdown", "mean response + target knockdown", "base"),
              ("v1: CD4+ T, X-Atlas, Feng", "Pararam v1 (CD4+ T, X-Atlas, Feng), x1", "main2"),
              ("v3: + K562 GWPS, x1", "v3 (4 sources, equal weights), x1", "main2"),
              ("v3: + scale x1.3 (final)", "v3, x1.3 (final)", "main")]
    full = d.loc["v3 (4 sources, equal weights), x1", "overall"]
    drops = [("CD4+ T", "v3 without CD4+ T, x1"), ("X-Atlas", "v3 without X-Atlas, x1"),
             ("Feng", "v3 without Feng, x1"), ("K562 GWPS", "Pararam v1 (CD4+ T, X-Atlas, Feng), x1")]
    for name, t in THEMES.items():
        fig, ax = plt.subplots(figsize=(8.4, 3.7), facecolor=t["bg"])
        frame(ax, t)
        bars(ax, t, [a for a, _, _ in ladder], [d.loc[k, "overall"] for _, k, _ in ladder],
             [t[c] for _, _, c in ladder], lambda v: f"{v:.3f}")
        ax.set_xlim(-0.1, 0.29)
        fig.tight_layout(rect=(0, 0, 1, 0.82))
        title(fig, t, "Overall score on held-out H1 cells, 100 targets",
              "0 = mean-response baseline, 1 = technical replicate; higher is better")
        fig.savefig(OUT / f"ladder_{name}.svg", facecolor=t["bg"])
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(8.4, 3.0), facecolor=t["bg"])
        frame(ax, t)
        vals = [d.loc[k, "overall"] - full for _, k in drops]
        bars(ax, t, [f"without {a}" for a, _ in drops], vals, [t["main"]] * len(drops), lambda v: f"{v:+.3f}")
        ax.set_xlim(-0.058, 0.006)
        fig.tight_layout(rect=(0, 0, 1, 0.78))
        title(fig, t, "Every source contributes: leave-one-source-out",
              f"Change in overall score against the full four-source model at x1 ({full:.3f})")
        fig.savefig(OUT / f"ablation_{name}.svg", facecolor=t["bg"])
        plt.close(fig)


if __name__ == "__main__":
    main()
