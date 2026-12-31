#!/usr/bin/env python3
# OtoQuant Ion. Copyright (C) 2026 Yash Desale (OtoQuant Labs), https://www.otoquant.com. See LICENSE.
"""Draw docs/figures/*.svg and *.png from the raw counts in study/results-hp/. Needs matplotlib.

python scripts/leakage_charts.py
"""

from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter

from leakage_report import ARMS, DISTANCES, MIN_ERRORS, ROOT, load, ratio, wilson

OUT = ROOT / "docs" / "figures"
# colour-blind checked set; every arm also has its own marker, line style and written label
STYLE = {
    "full": ("#2a6fdb", "o", "-"),
    "full_lru": ("#d55e00", "s", "--"),
    "gate_leak_only": ("#009e73", "D", "-."),
    "leak_as_depol": ("#b0398f", "^", ":"),
    "pauli_only": ("#8a6d00", "P", (0, (5, 1, 1, 1, 1, 1))),
}
SHIFT = dict(zip(ARMS, (-0.24, -0.12, 0.0, 0.12, 0.24)))  # so that near-equal points stay visible
INK, GRID = "#222222", "#dddddd"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.edgecolor": "#888888",
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "svg.hashsalt": "oq",
        "svg.fonttype": "path",
    }
)


def frame(ax, title):
    ax.set_title(title, loc="left", fontsize=11)
    ax.set_yscale("log")
    ax.set_xticks(DISTANCES)
    ax.set_xlim(2.5, 11.5)
    ax.set_xlabel("code distance d")
    ax.grid(axis="y", color=GRID, linewidth=0.7)
    ax.spines[["top", "right"]].set_visible(False)


def sign(fig):
    """The mark, the name and the address in the lower right corner."""
    width, height = fig.get_size_inches()
    size = 0.3
    ax = fig.add_axes((1 - (size + 0.08) / width, 0.04 / height, size / width, size / height))
    ax.imshow(plt.imread(ROOT / "docs" / "brand" / "mark.png"))
    ax.axis("off")
    fig.text(
        1 - (size + 0.14) / width,
        0.19 / height,
        "OtoQuant Labs  www.otoquant.com",
        fontsize=8.5,
        ha="right",
        va="center",
    )


def error_figure(c):
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.6), sharey=True)
    for ax, basis in zip(axes, "zx"):
        frame(ax, "%s basis" % basis.upper())
        for arm in ARMS:
            colour, marker, line = STYLE[arm]
            x, y, low, high, bx, by = [], [], [], [], [], []
            for d in DISTANCES:
                k, n = c[d, basis, arm]
                lo, hi = wilson(k, n)
                if k < MIN_ERRORS:
                    bx.append(d + SHIFT[arm])
                    by.append(hi)
                else:
                    x.append(d + SHIFT[arm])
                    y.append(k / n)
                    low.append(k / n - lo)
                    high.append(hi - k / n)
            ax.errorbar(
                x,
                y,
                yerr=[low, high],
                color=colour,
                marker=marker,
                linestyle=line,
                linewidth=1.6,
                markersize=5.5,
                capsize=2.5,
                label=arm,
            )
            if bx:  # upper bounds: hollow, not joined to the line
                ax.plot(
                    bx,
                    by,
                    linestyle="none",
                    marker="v",
                    markersize=8,
                    markerfacecolor="white",
                    markeredgecolor=colour,
                    markeredgewidth=1.6,
                )
    axes[0].set_ylabel("logical error rate per shot (d rounds)")
    bottom = 4e-8
    axes[0].set_ylim(bottom, 6e-3)
    # every line is named at its right-hand end; heights are spread so the names do not touch
    heights = {
        "z": {
            "full": 2.9e-5,
            "full_lru": 2.5e-6,
            "gate_leak_only": 6.5e-7,
            "leak_as_depol": 2.8e-7,
            "pauli_only": 1.1e-7,
        },
        "x": {
            "full": 4.2e-5,
            "full_lru": 1.6e-5,
            "gate_leak_only": 6.2e-6,
            "pauli_only": 2.6e-6,
            "leak_as_depol": 5.4e-7,
        },
    }
    for ax, basis in zip(axes, "zx"):
        ax.set_xlim(2.5, 14.6)
        for arm, ty in heights[basis].items():
            k, n = c[11, basis, arm]
            end = k / n if k >= MIN_ERRORS else wilson(k, n)[1]
            ax.annotate(
                arm,
                xy=(11 + SHIFT[arm], end),
                xytext=(11.8, ty),
                color=INK,
                fontsize=8.5,
                va="center",
                arrowprops=dict(arrowstyle="-", color=STYLE[arm][0], linewidth=0.9, shrinkA=1, shrinkB=5),
            )
        ax.spines["bottom"].set_bounds(2.5, 11.5)
    handles, labels = axes[0].get_legend_handles_labels()
    from matplotlib.lines import Line2D

    handles.append(
        Line2D([], [], linestyle="none", marker="v", markerfacecolor="white", markeredgecolor=INK, markersize=8)
    )
    labels.append("upper bound (under %d errors)" % MIN_ERRORS)
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.055, 1, 0.9))
    fig.text(
        0.01,
        0.012,
        "A skipped gate does not damage the partner; no seepage; not a prediction for Helios.",
        fontsize=8.5,
    )
    sign(fig)
    return fig


def ratio_figure(c):
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.0), sharey=True)
    for ax, other, title in (
        (axes[0], "pauli_only", "full / pauli_only\n(full model relative to Pauli-only replacement)"),
        (axes[1], "full_lru", "full / full_lru\n(above 1: the reset helps)"),
    ):
        frame(ax, title)
        ax.axhline(1, color=INK, linewidth=1.0)
        for basis, colour, marker, line, shift in (
            ("z", "#2a6fdb", "o", "-", -0.08),
            ("x", "#d55e00", "s", "--", 0.08),
        ):
            pts = [(d, ratio(c[d, basis, "full"], c[d, basis, other])) for d in DISTANCES]
            pts = [(d + shift, r) for d, r in pts if r]
            ax.errorbar(
                [p[0] for p in pts],
                [p[1][0] for p in pts],
                yerr=[[p[1][0] - p[1][1] for p in pts], [p[1][2] - p[1][0] for p in pts]],
                color=colour,
                marker=marker,
                linestyle=line,
                linewidth=1.8,
                markersize=6,
                capsize=3,
                label="%s basis" % basis.upper(),
            )
            d, r = pts[-1]
            ax.annotate(
                "%s basis" % basis.upper(), xy=(d, r[0]), xytext=(8, -3), textcoords="offset points", fontsize=9
            )
    axes[0].set_ylim(0.3, 250)
    axes[0].set_xlim(2.5, 12.6)
    axes[1].set_xlim(2.5, 12.6)
    for ax in axes:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))
        ax.yaxis.set_minor_formatter(NullFormatter())
    axes[0].set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100, 200])
    axes[0].set_ylabel("ratio of logical error rates (log scale)")
    k = c[11, "z", "pauli_only"][0]
    axes[0].annotate("Z, d = 11: no ratio\n(pauli_only: %d error)" % k, xy=(11, 0.42), fontsize=8.5, ha="center")
    k9 = c[9, "z", "pauli_only"][0]
    axes[0].annotate(
        "on %d errors" % k9,
        xy=(9.2, ratio(c[9, "z", "full"], c[9, "z", "pauli_only"])[0]),
        xytext=(-68, 6),
        textcoords="offset points",
        fontsize=8.5,
    )
    fig.tight_layout(rect=(0, 0.055, 1, 1))
    fig.text(
        0.01,
        0.012,
        "95 % intervals. A skipped gate does not damage the partner; no seepage; not a prediction for Helios.",
        fontsize=8.5,
    )
    sign(fig)
    return fig


def main() -> int:
    c = load()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, fig in (("logical-error", error_figure(c)), ("ratios", ratio_figure(c))):
        fig.savefig(OUT / (name + ".png"), dpi=200, metadata={"Software": None})
        fig.savefig(OUT / (name + ".svg"), metadata={"Date": None, "Creator": None})
        svg = OUT / (name + ".svg")
        svg.write_text(
            "\n".join(x.rstrip() for x in svg.read_text(encoding="utf-8").splitlines()) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        plt.close(fig)
        print("wrote docs/figures/%s.png and .svg" % name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
