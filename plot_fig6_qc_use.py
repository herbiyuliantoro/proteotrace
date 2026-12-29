#!/usr/bin/env python3
"""Figure 6: matching over time, swap detection by visit count, and comparison
with other methods in PXD004242.

A  AUC by interval between visits, including pairs that span the weight-loss
   intervention (200 run selections)
B  detection of simulated label exchanges by the released tool against the
   number of visits per donor: exchanged runs flagged, runs of uninvolved
   donors flagged, and other runs of the involved donors flagged
C  exchanged runs detected at a cutoff that flags 5% of runs from donors
   without exchanges: ProteoTrace, standard correlation of run-centered values
   (default and 70% panels) and our implementation of the Geyer et al.
   approach, with one run per sample or technical runs averaged, on the
   deposited intensities and the PXD021677 reanalysis (Table S12)
"""
from __future__ import annotations

import argparse
from pathlib import Path

import proteotrace_style as S

S.apply()

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import figure_data as D


def draw_time(ax, summary: dict, reference: float) -> None:
    gaps = sorted(int(k[4:-4]) for k in summary
                  if k.startswith("gap_") and k.endswith("_auc") and k[4:-4].isdigit())
    stats = [summary[f"gap_{g}_auc"] for g in gaps]
    x = np.asarray(gaps, dtype=float)
    y = np.asarray([s["median"] for s in stats])
    low = y - np.asarray([s["q025"] for s in stats])
    high = np.asarray([s["q975"] for s in stats]) - y
    ax.errorbar(x, y, yerr=np.vstack([low, high]), fmt="o", color=S.AQUA, ecolor=S.AQUA,
                linewidth=1.1, markersize=3.0, elinewidth=0.7, capsize=2, zorder=3)

    for key, position in (("pre_to_post", -14.0), ("post_only", -5.0)):
        s = summary[f"gap_{key}_auc"]
        med = s["median"]
        ax.errorbar(position, med, yerr=[[med - s["q025"]], [s["q975"] - med]],
                    fmt="o", color=S.INK, ecolor=S.INK, markersize=3.0,
                    elinewidth=0.7, capsize=2, zorder=3)
        ax.text(position, s["q025"] - 0.003, f"{med:.3f}", ha="center", va="top",
                fontsize=9, color=S.INK, fontweight="bold")
    ax.axvline(-1.0, color=S.GRID, linewidth=0.8, zorder=1)

    ax.axhline(reference, color=S.MUTED, linewidth=0.8, linestyle=(0, (3, 2)), zorder=2)
    ax.text(63, 0.902, f"Dashed line: PXD001064 ({reference:.3f})", ha="right",
            va="bottom", fontsize=7.5, color=S.MUTED)
    shown = [4, 13, 26, 39, 52, 60]
    ax.set_xticks([-14, -5] + shown, ["Across\ndiet", "After\ndiet"] + [str(v) for v in shown])
    ax.set_xlim(-19, 64)
    ax.set_ylim(0.90, 1.0)
    ax.set_xlabel("Interval between visits (weeks)")
    ax.set_ylabel("AUC")
    S.head(ax, "A", "AUC by interval\nbetween visits")


def draw_swap(ax, curve: dict) -> None:
    rows = curve["rows"]
    visits = np.asarray([row["n_visits"] for row in rows], dtype=float)
    # values at line ends; series identified in the legend
    series = [("sensitivity", S.AQUA, "Swapped runs (sensitivity)", None),
              ("flagged_collateral", S.ORANGE, "Other runs of swapped donors", 0.10),
              ("flagged_uninvolved", S.BLUE, "Unaffected runs (false positives)", -0.005)]
    handles = []
    for key, colour, label, label_y in series:
        med = np.asarray([row[key]["mean"] for row in rows])
        low = med - np.asarray([row[key]["q025"] for row in rows])
        high = np.asarray([row[key]["q975"] for row in rows]) - med
        ax.errorbar(visits, med, yerr=np.vstack([low, high]), fmt="-o", color=colour,
                    ecolor=colour, markersize=3.0, linewidth=1.1, elinewidth=0.7,
                    capsize=2, zorder=3)
        ax.text(visits[-1] + 0.25, med[-1] if label_y is None else label_y,
                f"{med[-1]:.3f}", ha="left", va="center", fontsize=8.5, color=S.INK)
        handles.append(Line2D([], [], marker="o", color=colour, markersize=3.0,
                              linewidth=1.1, label=label))
    ax.legend(handles=handles, loc="center right", bbox_to_anchor=(1.0, 0.55))

    ax.set_xlim(1.6, 8.0)
    ax.set_ylim(-0.05, 1.04)
    ax.set_xticks(np.arange(2, 8), [str(v) for v in range(2, 8)])
    ax.set_xlabel("Visits per donor")
    ax.set_ylabel("Fraction flagged as swap")
    S.head(ax, "B", "Flag rates by\nnumber of visits")


COMPARISON = (("proteotrace", "ProteoTrace", S.AQUA),
              ("run_centered", "Standard correlation, default panel", "#7d5bbf"),
              ("run_centered_70", "Standard correlation, 70% panel", "#e0a526"),
              ("geyer_70", "Geyer et al. approach", "#c94f7c"))


def comparison_rates(root: Path) -> list[tuple[str, dict]]:
    """Detection at 5% false flags for each setting of Table S12."""
    out = []
    for level in ("run", "sample"):
        for study in ("PXD004242", "PXD021677"):
            res = D.load_json(root / f"data/{study}/{study}_method_comparison_{level}.json")
            sim = (res["rotation"] if level == "run" else res)["simulation"]
            out.append((f"{level}/{study}", {m: 100 * sim[m]["detection_at_0.05"] for m, _, _ in COMPARISON}))
    return out


def draw_compare(ax, rates: list[tuple[str, dict]]) -> None:
    width = 0.19
    centres = np.array([0.0, 1.0, 2.5, 3.5])
    for k, (key, label, colour) in enumerate(COMPARISON):
        x = centres + (k - 1.5) * width
        y = np.array([r[key] for _, r in rates])
        ax.bar(x, y, width=width * 0.92, color=colour, label=label, zorder=3)
        for xi, yi in zip(x, y):
            ax.text(xi, yi + 1.2, f"{yi:.0f}", ha="center", va="bottom", fontsize=7,
                    color=S.INK, fontweight="bold" if key == "proteotrace" else "normal")
    ax.set_xticks(centres, ["Deposited\n(PXD004242)", "Reanalysis\n(PXD021677)"] * 2)
    ax.tick_params(axis="x", length=0)
    for start, stop, text in ((-0.45, 1.45, "One run per sample"),
                              (2.05, 3.95, "Technical runs averaged")):
        ax.annotate("", xy=(start, -0.185), xytext=(stop, -0.185), xycoords=("data", "axes fraction"),
                    textcoords=("data", "axes fraction"),
                    arrowprops=dict(arrowstyle="-", color=S.MUTED, linewidth=0.8))
        ax.text((start + stop) / 2, -0.205, text, transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=8.5, color=S.INK, fontweight="bold")
    ax.axvline(1.75, color=S.GRID, linewidth=0.8, zorder=1)
    ax.set_xlim(-0.6, 4.1)
    ax.set_ylim(0, 108)
    ax.set_yticks(range(0, 101, 20))
    ax.set_ylabel("Exchanged runs detected (%)")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=4, frameon=False,
              handlelength=1.2, columnspacing=1.4, fontsize=7.5, borderaxespad=0.2)
    ax.text(0, 1, "C", transform=S._offset(ax, -30.0, 24.0), fontsize=11, fontweight="bold",
            color=S.INK, va="baseline", ha="left")
    ax.text(0, 1, "Comparison with other methods at 5% false flags", transform=S._offset(ax, 0.0, 24.0),
            fontsize=9, fontweight="bold", color=S.INK, va="baseline", ha="left")


def make_figure(root: Path, out_dir: Path):
    external = D.pxd004242(root)
    reference = D.load_json(root / "data/PXD001064_primary.json")[
        "estimands"]["primary_unrelated_cross_batch"]["corrected"]["auc"]
    fig = plt.figure(figsize=(S.WIDTH_2COL, 150 * S.MM))
    top = fig.add_gridspec(1, 2, width_ratios=[1.18, 1.0], wspace=0.26,
                           left=0.072, right=0.985, top=0.92, bottom=0.585)
    bottom = fig.add_gridspec(1, 1, left=0.072, right=0.985, top=0.39, bottom=0.115)
    draw_time(fig.add_subplot(top[0, 0]), external["primary"]["summary"], reference)
    draw_swap(fig.add_subplot(top[0, 1]), external["visit_curve"])
    draw_compare(fig.add_subplot(bottom[0, 0]), comparison_rates(root))
    return S.save(fig, out_dir, "fig6_qc_use")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--out-dir", type=Path, default=Path("figures"))
    args = parser.parse_args()
    for path in make_figure(args.root, args.out_dir):
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
