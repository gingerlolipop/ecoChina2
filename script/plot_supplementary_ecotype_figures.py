"""Render three ecotype figures from a results checkout of ecoChina2's clean branch.

Usage: python plot_supplementary_ecotype_figures.py PROJECT_ROOT FIGURE_DIRECTORY
Requires matplotlib, numpy, and pandas. Outputs are manuscript-ready vector PDFs.
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PERIODS = ["2011-2040", "2041-2070", "2071-2100"]
SCENARIOS = ["SSP245", "SSP585"]
NOVEL_COLOR = "#1A1A1A"
COMPARISONS = ["stable", "changed", "novel"]


def plot_matched(assessment, out):
    rows = pd.read_csv(assessment / "topk/tables/matched_change.csv")
    if set(rows.future_assignment_rule) != {"future-topk-own-suitability-v1"}:
        raise ValueError("Matched changes require the corrected future assignment rule.")
    if len(rows) != 90 or rows.duplicated(["ssp", "period", "k", "change_class"]).any():
        raise ValueError("Expected three change classes per period, scenario, and rank.")
    totals = rows.groupby(["ssp", "period", "k"]).area_km2.transform("sum")
    rows["area_pct"] = 100 * rows.area_km2 / totals
    colors = ["#2C7FB8", "#E69F00", NOVEL_COLOR]
    labels = ["Same ecotype", "Different current ecotype", "Novel Ecosystem"]
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42, "ps.fonttype": 42}):
        fig, axes = plt.subplots(2, 3, figsize=(10.2, 5.4), sharey=True)
        for i, ssp in enumerate(SCENARIOS):
            for j, k in enumerate([1, 3, 5]):
                ax = axes[i, j]
                data = rows.loc[rows.ssp.eq(ssp) & rows.k.eq(k)].pivot(
                    index="period", columns="change_class", values="area_pct"
                ).loc[PERIODS, COMPARISONS]
                bottom = np.zeros(len(PERIODS))
                for category, color, label in zip(COMPARISONS, colors, labels):
                    value = data[category].to_numpy()
                    ax.bar(range(3), value, bottom=bottom, color=color, width=.78, label=label)
                    bottom += value
                ax.set_title(f"{ssp}, Top-{k}", pad=5)
                ax.set_ylim(0, 100)
                ax.set_xticks(range(3), [p.replace("-", "–") for p in PERIODS], rotation=15)
                ax.set_yticks(range(0, 101, 20))
                if j == 0:
                    ax.set_ylabel("Comparison area (%)")
                ax.spines[["top", "right"]].set_visible(False)
                ax.tick_params(axis="both", width=.6)
        fig.subplots_adjust(left=.065, right=.995, top=.94, bottom=.18, wspace=.12, hspace=.43)
        handles, labels = axes[0, 0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False,
                   bbox_to_anchor=(.52, .015))
        fig.savefig(out / "matched_topk_repaired.pdf", bbox_inches="tight",
                    metadata={"Title": "Matched reference and future ecotype assignments"})
        plt.close(fig)


def plot_scarcity(assessment, out):
    data = pd.read_csv(assessment / "topk/tables/analogue_availability.csv")
    data["area_pct"] = 100 * data.area_below_km2 / data.total_area_km2
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, ssp in zip(axes, SCENARIOS):
        for count, color in zip([1, 3, 5], [NOVEL_COLOR, "#D55E00", "#0072B2"]):
            rows = data.loc[data.minimum_analogues.eq(count)].set_index("scenario")
            values = rows.loc[["normal"] + [period + ssp for period in PERIODS], "area_pct"]
            label = "0 suitable ecotypes" if count == 1 else f"Fewer than {count}"
            ax.plot(range(4), values, "-o", color=color, label=label)
        ax.set_xticks(range(4), ["Reference"] + [p.replace("-", "–") for p in PERIODS],
                      rotation=20)
        ax.set_title(ssp)
        ax.set_ylim(0, 100)
    axes[0].set_ylabel("Comparison area (%)")
    axes[1].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out / "analogue_scarcity_repaired.pdf", facecolor="white")
    plt.close(fig)


def plot_soil_gate(assessment, out):
    data = pd.read_csv(assessment / "soil_gate_sensitivity_common_domain.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, ssp in zip(axes, SCENARIOS):
        for period, color in zip(PERIODS, ["#56B4E9", "#0072B2", "#D55E00"]):
            rows = data.loc[data.scenario.eq(period + ssp)].sort_values("soil_gate")
            ax.plot(rows.soil_gate, 100 * rows["below_0.4_area_share"], "o-",
                    label=period, color=color)
        ax.axvline(.2, color="#888888", lw=.8, linestyle=":")
        ax.set(xlabel="Soil suitability gate", title=ssp, xticks=[0, .1, .2, .3, .4, .5])
        ax.legend(frameon=False)
    axes[0].set_ylabel("Novel Ecosystem area (%)")
    fig.tight_layout()
    fig.savefig(out / "soil_gate_common_domain_repaired.pdf", facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project_root", type=Path)
    parser.add_argument("figure_directory", type=Path)
    args = parser.parse_args()
    args.figure_directory.mkdir(parents=True, exist_ok=True)
    assessment = args.project_root / "assessment"
    plot_matched(assessment, args.figure_directory)
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "savefig.bbox": "tight"}):
        plot_scarcity(assessment, args.figure_directory)
        plot_soil_gate(assessment, args.figure_directory)


if __name__ == "__main__":
    main()
