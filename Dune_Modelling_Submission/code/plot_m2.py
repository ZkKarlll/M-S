"""Render M2 figures from Wolfram's equilibrium, trajectory and basin data."""

import csv
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch


ROOT = Path(__file__).resolve().parents[1]
NAVY = "#223246"
TEAL = "#00877F"
GOLD = "#B67518"
GREY = "#737E89"
GRID = "#E3E8ED"


def plot_pairs(ax, pairs, **kwargs):
    ax.plot(*zip(*pairs), **kwargs)


def label(ax, letter, heading):
    ax.set_title(f"{letter}.  {heading}", loc="left", color=NAVY, fontweight="bold")
    ax.grid(color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=NAVY)
    for side in ("bottom", "left"):
        ax.spines[side].set_color(GREY)


def plot_branches(ax, results):
    label(ax, "A", "Three-state equilibrium branches")
    curves = results["branchCurves"]
    critical, fold = results["criticalFlow"], results["foldFlow"]
    ax.axvspan(critical, fold, color=GOLD, alpha=0.10, linewidth=0)
    plot_pairs(ax, curves["stablePositive"], color=TEAL, lw=2.4, label="Stable positive")
    plot_pairs(ax, curves["unstablePositive"], color=GOLD, lw=1.8, ls="--", label="Unstable positive")
    plot_pairs(ax, curves["stableExtinction"], color=NAVY, lw=2.4, label="Stable extinction")
    plot_pairs(ax, curves["unstableExtinction"], color=GREY, lw=1.5, ls="--", label="Unstable extinction")
    ax.scatter([fold], [results["foldAdults"]], facecolors="white", edgecolors=GOLD, zorder=3)
    ax.set(xlabel="Ecological inflow q (m³/year)", ylabel="Equilibrium A (individuals)",
           xlim=(0, 3300), ylim=(-13, 442))
    ax.legend(loc="upper right", frameon=False, fontsize=10.5)


def plot_initial_conditions(ax, results):
    basin = results["basin"]
    label(ax, "B", "Two starting populations at q = 2,500")
    for example, colour in zip(basin["exampleTrajectories"], (GOLD, TEAL)):
        label_text = f"Initial A, T at {example['multiplier']:.0%} of equilibrium"
        plot_pairs(ax, example["example"], color=colour, label=label_text)
    ax.axvline(200, color=GREY, ls=":", lw=1.2, label="200-year evaluation")
    ax.axhline(40, color=GREY, ls="--", lw=1.0)
    ax.set(xlabel="Years after startup", ylabel="A (individuals)", xlim=(0, 4000),
           ylim=(-4, 151))
    ax.legend(loc="center right", frameon=False, fontsize=10.5)


def plot_basin(results):
    with (ROOT / "data" / "m2_basin.csv").open(encoding="utf-8", newline="") as stream:
        points = [(float(row["initial_A"]), float(row["initial_T"]), row["outcome"])
                  for row in csv.DictReader(stream)]
    colours = {"extinction": "#F1D8AA", "high": "#A9DDD5", "unresolved": "#C5CDD4"}
    categories = {outcome: number for number, outcome in enumerate(colours)}
    starts_a = sorted({a for a, _, _ in points})
    starts_t = sorted({t for _, t, _ in points})
    lookup = {(a, t): categories[outcome] for a, t, outcome in points}
    grid = np.array([[lookup[a, t] for a in starts_a] for t in starts_t])
    cmap = ListedColormap(list(colours.values()))
    norm = BoundaryNorm(np.arange(-0.5, len(colours) + 0.5), len(colours))
    high_a, high_t, initial_water = results["basinGrid"]["highEquilibrium"]

    figure, axes = plt.subplots(1, 2, figsize=(11.0, 4.0), layout="constrained")
    for axis, letter, title in zip(axes, "AB", ("Full grid", "Low-population region")):
        label(axis, letter, title)
        axis.pcolormesh(starts_a, starts_t, grid, cmap=cmap, norm=norm, shading="nearest")
        axis.plot([0, high_a], [0, high_t], color=NAVY, lw=1.2, ls="--", alpha=0.8,
                  label="Equal-fraction trials")
        axis.set(xlabel="Initial sandworms (individuals)", ylabel="Initial sandtrout (individuals)")
        axis.grid(False)

    axes[0].set(xlim=(0, high_a), ylim=(0, high_t))
    axes[1].set(xlim=(0, 55), ylim=(0, 40))
    fractions = (0.05, 0.10, 0.15, 0.20, 0.70)
    trials = {row["multiplier"]: row["outcome"] for row in results["basin"]["trials"]}
    trials[0.15] = results["basinGrid"]["extended15Percent"]["outcome"]
    trial_colours = {"near extinction": GOLD, "extinction": GOLD, "near positive": TEAL,
                     "high": TEAL, "unresolved": GREY}
    for fraction in fractions:
        point = (fraction * high_a, fraction * high_t)
        edge = trial_colours[trials[fraction]]
        axes[0].scatter(*point, facecolor="white", edgecolor=edge, linewidth=1.4, s=26, zorder=3)
        axis = axes[0]
        if fraction != 0.70:
            axis = axes[1]
            axis.scatter(*point, facecolor="white", edgecolor=edge, linewidth=1.4, s=26, zorder=3)
        annotation = f"{fraction:.0%}"
        offset = (3, 7)
        if fraction == 0.15:
            annotation += f" ({trials[fraction]})"
            offset = (5, -14)
        axis.annotate(annotation, point, xytext=offset, textcoords="offset points", fontsize=9)

    names = {"extinction": "Extinction", "high": "High equilibrium", "unresolved": "Unresolved"}
    handles = [Patch(facecolor=colour, edgecolor="none", label=names[outcome])
               for outcome, colour in colours.items() if results["basinGrid"]["counts"][outcome]]
    handles.append(axes[0].lines[0])
    figure.legend(handles=handles, loc="outside lower center", frameon=False,
                  ncols=len(handles), fontsize=10)
    figure.suptitle(f"M2 at q = 2,500 m³/year and initial free water = {initial_water:.2f} m³",
                    fontsize=13, color=NAVY)
    figure.savefig(ROOT / "figures" / "m2_basin.png", dpi=200)
    plt.close(figure)


def plot_staircase(ax, data, letter, thresholds, log_scale=False):
    label(ax, letter, f"{data['dwellYears']}-year holds")

    def pair(step):
        return (step["q"], step["end"][0])

    downs = data["down"]
    functional_floor = thresholds["functionalExtinctionFloor"]
    crossing_index = len(downs)
    if log_scale:
        crossing_index = next((i for i, step in enumerate(downs)
                               if step["minimumA"] < functional_floor), len(downs))

    plot_pairs(ax, [pair(step) for step in data["up"]], color=TEAL, lw=2,
               marker="o", ms=3, label="Increasing q")
    return_points = [pair(data["up"][-1])] + [pair(step) for step in downs[:crossing_index]]
    dwell_end_markers = list(range(len(return_points)))
    if crossing_index < len(downs):
        crossing_q = downs[crossing_index]["q"]
        return_points.extend([(crossing_q, return_points[-1][1]), (crossing_q, functional_floor)])
    plot_pairs(ax, return_points, color=GOLD, lw=1.8, marker="s", ms=3, ls="--",
               markevery=dwell_end_markers, label="Decreasing q")
    design_floor = thresholds["adultThreshold"]
    ax.axhline(design_floor, color=GREY, ls=":", lw=1.2, label=f"Design floor A = {design_floor:g}")
    ax.set(xlabel="Ecological inflow q (m³/year)", ylabel="Dwell-end A (individuals)",
           xlim=(1250, 3150))
    if log_scale:
        ax.axhline(functional_floor, color=NAVY, ls="--", lw=1.2,
                   label=f"Functional floor A = {functional_floor:g}")
        if crossing_index < len(downs):
            ax.scatter(crossing_q, functional_floor, marker="x",
                       color=GOLD, s=43, linewidths=1.9, zorder=5, label="First within-step crossing")
            ax.annotate(f"q = {crossing_q:,}", (crossing_q, functional_floor), xytext=(7, 5),
                        textcoords="offset points", color=NAVY, fontsize=9.7)
        ax.set_yscale("log")
        ax.set_ylim(functional_floor / 1.8, 450)
        ax.legend(loc="center left", bbox_to_anchor=(0.015, 0.36), frameon=False, fontsize=9.7)
    else:
        ax.set_ylim(0, 360)
        ax.legend(loc="upper right", frameon=False, fontsize=10.5)


def main():
    with (ROOT / "data" / "m2_results.json").open(encoding="utf-8") as stream:
        results = json.load(stream)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12,
                         "axes.labelcolor": NAVY, "text.color": NAVY})
    branches_figure, branch_axes = plt.subplots(1, 2, figsize=(11.0, 3.7), layout="constrained")
    plot_branches(branch_axes[0], results)
    plot_initial_conditions(branch_axes[1], results)
    branches_figure.savefig(ROOT / "figures" / "m2_branch.png", dpi=200)
    plt.close(branches_figure)

    plot_basin(results)

    ramp_figure, ramp_axes = plt.subplots(1, 2, figsize=(11.0, 3.7), layout="constrained")
    plot_staircase(ramp_axes[0], results["staircases"][0], "A", results["assumptions"])
    plot_staircase(ramp_axes[1], results["staircases"][1], "B", results["assumptions"], log_scale=True)
    ramp_figure.savefig(ROOT / "figures" / "m2_ramp.png", dpi=200)
    plt.close(ramp_figure)


if __name__ == "__main__":
    main()
