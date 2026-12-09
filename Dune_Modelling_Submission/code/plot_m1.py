"""Render M1 report figures from Wolfram-exported numerical results."""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy.integrate import solve_ivp


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
NAVY = "#192F4D"
TEAL = "#087975"
GOLD = "#A96817"
RED = "#AB4449"
MUTED = "#617284"
GRID = "#E1E6EB"
FLOWS = (0, 1200, 1500, 2500)
COLOURS = dict(zip(FLOWS, (NAVY, TEAL, GOLD, RED)))


def read_trajectories():
    trajectories = {flow: [] for flow in FLOWS}
    with (DATA / "m1_trajectories.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            trajectories[int(row["q_m3_per_year"])].append(
                [float(row[column]) for column in ("year", "A_individuals", "T_individuals")]
            )
    return {flow: np.array(points) for flow, points in trajectories.items()}


def check_trajectories(trajectories, summary):
    parameters = summary["parameters"]
    rtol, atol = 1e-10, 1e-12
    d_plankton = parameters["kP"] + parameters["muP"]
    d_trout = parameters["kT"] + parameters["muT"]
    gamma = parameters["kT"] * np.exp(-parameters["muI"] * parameters["tau"])

    def rhs(_time, state, flow):
        adult, trout = state
        water = (flow + parameters["r0"]) / parameters["lambda"]
        death = parameters["muA"] + parameters["alpha"] * water
        plankton = parameters["b"] * adult / (d_plankton + parameters["c"] * adult)
        return gamma * trout - death * adult, parameters["kP"] * plankton - d_trout * trout

    cases = []
    for flow, trajectory in trajectories.items():
        times = trajectory[:, 0]
        solution = solve_ivp(rhs, (times[0], times[-1]), summary["baseline_initial"],
                            args=(flow,), t_eval=times, method="DOP853", rtol=rtol, atol=atol)
        if not solution.success:
            raise RuntimeError(f"DOP853 comparison failed at q={flow}: {solution.message}")
        maximum = float(np.max(np.abs(solution.y.T - trajectory[:, 1:])))
        cases.append({"q_m3_per_year": flow, "maximum_sample_difference_individuals": maximum})

    result = {
        "comparison": "Wolfram NDSolveValue vs independent SciPy DOP853",
        "solver": {"rtol": rtol, "atol": atol},
        "cases": cases,
    }
    (DATA / "m1_crosscheck.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    maximum = max(case["maximum_sample_difference_individuals"] for case in cases)
    print(f"Maximum cross-solver sample difference: {maximum:.3e} individuals over {len(cases)} cases")


def save(figure, filename):
    figure.savefig(FIGURES / filename, dpi=240, bbox_inches="tight", pad_inches=.12)
    plt.close(figure)


def label_panel(axis, letter, label):
    axis.set_title(f"{letter}   {label}", loc="left", fontweight="bold", pad=10)


def configure_axis(axis):
    axis.set_axisbelow(True)
    axis.grid(axis="y", color=GRID, lw=.65)
    axis.spines[["top", "right"]].set_visible(False)
    axis.tick_params(length=3, color=MUTED)


def plot_dynamics(trajectories, summary):
    figure, axes = plt.subplots(1, 2, figsize=(8.4, 3.3))
    for axis, column, letter, label in zip(
        axes, (1, 2), ("A", "B"), ("Sandworms", "Sandtrout")
    ):
        configure_axis(axis)
        label_panel(axis, letter, label)
        for flow, trace in trajectories.items():
            axis.plot(trace[:, 0], trace[:, column], color=COLOURS[flow], lw=2.1)
        axis.set(xlim=(0, summary["H_years"]), ylim=(0, None),
                 xlabel="Years after inflow starts", ylabel="Population (individuals)")
    axes[0].axhline(summary["A_min"], color=MUTED, ls="--", lw=1)
    axes[0].text(4, summary["A_min"] + 5, "40-individual floor", color=MUTED, fontsize=8)
    handles = [Line2D([], [], color=COLOURS[q], lw=2.3, label=f"{q:,}") for q in FLOWS]
    figure.legend(handles=handles, loc="lower center", ncols=4, bbox_to_anchor=(.5, -.01),
                  title="Ecological inflow q (m³/year)", fontsize=9)
    figure.subplots_adjust(bottom=.27, wspace=.33)
    save(figure, "m1_dynamics.png")


def plot_phase_and_branch(trajectories, summary):
    figure, axes = plt.subplots(2, 2, figsize=(8.4, 6.7))
    parameters, rates = summary["parameters"], summary["derived_rates_at_q0"]
    beta, gamma = rates["beta"], rates["gamma"]
    d_trout, scale_adult = rates["dT"], rates["AScale"]
    floor = summary["A_min"]
    threshold = summary["q_transcritical"]
    phase_flows = (0, 1500, 2500)
    plain_adult = np.linspace(0, 220, 150)
    grid_adult, grid_trout = np.meshgrid(np.linspace(8, 216, 12), np.linspace(6, 121, 10))
    cases = {case["q"]: case for case in summary["cases"]}
    for axis, flow, letter in zip(axes.flat, phase_flows, "ABC"):
        configure_axis(axis)
        label_panel(axis, letter, f"q = {flow:,} m³/year")
        death = parameters["muA"] + parameters["alpha"] * cases[flow]["water"]
        change_adult = gamma * grid_trout - death * grid_adult
        change_trout = beta * grid_adult / (1 + grid_adult / scale_adult) - d_trout * grid_trout
        speed = np.maximum(np.hypot(change_adult, change_trout), np.finfo(float).eps)
        axis.quiver(grid_adult, grid_trout, change_adult / speed, change_trout / speed,
                    color="#CED6DD", angles="xy", scale=28, width=.003)
        axis.plot(plain_adult, death / gamma * plain_adult, color=GOLD, ls="--")
        axis.plot(plain_adult, beta / d_trout * plain_adult / (1 + plain_adult / scale_adult),
                  color=MUTED, ls="--")
        trace = trajectories[flow]
        axis.plot(trace[:, 1], trace[:, 2], color=TEAL, lw=2.1)
        axis.scatter(*trace[0, 1:], marker="o", facecolors="white", edgecolors=TEAL,
                     s=44, linewidths=1.45, zorder=5)
        axis.scatter(*cases[flow]["attracting_equilibrium"], color=NAVY, s=20, zorder=6)
        if flow < threshold:
            axis.scatter(0, 0, marker="x", color=RED, s=34, zorder=6)
        axis.set(xlim=(-5, 220), ylim=(-3, 125), xlabel="Sandworms A (individuals)",
                 ylabel="Sandtrout T (individuals)")

    axis = axes[1, 1]
    configure_axis(axis)
    label_panel(axis, "D", "Transcritical bifurcation")
    flow_range = np.linspace(0, threshold, 180)
    death = parameters["muA"] + parameters["alpha"] * (
        flow_range + parameters["r0"]
    ) / parameters["lambda"]
    branch = scale_adult * (beta * gamma / (d_trout * death) - 1)
    axis.plot(flow_range, branch, color=TEAL, lw=2.1)
    axis.plot([0, threshold], [0, 0], color=RED, ls="--", lw=1.8)
    axis.plot([threshold, 3000], [0, 0], color=NAVY, lw=2)
    axis.axhline(floor, color=MUTED, ls=":", lw=1)
    inflow_floor = summary["q_lower"]
    axis.axvline(inflow_floor, color=MUTED, ls=":", lw=1)
    axis.annotate(f"q = {inflow_floor:,.0f}", (inflow_floor, 174), xytext=(5, 0),
                  textcoords="offset points", color=MUTED, fontsize=9)
    axis.annotate(f"A = {floor:g}", (2970, floor), xytext=(-3, 4),
                  textcoords="offset points", ha="right", color=MUTED, fontsize=9)
    axis.scatter(threshold, 0, marker="D", facecolors="white", edgecolors=NAVY, s=25, zorder=5)
    axis.annotate(f"{threshold:,.0f}", (threshold, 0), xytext=(8, 13),
                  textcoords="offset points", fontsize=9)
    axis.set(xlim=(0, 3000), ylim=(-8, 208), xlabel="Ecological inflow q (m³/year)",
             ylabel="Equilibrium A (individuals)")
    legend = [
        Line2D([], [], ls="--", color=GOLD, label="dA/dt = 0"),
        Line2D([], [], ls="--", color=MUTED, label="dT/dt = 0"),
        Line2D([], [], color=TEAL, label="Trajectory / positive branch"),
        Line2D([], [], marker="o", ls="", color=NAVY, label="Stable point"),
        Line2D([], [], ls="--", color=RED, label="Unstable extinction"),
        Line2D([], [], marker="o", markerfacecolor="white", ls="", color=TEAL, label="Common start"),
    ]
    figure.legend(handles=legend, loc="lower center", ncols=3, fontsize=9,
                  bbox_to_anchor=(.5, -.015))
    figure.subplots_adjust(bottom=.14, wspace=.34, hspace=.47)
    save(figure, "m1_phase_and_branch.png")


def plot_ensemble(summary):
    groups = ("parameters", "initial populations")
    by_group = {(group, q): [] for group in groups for q in FLOWS[1:]}
    with (DATA / "m1_ensemble.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["group"], int(row["q_m3_per_year"])
            by_group[key].append(float(row["minimum_A"]))
    figure, axes = plt.subplots(1, 2, figsize=(8.4, 3.35), sharey=True)
    max_observation = max(max(values) for values in by_group.values())
    for axis, group, letter, title in zip(
        axes, groups, "AB", ("Parameter uncertainty", "Initial population uncertainty")
    ):
        configure_axis(axis)
        label_panel(axis, letter, title)
        for position, flow in enumerate(FLOWS[1:], 1):
            observed = by_group[group, flow]
            offset = .44 * ((np.arange(len(observed)) * np.sqrt(2)) % 1 - .5)
            axis.scatter(position + offset, observed, alpha=.39, s=11, color=COLOURS[flow])
            axis.plot([position - .26, position + .26], [np.median(observed)] * 2,
                      color=COLOURS[flow], lw=2.2)
        axis.axhline(summary["A_min"], color=MUTED, ls="--", lw=1)
        axis.set(xlim=(.55, 3.45), ylim=(0, 1.07 * max_observation),
                 xticks=[1, 2, 3], xticklabels=[f"{q:,}" for q in FLOWS[1:]],
                 xlabel="Ecological inflow q (m³/year)")
    axes[0].set_ylabel("Minimum A (individuals)")
    figure.subplots_adjust(bottom=.18, wspace=.16)
    save(figure, "m1_ensemble.png")


def main():
    FIGURES.mkdir(exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.labelcolor": NAVY,
        "axes.edgecolor": MUTED, "xtick.color": NAVY, "ytick.color": NAVY,
        "text.color": NAVY, "legend.frameon": False,
    })
    summary = json.loads((DATA / "m1_summary.json").read_text())
    trajectories = read_trajectories()
    check_trajectories(trajectories, summary)
    plot_dynamics(trajectories, summary)
    plot_phase_and_branch(trajectories, summary)
    plot_ensemble(summary)


if __name__ == "__main__":
    main()
