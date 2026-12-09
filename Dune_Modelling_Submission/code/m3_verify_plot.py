"""Independently check the Wolfram M3 trajectories and render the report figures.

Run after DuneM3 RunStudy with Python 3, NumPy, SciPy and Matplotlib.
"""

from csv import DictReader
from pathlib import Path
from time import perf_counter
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.integrate import solve_ivp


TAU = 6.0
SURVIVAL = np.exp(-0.04 * TAU)
WORM_RECRUITMENT = SURVIVAL * 0.05

# Recalculate the exact-parameter equilibrium independently of the CSV.
WORM_PRE = (
    2500 * SURVIVAL - 800
    + np.sqrt((800 - 2500 * SURVIVAL) ** 2 - 12 * (40000 - 100000 * SURVIVAL))
) / 6
PLANKTON_PRE = 20 * WORM_PRE / (1 + 0.005 * WORM_PRE)
TROUT_PRE = 0.05 * PLANKTON_PRE
DORMANT_PRE = 0.05 * TROUT_PRE * (1 - SURVIVAL) / 0.04
WATER_PRE = 1000 / (5 + 0.1 * TROUT_PRE)
SCALE = np.array([PLANKTON_PRE, TROUT_PRE, DORMANT_PRE, WORM_PRE, WATER_PRE])

SOLVER_KWARGS = dict(method="Radau", rtol=1e-10, atol=1e-12, max_step=0.25, dense_output=True)


def read_trajectories(path):
    grouped = {}
    with path.open(encoding="utf-8", newline="") as source:
        for row in DictReader(source):
            values = [float(row["time_years"]), float(row["input_m3_per_year"])]
            values.extend(float(row[key]) if row[key] else np.nan for key in ("P", "T", "I", "A", "E"))
            grouped.setdefault(row["case"], []).append(values)
    return {label: np.array(rows) for label, rows in grouped.items()}


def independent_solution(times, model, mean_q, amplitude, period):
    """Solve in pre-intervention scales, with prior segments as the DDE history."""
    delayed = model == "Delay"
    segments = []

    def past_trout(time):
        if time <= 0:
            return 1.0
        # On a segment boundary either interpolant gives the same stock.
        segment = min(int(time / TAU), len(segments) - 1)
        return float(segments[segment](time)[1])

    def scaled_rhs(time, scaled):
        plankton, trout, dormant, worm, water = scaled * SCALE
        inflow = mean_q * (1 + amplitude * np.sin(2 * np.pi * time / period))
        adult_inflow = WORM_RECRUITMENT * (TROUT_PRE * past_trout(time - TAU) if delayed else trout)
        plankton_qs = 20 * worm / (1 + 0.005 * worm)
        plankton_used = plankton_qs if model == "M2" else plankton
        return np.array([
            0.0 if model == "M2" else 20 * worm - (1 + 0.005 * worm) * plankton,
            0.01 * plankton_used - 0.2 * trout,
            0.05 * trout - adult_inflow - 0.04 * dormant if delayed else 0.0,
            adult_inflow - (0.01 + 0.00005 * water) * worm,
            inflow + 1000 - (5 + 0.1 * trout) * water,
        ]) / SCALE

    end = float(times[-1])
    step = TAU if delayed else end
    current = np.ones(5)
    for start in np.arange(0.0, end, step):
        solution = solve_ivp(scaled_rhs, (start, min(start + step, end)), current, **SOLVER_KWARGS)
        if not solution.success:
            raise RuntimeError(solution.message)
        segments.append(solution.sol)
        current = solution.y[:, -1]

    states = np.array([segments[min(int(time / step), len(segments) - 1)](time) for time in times])
    states *= SCALE
    if model == "M2":
        states[:, 0] = 20 * states[:, 3] / (1 + 0.005 * states[:, 3])
    if not delayed:
        states[:, 2] = np.nan
    return states


COLORS = {
    "M2": "#1b3753", "Instant": "#68788a", "Delay": "#0c716e", "Seasonal": "#b16022",
}
LINE_STYLES = {"M2": "-", "Instant": "--", "Delay": "-.", "Seasonal": "-"}
LABELS = {"M2": "M2", "Instant": "Dynamic P", "Delay": "Six-year delay", "Seasonal": "20-year input"}


def frame(axis):
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(True, alpha=0.26, color="#9baab8", linewidth=0.7)
    axis.set_axisbelow(True)


def mechanism_plot(grouped, out):
    fig, axes = plt.subplots(2, 2, figsize=(10.3, 5.1), sharex=True, layout="constrained")
    for column, flow in enumerate((1500, 2500)):
        upper, lower = axes[:, column]
        base = grouped[f"M2-q{flow}"]
        for label, color in COLORS.items():
            states = grouped[f"{label}-q{flow}"]
            upper.plot(states[:, 0], states[:, 5], linewidth=1.65, color=color,
                       linestyle=LINE_STYLES[label], label=LABELS[label])
            lower.plot(states[:, 0], states[:, 5] - base[:, 5], linewidth=1.65, color=color,
                       linestyle=LINE_STYLES[label])
        upper.set_title(f"Mean ecological inflow = {flow:,} m³/year", loc="left", fontweight="semibold")
        lower.set_xlabel("Years since irrigation began")
        frame(upper)
        frame(lower)
    axes[0, 0].set_ylabel("Worms A (individuals)")
    axes[1, 0].set_ylabel("A − M2 (individuals)")
    axes[0, 1].legend(frameon=False, fontsize=9, ncol=2, loc="best")
    fig.savefig(out, dpi=240, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def phase_plot(late, metrics, out):
    fig, axes = plt.subplots(1, 2, figsize=(10.3, 3.8), layout="constrained")
    left, right = axes
    states = late["Seasonal-q2500"]
    time = states[:, 0] - states[0, 0]
    blue, rust = COLORS["Delay"], COLORS["Seasonal"]
    left.plot(time, states[:, 5], color=blue, linewidth=2.0)
    left.set_xlabel("Years in the last two cycles (years 1560–1600)")
    left.set_ylabel("Worms A (individuals)", color=blue)
    left.tick_params(axis="y", labelcolor=blue)
    left.set_title("Late 20-year cycles at 2,500 m³/year", loc="left", fontweight="semibold", fontsize=10)
    frame(left)
    forcing_axis = left.twinx()
    forcing_axis.plot(time, states[:, 1], color=rust, alpha=0.85, linewidth=1.65, linestyle="--")
    forcing_axis.set_ylabel("Ecological inflow (m³/year)", color=rust)
    forcing_axis.tick_params(axis="y", labelcolor=rust)
    forcing_axis.spines["top"].set_visible(False)

    for flow, color, marker in ((1500, COLORS["M2"], "o"), (2500, rust, "s")):
        phases = metrics["phase_comparison"][f"Seasonal-q{flow}"]
        right.semilogy([row["phase_time_years"] for row in phases],
                       [row["successive_history_gap_scaled"] for row in phases],
                       color=color, linewidth=1.6, marker=marker, markersize=4,
                       label=f"Successive cycles at {flow:,}")
    perturbations = metrics["phase_perturbation"]
    for run, style, marker in zip(perturbations["runs"], ("--", ":"), ("^", "v")):
        samples = run["samples"]
        delta_power = round(np.log10(run["initial_relative_worm_perturbation"]))
        right.semilogy([row["phase_time_years"] for row in samples],
                       [row["scaled_history_gap"] for row in samples],
                       color=rust, linewidth=1.6, linestyle=style, marker=marker, markersize=4,
                       label=rf"$\delta = 10^{{{delta_power}}}$ at {perturbations['mean_q_m3_per_year']:,.0f}")
    right.legend(frameon=False, fontsize=8.4, loc="upper right")
    right.set_xlabel("Year at matching forcing phase")
    right.set_ylabel("Six-year history gap (scaled)")
    right.set_title("Same-phase convergence and perturbations", loc="left", fontweight="semibold", fontsize=10)
    frame(right)
    fig.savefig(out, dpi=240, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    root = Path(__file__).resolve().parents[1]
    data = root / "data"
    figures = root / "figures"
    figures.mkdir(exist_ok=True)
    trajectory = read_trajectories(data / "m3_trajectories.csv")
    late = read_trajectories(data / "m3_late_cycles.csv")
    metrics = json.loads((data / "m3_metrics.json").read_text(encoding="utf-8"))
    checks = {}
    for label, sampled in trajectory.items():
        case = metrics["comparisons"][label]
        start = perf_counter()
        independent = independent_solution(
            sampled[:, 0], case["mode"], case["mean_q_m3_per_year"],
            case["input_amplitude_fraction"], case["period_years"],
        )
        differences = abs(independent - sampled[:, 2:]) / SCALE
        checks[label] = {
            "maximum_scaled_sample_difference": float(np.nanmax(differences)),
            "maximum_worm_sample_difference_individuals": float(np.max(differences[:, 3]) * WORM_PRE),
            "solve_and_sample_seconds": perf_counter() - start,
        }
    result = {
        "comparison": "Fresh Wolfram NDSolveValue vs independent SciPy Radau; delayed cases use 6-year segments",
        "python_packages": {"numpy": np.__version__, "scipy": scipy.__version__},
        "scaled_states_order": ["P", "T", "I", "A", "E"],
        "scales": SCALE.tolist(),
        "solver": {"rtol": 1e-10, "atol": 1e-12, "max_step_years": 0.25},
        "cases": checks,
    }
    (data / "m3_crosscheck.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    mechanism_plot(trajectory, figures / "m3_mechanisms.png")
    phase_plot(late, metrics, figures / "m3_seasonality.png")
    maximum = max(case["maximum_scaled_sample_difference"] for case in checks.values())
    print(f"Maximum cross-solver scaled difference: {maximum:.3e} over {len(checks)} cases")


if __name__ == "__main__":
    main()
