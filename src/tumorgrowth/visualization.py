"""Consistent plots for tumor trajectories, exposure, and parameter sweeps."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .simulation import SimulationResult


def plot_trajectories(results: list[SimulationResult], capacity: float | None = None):
    fig, axes = plt.subplots(3, 1, figsize=(9, 9), sharex=True, constrained_layout=True)
    for result in results:
        data = result.trajectory
        axes[0].plot(data["time_days"], data["sensitive"], label=f"{result.schedule_name}: sensitive")
        axes[0].plot(data["time_days"], data["resistant"], "--", label=f"{result.schedule_name}: resistant")
        axes[1].step(data["time_days"], data["input_rate"], where="post", label=result.schedule_name)
        axes[2].plot(data["time_days"], data["drug_concentration"], label=result.schedule_name)
    if capacity is not None:
        axes[0].axhline(capacity, color="black", linestyle=":", label="Carrying capacity")
    axes[0].set_ylabel("Population (10^9-cell equivalents)")
    axes[1].set_ylabel("Drug input (reference units/day)")
    axes[2].set_ylabel("Drug concentration (reference units)")
    axes[2].set_xlabel("Time (days)")
    for axis in axes:
        axis.grid(alpha=0.25)
        axis.legend(frameon=False, fontsize="small")
    return fig, axes


def plot_phase_space(result: SimulationResult):
    data = result.trajectory
    fig, axis = plt.subplots(figsize=(6, 5), constrained_layout=True)
    points = axis.scatter(data["sensitive"], data["resistant"], c=data["time_days"], cmap="viridis")
    axis.plot(data["sensitive"], data["resistant"], color="0.5", alpha=0.5)
    axis.set(xlabel="Sensitive (10^9-cell equivalents)", ylabel="Resistant (10^9-cell equivalents)")
    fig.colorbar(points, ax=axis, label="Time (days)")
    axis.grid(alpha=0.25)
    return fig, axis


def plot_sweep(sweep: pd.DataFrame, parameter: str, outcome: str, ylabel: str | None = None):
    fig, axis = plt.subplots(figsize=(6, 4), constrained_layout=True)
    axis.plot(sweep[parameter], sweep[outcome], marker="o")
    axis.set(xlabel=parameter.replace("_", " "), ylabel=ylabel or outcome.replace("_", " "))
    axis.grid(alpha=0.25)
    return fig, axis


def plot_outcome_comparison(summary: pd.DataFrame):
    """Compare burden AUC and final resistant fraction; dose remains in the table."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    positions = np.arange(len(summary))
    labels = summary["schedule"].tolist()
    axes[0].bar(positions, summary["tumor_burden_auc"])
    axes[0].set_ylabel("Tumor-burden AUC (10^9-cell-equivalent days)")
    axes[1].bar(positions, summary["final_resistant_fraction"])
    axes[1].set_ylabel("Final resistant fraction")
    for axis in axes:
        axis.set_xticks(positions, labels, rotation=25, ha="right")
        axis.grid(axis="y", alpha=0.25)
    return fig, axes


def plot_heatmap(values: np.ndarray, x_values: np.ndarray, y_values: np.ndarray, title: str, colorbar: str):
    def edges(centers: np.ndarray) -> np.ndarray:
        if len(centers) == 1:
            return np.array([centers[0] - 0.5, centers[0] + 0.5])
        midpoints = (centers[:-1] + centers[1:]) / 2
        return np.concatenate(
            ([centers[0] - (midpoints[0] - centers[0])], midpoints, [centers[-1] + (centers[-1] - midpoints[-1])])
        )

    fig, axis = plt.subplots(figsize=(7, 5), constrained_layout=True)
    image = axis.pcolormesh(
        edges(x_values),
        edges(y_values),
        values,
        shading="flat",
        cmap="coolwarm",
    )
    axis.set(xlabel="Initial resistant fraction", ylabel="Resistance fitness cost", title=title)
    axis.set_xticks(x_values)
    axis.set_yticks(y_values)
    fig.colorbar(image, ax=axis, label=colorbar)
    return fig, axis


def plot_uncertainty(bands: pd.DataFrame):
    fig, axis = plt.subplots(figsize=(8, 4.5), constrained_layout=True)
    axis.fill_between(bands["time_days"], bands["lower_95"], bands["upper_95"], alpha=0.25, label="95% parameter-sampling interval")
    axis.plot(bands["time_days"], bands["median"], label="Median")
    axis.set(xlabel="Time (days)", ylabel="Total tumor (10^9-cell equivalents)")
    axis.grid(alpha=0.25)
    axis.legend(frameon=False)
    return fig, axis
