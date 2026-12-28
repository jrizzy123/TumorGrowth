"""Outcome summaries and seeded parameter uncertainty sampling."""

from dataclasses import replace

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid

from .config import ModelParameters, SimulationConfig
from .schedules import TreatmentSchedule
from .simulation import SimulationResult, simulate


def summarize_result(result: SimulationResult) -> dict[str, float | str | None]:
    trajectory = result.trajectory
    return {
        "schedule": result.schedule_name,
        "time_to_progression_days": result.time_to_progression_days,
        "duration_below_progression_days": result.duration_below_progression_days,
        "final_total": float(trajectory["total"].iloc[-1]),
        "final_resistant_fraction": float(trajectory["resistant_fraction"].iloc[-1]),
        "tumor_burden_auc": float(trapezoid(trajectory["total"], trajectory["time_days"])),
        "cumulative_administered_drug": result.cumulative_administered_drug,
        "drug_auc": result.drug_auc,
    }


def compare_results(results: list[SimulationResult]) -> pd.DataFrame:
    """Tabulate comparable outcomes; exposure remains explicit rather than hidden."""
    return pd.DataFrame([summarize_result(result) for result in results])


def uncertainty_ensemble(
    parameters: ModelParameters,
    config: SimulationConfig,
    schedule: TreatmentSchedule,
    samples: int = 100,
    seed: int = 2026,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sample illustrative parameter uncertainty and return metrics and trajectory bands.

    Independent lognormal perturbations are for sensitivity illustration, not fitted
    posterior uncertainty; initial resistant fraction is sampled on a log scale.
    """
    if samples < 1:
        raise ValueError("samples must be at least one")
    rng = np.random.default_rng(seed)
    trajectories = []
    metrics = []
    for _ in range(samples):
        varied = replace(
            parameters,
            sensitive_growth_rate=parameters.sensitive_growth_rate * rng.lognormal(0, 0.15),
            resistance_fitness_cost=min(
                1.0, parameters.resistance_fitness_cost + rng.normal(0, 0.05)
            ),
            drug_clearance_rate=parameters.drug_clearance_rate * rng.lognormal(0, 0.15),
        )
        varied = replace(varied, resistance_fitness_cost=max(0.0, varied.resistance_fitness_cost))
        varied_config = replace(
            config,
            initial_resistant_fraction=float(
                np.clip(config.initial_resistant_fraction * rng.lognormal(0, 0.5), 1e-8, 0.99)
            ),
        )
        result = simulate(varied, varied_config, schedule)
        trajectories.append(result.trajectory.set_index("time_days")["total"].rename(str(len(metrics))))
        metrics.append(summarize_result(result))
    matrix = pd.concat(trajectories, axis=1)
    bands = pd.DataFrame(
        {
            "time_days": matrix.index,
            "median": matrix.quantile(0.50, axis=1).to_numpy(),
            "lower_95": matrix.quantile(0.025, axis=1).to_numpy(),
            "upper_95": matrix.quantile(0.975, axis=1).to_numpy(),
        }
    )
    return pd.DataFrame(metrics), bands


def paired_uncertainty_comparison(
    parameters: ModelParameters,
    config: SimulationConfig,
    reference_schedule: TreatmentSchedule,
    comparison_schedule: TreatmentSchedule,
    samples: int = 100,
    seed: int = 2026,
) -> pd.DataFrame:
    """Compare two schedules on identical seeded parameter perturbations.

    Positive burden-AUC and resistant-fraction differences mean the comparison
    schedule had larger values than the reference. Progression-time differences
    are ``None`` if either strategy did not cross the progression threshold.
    """
    if samples < 1:
        raise ValueError("samples must be at least one")
    rng = np.random.default_rng(seed)
    rows = []
    for sample_id in range(samples):
        varied_parameters = replace(
            parameters,
            sensitive_growth_rate=parameters.sensitive_growth_rate * rng.lognormal(0, 0.15),
            resistance_fitness_cost=float(
                np.clip(parameters.resistance_fitness_cost + rng.normal(0, 0.05), 0.0, 1.0)
            ),
            drug_clearance_rate=parameters.drug_clearance_rate * rng.lognormal(0, 0.15),
        )
        varied_config = replace(
            config,
            initial_resistant_fraction=float(
                np.clip(config.initial_resistant_fraction * rng.lognormal(0, 0.5), 1e-8, 0.99)
            ),
        )
        reference = simulate(varied_parameters, varied_config, reference_schedule)
        comparison = simulate(varied_parameters, varied_config, comparison_schedule)
        reference_metrics = summarize_result(reference)
        comparison_metrics = summarize_result(comparison)
        reference_ttp = reference_metrics["time_to_progression_days"]
        comparison_ttp = comparison_metrics["time_to_progression_days"]
        rows.append(
            {
                "sample_id": sample_id,
                "reference_schedule": reference_schedule.name,
                "comparison_schedule": comparison_schedule.name,
                "reference_tumor_burden_auc": reference_metrics["tumor_burden_auc"],
                "comparison_tumor_burden_auc": comparison_metrics["tumor_burden_auc"],
                "comparison_minus_reference_tumor_burden_auc": (
                    comparison_metrics["tumor_burden_auc"] - reference_metrics["tumor_burden_auc"]
                ),
                "comparison_minus_reference_final_resistant_fraction": (
                    comparison_metrics["final_resistant_fraction"]
                    - reference_metrics["final_resistant_fraction"]
                ),
                "comparison_minus_reference_administered_drug": (
                    comparison_metrics["cumulative_administered_drug"]
                    - reference_metrics["cumulative_administered_drug"]
                ),
                "comparison_minus_reference_ttp_days": (
                    comparison_ttp - reference_ttp
                    if reference_ttp is not None and comparison_ttp is not None
                    else None
                ),
            }
        )
    return pd.DataFrame(rows)
