"""Exposure-matching helpers for fair schedule comparisons."""

from dataclasses import replace

import numpy as np

from .config import ModelParameters, SimulationConfig
from .schedules import AdaptiveSchedule, PeriodicSchedule
from .simulation import SimulationResult, simulate


def periodic_schedule_matching_continuous_dose(
    continuous_input_rate: float,
    config: SimulationConfig,
    period_days: float,
    infusion_days: float,
) -> PeriodicSchedule:
    """Choose pulse input so its integrated dose matches a continuous schedule.

    Both schedules begin at day zero and end at the simulation horizon. Bolus
    boundary effects on the concentration AUC may differ; total administered input
    is matched exactly in the piecewise-constant schedule definition.
    """
    if continuous_input_rate < 0:
        raise ValueError("continuous_input_rate must be nonnegative")
    if period_days <= 0 or not 0 < infusion_days <= period_days:
        raise ValueError("Require period_days > 0 and 0 < infusion_days <= period_days")
    active_duration = 0.0
    cycle_start = 0.0
    while cycle_start < config.duration_days:
        active_duration += max(
            0.0, min(cycle_start + infusion_days, config.duration_days) - cycle_start
        )
        cycle_start += period_days
    if active_duration == 0:
        raise ValueError("No treatment infusion falls within the simulation horizon")
    pulse_rate = continuous_input_rate * config.duration_days / active_duration
    return PeriodicSchedule(
        input_rate=pulse_rate,
        period_days=period_days,
        infusion_days=infusion_days,
        name="Periodic (dose matched)",
    )


def closest_dose_adaptive_schedule(
    parameters: ModelParameters,
    config: SimulationConfig,
    template: AdaptiveSchedule,
    target_dose: float,
    candidate_rates: np.ndarray | None = None,
) -> tuple[AdaptiveSchedule, SimulationResult]:
    """Find the candidate adaptive input rate with closest simulated total dose.

    Dose need not vary monotonically with intensity because stronger treatment can
    shorten on-time. A grid search avoids assuming monotonicity; returned matching
    error should be reported alongside the comparison.
    """
    if target_dose < 0:
        raise ValueError("target_dose must be nonnegative")
    rates = candidate_rates
    if rates is None:
        rates = np.linspace(0.0, max(4.0 * template.input_rate, 1e-8), 25)
    if len(rates) == 0 or np.any(rates < 0):
        raise ValueError("candidate_rates must contain nonnegative values")
    evaluated = []
    for rate in rates:
        schedule = replace(template, input_rate=float(rate))
        result = simulate(parameters, config, schedule)
        evaluated.append((abs(result.cumulative_administered_drug - target_dose), schedule, result))
    _, schedule, result = min(evaluated, key=lambda item: item[0])
    return schedule, result
