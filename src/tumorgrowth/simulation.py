"""Piecewise solve_ivp integration and derived treatment outcomes."""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp, trapezoid

from .config import ModelParameters, SimulationConfig
from .models import tumor_rhs
from .schedules import (
    AdaptiveSchedule,
    ContinuousSchedule,
    PeriodicSchedule,
    TreatmentSchedule,
)


@dataclass
class SimulationResult:
    trajectory: pd.DataFrame
    schedule_name: str
    time_to_progression_days: float | None
    duration_below_progression_days: float

    @property
    def cumulative_administered_drug(self) -> float:
        return float(self.trajectory["cumulative_administered_drug"].iloc[-1])

    @property
    def drug_auc(self) -> float:
        return float(trapezoid(self.trajectory["drug_concentration"], self.trajectory["time_days"]))


def _time_grid(config: SimulationConfig, schedule: TreatmentSchedule) -> np.ndarray:
    n = int(np.ceil(config.duration_days / config.output_step_days))
    points = list(np.linspace(0.0, config.duration_days, n + 1))
    if isinstance(schedule, (ContinuousSchedule, PeriodicSchedule)):
        if 0 < schedule.start_day < config.duration_days:
            points.append(schedule.start_day)
        if schedule.stop_day is not None and 0 < schedule.stop_day < config.duration_days:
            points.append(schedule.stop_day)
    if isinstance(schedule, PeriodicSchedule):
        first_cycle = int(np.floor(-schedule.start_day / schedule.period_days))
        last_cycle = int(np.ceil((config.duration_days - schedule.start_day) / schedule.period_days))
        for cycle in range(first_cycle, last_cycle + 1):
            cycle_start = schedule.start_day + cycle * schedule.period_days
            for boundary in (cycle_start, cycle_start + schedule.infusion_days):
                if 0 < boundary < config.duration_days:
                    points.append(boundary)
    if isinstance(schedule, AdaptiveSchedule) and 0 < schedule.start_day < config.duration_days:
        points.append(schedule.start_day)

    points.sort()
    unique_points = [points[0]]
    tolerance = 1e-12 * max(1.0, config.duration_days)
    for point in points[1:]:
        if point - unique_points[-1] > tolerance:
            unique_points.append(point)
    unique_points[-1] = config.duration_days
    return np.asarray(unique_points)


def simulate(
    parameters: ModelParameters,
    config: SimulationConfig,
    schedule: TreatmentSchedule,
) -> SimulationResult:
    """Simulate a treatment plan with piecewise-constant input and adaptive hysteresis."""
    times = _time_grid(config, schedule)
    resistant0 = config.initial_total * config.initial_resistant_fraction
    state = np.array([config.initial_total - resistant0, resistant0, 0.0, 0.0], dtype=float)
    states = np.empty((len(times), 4), dtype=float)
    rates = np.zeros(len(times), dtype=float)
    states[0] = state
    adaptive_on = False

    for index, (left, right) in enumerate(zip(times[:-1], times[1:]), start=1):
        burden = float(state[0] + state[1])
        if isinstance(schedule, AdaptiveSchedule):
            if left >= schedule.start_day:
                if not adaptive_on and burden >= schedule.start_threshold:
                    adaptive_on = True
                elif adaptive_on and burden <= schedule.stop_threshold:
                    adaptive_on = False
            rate = schedule.input_rate if adaptive_on and left >= schedule.start_day else 0.0
        else:
            rate = schedule.rate((left + right) / 2.0, burden)
        result = solve_ivp(
            lambda t, y: np.append(tumor_rhs(t, y[:3], parameters, rate), rate),
            (left, right),
            state,
            method="RK45",
            rtol=config.rtol,
            atol=config.atol,
            max_step=min(config.max_step_days, right - left),
        )
        if not result.success:
            raise RuntimeError(f"ODE integration failed: {result.message}")
        state = result.y[:, -1]
        # Numerical noise may create tiny negative populations; clip only the state,
        # never the derivatives or reported solver status.
        state[:3] = np.maximum(state[:3], 0.0)
        state[2] = max(state[2], 0.0)
        states[index] = state
        rates[index - 1] = rate
    rates[-1] = rates[-2] if len(rates) > 1 else 0.0

    threshold = config.progression_threshold or 0.8 * parameters.carrying_capacity
    total = states[:, 0] + states[:, 1]
    crossed = np.flatnonzero(total >= threshold)
    ttp = float(times[crossed[0]]) if len(crossed) else None
    below_duration = float(trapezoid((total < threshold).astype(float), times))
    frame = pd.DataFrame(
        {
            "time_days": times,
            "sensitive": states[:, 0],
            "resistant": states[:, 1],
            "total": total,
            "resistant_fraction": np.divide(
                states[:, 1], total, out=np.zeros_like(total), where=total > 0
            ),
            "drug_concentration": states[:, 2],
            "cumulative_administered_drug": states[:, 3],
            "input_rate": rates,
        }
    )
    return SimulationResult(frame, schedule.name, ttp, below_duration)
