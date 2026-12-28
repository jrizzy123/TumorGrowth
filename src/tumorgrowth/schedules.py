"""Treatment schedules, expressed as normalized concentration input per day."""

from dataclasses import dataclass
from typing import Protocol


class TreatmentSchedule(Protocol):
    name: str

    def rate(self, time_days: float, total_burden: float) -> float:
        """Return drug input rate during a solver segment."""


@dataclass(frozen=True)
class NoTreatment:
    name: str = "No treatment"

    def rate(self, time_days: float, total_burden: float) -> float:
        return 0.0


@dataclass(frozen=True)
class ContinuousSchedule:
    input_rate: float
    start_day: float = 0.0
    stop_day: float | None = None
    name: str = "Continuous"

    def __post_init__(self) -> None:
        if self.input_rate < 0:
            raise ValueError("input_rate must be nonnegative")
        if self.stop_day is not None and self.stop_day <= self.start_day:
            raise ValueError("stop_day must be later than start_day")

    def rate(self, time_days: float, total_burden: float) -> float:
        active = time_days >= self.start_day and (self.stop_day is None or time_days < self.stop_day)
        return self.input_rate if active else 0.0


@dataclass(frozen=True)
class PeriodicSchedule:
    input_rate: float
    period_days: float
    infusion_days: float
    start_day: float = 0.0
    stop_day: float | None = None
    name: str = "Periodic"

    def __post_init__(self) -> None:
        if self.input_rate < 0 or self.period_days <= 0:
            raise ValueError("input_rate must be nonnegative and period_days positive")
        if not 0 < self.infusion_days <= self.period_days:
            raise ValueError("infusion_days must be in (0, period_days]")
        if self.stop_day is not None and self.stop_day <= self.start_day:
            raise ValueError("stop_day must be later than start_day")

    def rate(self, time_days: float, total_burden: float) -> float:
        elapsed = time_days - self.start_day
        active_window = 0 <= elapsed and elapsed % self.period_days < self.infusion_days
        before_stop = self.stop_day is None or time_days < self.stop_day
        return self.input_rate if active_window and before_stop else 0.0


@dataclass(frozen=True)
class AdaptiveSchedule:
    """On/off controller with hysteresis; thresholds use 10^9-cell equivalents."""

    input_rate: float
    start_threshold: float
    stop_threshold: float
    start_day: float = 0.0
    name: str = "Adaptive"

    def __post_init__(self) -> None:
        if self.input_rate < 0:
            raise ValueError("input_rate must be nonnegative")
        if self.start_threshold <= self.stop_threshold or self.stop_threshold < 0:
            raise ValueError("Require start_threshold > stop_threshold >= 0")

    def rate(self, time_days: float, total_burden: float) -> float:
        """A single-point threshold response; simulation uses persistent hysteresis."""
        return self.input_rate if time_days >= self.start_day and total_burden >= self.start_threshold else 0.0
