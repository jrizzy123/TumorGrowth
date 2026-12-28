"""Model and simulation configuration with explicit time and state conventions."""

from dataclasses import dataclass
from typing import Literal


GrowthLaw = Literal["exponential", "logistic", "gompertz"]


@dataclass(frozen=True)
class ModelParameters:
    """Parameters for a two-phenotype tumor model.

    Time is measured in days; cell populations in 10^9-cell equivalents;
    concentration is dimensionless relative to a chosen reference concentration.
    All parameter values are illustrative until estimated from data.
    """

    sensitive_growth_rate: float = 0.035  # day^-1
    resistance_fitness_cost: float = 0.20  # fraction of sensitive division rate
    sensitive_death_rate: float = 0.0  # day^-1, non-drug background death
    resistant_death_rate: float = 0.0  # day^-1, non-drug background death
    carrying_capacity: float = 1.0  # 10^9-cell equivalents
    competition_sensitive_on_resistant: float = 1.0  # dimensionless
    competition_resistant_on_sensitive: float = 1.0  # dimensionless
    sensitive_to_resistant_rate: float = 1e-7  # day^-1; fraction per sensitive cell/day
    drug_clearance_rate: float = 0.20  # day^-1
    sensitive_max_drug_kill: float = 0.08  # day^-1
    resistant_max_drug_kill: float = 0.008  # day^-1
    drug_ec50: float = 1.0  # reference-concentration units
    growth_law: GrowthLaw = "logistic"

    def __post_init__(self) -> None:
        nonnegative = (
            "sensitive_growth_rate",
            "resistance_fitness_cost",
            "sensitive_death_rate",
            "resistant_death_rate",
            "carrying_capacity",
            "competition_sensitive_on_resistant",
            "competition_resistant_on_sensitive",
            "sensitive_to_resistant_rate",
            "drug_clearance_rate",
            "sensitive_max_drug_kill",
            "resistant_max_drug_kill",
        )
        for name in nonnegative:
            if getattr(self, name) < 0:
                raise ValueError(f"{name} must be nonnegative")
        if self.carrying_capacity <= 0 or self.drug_ec50 <= 0:
            raise ValueError("carrying_capacity and drug_ec50 must be positive")
        if self.resistance_fitness_cost > 1:
            raise ValueError("resistance_fitness_cost must be at most 1")
        if self.growth_law not in ("exponential", "logistic", "gompertz"):
            raise ValueError(f"Unsupported growth_law: {self.growth_law}")


@dataclass(frozen=True)
class SimulationConfig:
    """Initial conditions and solver controls."""

    duration_days: float = 365.0
    output_step_days: float = 1.0
    initial_total: float = 0.05  # 10^9-cell equivalents
    initial_resistant_fraction: float = 0.01
    progression_threshold: float | None = None  # defaults to 0.8 * K
    rtol: float = 1e-7
    atol: float = 1e-10
    max_step_days: float = 1.0

    def __post_init__(self) -> None:
        if self.duration_days <= 0 or self.output_step_days <= 0:
            raise ValueError("duration_days and output_step_days must be positive")
        if self.max_step_days <= 0 or self.rtol <= 0 or self.atol <= 0:
            raise ValueError("max_step_days, rtol, and atol must be positive")
        if self.initial_total <= 0:
            raise ValueError("initial_total must be positive")
        if not 0 <= self.initial_resistant_fraction <= 1:
            raise ValueError("initial_resistant_fraction must be between 0 and 1")
        if self.progression_threshold is not None and self.progression_threshold <= 0:
            raise ValueError("progression_threshold must be positive when supplied")
