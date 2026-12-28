"""Two-population tumor model and growth-law helpers."""

import numpy as np

from .config import ModelParameters


def _per_capita_growth(rate: float, effective_burden: float, capacity: float, law: str) -> float:
    if law == "exponential":
        return rate
    if law == "logistic":
        return rate * (1.0 - effective_burden / capacity)
    # The small floor makes the limiting behavior at zero population well-defined.
    return rate * np.log(capacity / max(effective_burden, 1e-12))


def tumor_rhs(
    _time: float,
    state: np.ndarray,
    parameters: ModelParameters,
    drug_input_rate: float,
) -> np.ndarray:
    """Return derivatives for sensitive cells, resistant cells, and drug concentration.

    Drug concentration follows a one-compartment clearance model. Drug input is
    piecewise constant over each solver segment, and killing follows an Emax curve.
    """
    sensitive, resistant, concentration = np.maximum(state, 0.0)
    p = parameters
    sensitive_effective_burden = sensitive + p.competition_resistant_on_sensitive * resistant
    resistant_effective_burden = resistant + p.competition_sensitive_on_resistant * sensitive
    resistant_growth_rate = p.sensitive_growth_rate * (1.0 - p.resistance_fitness_cost)
    g_sensitive = _per_capita_growth(
        p.sensitive_growth_rate, sensitive_effective_burden, p.carrying_capacity, p.growth_law
    )
    g_resistant = _per_capita_growth(
        resistant_growth_rate, resistant_effective_burden, p.carrying_capacity, p.growth_law
    )
    drug_fraction = concentration / (p.drug_ec50 + concentration)
    sensitive_kill = p.sensitive_max_drug_kill * drug_fraction
    resistant_kill = p.resistant_max_drug_kill * drug_fraction

    d_sensitive = (
        (g_sensitive - p.sensitive_death_rate - sensitive_kill) * sensitive
        - p.sensitive_to_resistant_rate * sensitive
    )
    d_resistant = (
        (g_resistant - p.resistant_death_rate - resistant_kill) * resistant
        + p.sensitive_to_resistant_rate * sensitive
    )
    d_concentration = drug_input_rate - p.drug_clearance_rate * concentration
    return np.array([d_sensitive, d_resistant, d_concentration], dtype=float)
