"""One-at-a-time parameter sweeps and rank-based screening."""

from dataclasses import replace

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .config import ModelParameters, SimulationConfig
from .schedules import TreatmentSchedule
from .simulation import simulate
from .statistics import summarize_result


def parameter_sweep(
    parameters: ModelParameters,
    config: SimulationConfig,
    schedule: TreatmentSchedule,
    parameter_name: str,
    values: list[float] | np.ndarray,
) -> pd.DataFrame:
    """Vary one model/config parameter while keeping all others fixed."""
    if parameter_name not in ModelParameters.__dataclass_fields__ | SimulationConfig.__dataclass_fields__:
        raise ValueError(f"Unknown sweep parameter: {parameter_name}")
    rows = []
    for value in values:
        if parameter_name in ModelParameters.__dataclass_fields__:
            p = replace(parameters, **{parameter_name: float(value)})
            c = config
        else:
            p = parameters
            c = replace(config, **{parameter_name: float(value)})
        row = summarize_result(simulate(p, c, schedule))
        row[parameter_name] = float(value)
        rows.append(row)
    return pd.DataFrame(rows)


def spearman_screen(sweep: pd.DataFrame, parameter_name: str, outcome: str) -> float:
    """Return monotonic rank association for a 1-D sweep (not a causal estimate)."""
    statistic = spearmanr(sweep[parameter_name], sweep[outcome]).statistic
    return float(statistic) if np.isfinite(statistic) else 0.0
