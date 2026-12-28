from dataclasses import replace

import numpy as np
import pytest

from tumorgrowth.config import ModelParameters, SimulationConfig
from tumorgrowth.dose_matching import periodic_schedule_matching_continuous_dose
from tumorgrowth.models import tumor_rhs
from tumorgrowth.schedules import AdaptiveSchedule, ContinuousSchedule, NoTreatment, PeriodicSchedule
from tumorgrowth.simulation import simulate
from tumorgrowth.statistics import paired_uncertainty_comparison


def test_drug_clearance_without_input():
    parameters = ModelParameters(drug_clearance_rate=0.2)
    derivative = tumor_rhs(0.0, np.array([0.1, 0.01, 2.0]), parameters, 0.0)
    assert derivative[2] == pytest.approx(-0.4)


@pytest.mark.parametrize("growth_law", ["exponential", "logistic", "gompertz"])
def test_growth_laws_produce_finite_trajectories(growth_law):
    parameters = ModelParameters(growth_law=growth_law)
    config = SimulationConfig(duration_days=10, output_step_days=1)
    result = simulate(parameters, config, NoTreatment())
    assert np.isfinite(result.trajectory[["sensitive", "resistant", "total"]]).all().all()


def test_conversion_conserves_cell_number_at_conversion():
    parameters = ModelParameters(
        sensitive_growth_rate=0.0,
        sensitive_to_resistant_rate=0.1,
        growth_law="exponential",
    )
    derivative = tumor_rhs(0.0, np.array([0.2, 0.1, 0.0]), parameters, 0.0)
    assert derivative[0] == pytest.approx(-0.02)
    assert derivative[1] == pytest.approx(0.02)
    assert derivative[0] + derivative[1] == pytest.approx(0.0)


def test_asymmetric_competition_terms_have_source_to_target_meaning():
    parameters = ModelParameters(
        sensitive_growth_rate=1.0,
        resistance_fitness_cost=0.0,
        competition_resistant_on_sensitive=0.5,
        competition_sensitive_on_resistant=0.25,
        growth_law="logistic",
    )
    derivative = tumor_rhs(0.0, np.array([0.1, 0.2, 0.0]), parameters, 0.0)
    assert derivative[0] == pytest.approx(0.08)
    assert derivative[1] == pytest.approx(0.155)


def test_schedules_produce_expected_input_and_adaptive_hysteresis():
    assert NoTreatment().rate(1.0, 1.0) == 0
    assert ContinuousSchedule(0.3).rate(1.0, 1.0) == pytest.approx(0.3)
    pulse = PeriodicSchedule(1.0, period_days=7.0, infusion_days=2.0)
    assert pulse.rate(0.5, 1.0) == 1
    assert pulse.rate(3.0, 1.0) == 0

    p = ModelParameters(sensitive_growth_rate=0.0, drug_clearance_rate=0.0)
    c = SimulationConfig(
        duration_days=60.0, output_step_days=1.0, initial_total=0.2,
        initial_resistant_fraction=0.0, progression_threshold=1.0,
    )
    adaptive = AdaptiveSchedule(0.1, start_threshold=0.19, stop_threshold=0.15)
    result = simulate(p, c, adaptive)
    rates = result.trajectory["input_rate"].to_numpy()
    assert rates[0] == 0.1
    assert rates[-1] == 0.0


def test_simulation_tracks_nonnegative_populations_and_drug():
    p = ModelParameters()
    c = SimulationConfig(duration_days=15, output_step_days=0.5)
    result = simulate(p, c, ContinuousSchedule(input_rate=0.2))
    assert (result.trajectory[["sensitive", "resistant", "drug_concentration"]] >= 0).all().all()
    assert result.cumulative_administered_drug > 0
    assert result.drug_auc > 0


def test_periodic_schedule_matches_continuous_administered_dose():
    config = SimulationConfig(duration_days=100, output_step_days=0.7)
    continuous_rate = 0.03
    periodic = periodic_schedule_matching_continuous_dose(
        continuous_rate, config, period_days=13, infusion_days=1.7
    )
    result = simulate(ModelParameters(), config, periodic)
    assert result.cumulative_administered_drug == pytest.approx(
        continuous_rate * config.duration_days
    )


def test_paired_uncertainty_comparison_reuses_parameter_draws_and_reports_deltas():
    parameters = ModelParameters()
    config = SimulationConfig(duration_days=3, output_step_days=1)
    result = paired_uncertainty_comparison(
        parameters,
        config,
        NoTreatment(),
        ContinuousSchedule(0.1),
        samples=2,
        seed=7,
    )
    assert len(result) == 2
    assert (
        result["comparison_minus_reference_administered_drug"] > 0
    ).all()
    assert (result["comparison_minus_reference_tumor_burden_auc"] < 0).all()


def test_adaptive_trajectory_is_stable_when_output_step_is_halved():
    parameters = ModelParameters()
    base = SimulationConfig(
        duration_days=60,
        initial_total=0.05,
        initial_resistant_fraction=0.01,
    )
    schedule = AdaptiveSchedule(0.12, start_threshold=0.25, stop_threshold=0.12)
    coarse = simulate(parameters, base, schedule)
    fine = simulate(parameters, replace(base, output_step_days=0.5), schedule)
    assert fine.trajectory["total"].iloc[-1] == pytest.approx(
        coarse.trajectory["total"].iloc[-1], rel=1e-6
    )
    assert fine.cumulative_administered_drug == pytest.approx(
        coarse.cumulative_administered_drug, rel=1e-8
    )


def test_invalid_fitness_cost_is_rejected():
    with pytest.raises(ValueError):
        ModelParameters(resistance_fitness_cost=1.1)
